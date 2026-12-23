"""
mne_seeg_pipeline_volume.py
===========================

Python side of the ICA -> sLORETA volume pipeline (called from R via reticulate).

Main functions
--------------
* ``run_seeg_forward_sloreta``: forward model and inverse for all retained-IC
  topographies at once, a ``(n_channels, n_ICs)`` matrix. Returns one source
  magnitude vector per IC (``mag_cols``).
* ``ic_h2_out_strength``: directed h2 graph between component time courses.
* ``ensure_bem_surfaces``: checks for the BEM surfaces and can create them with
  FreeSurfer watershed.
* ``save_source_volume_nifti``: writes a per-source vector as a NIfTI volume in
  scanner RAS, at grid resolution and optionally on the T1.mgz voxel grid.

Forward models (``forward_kind``)
---------------------------------
* "openmeeg": 3-layer BEM with the potential evaluated at the contacts (OpenMEEG
  internal potentials).
* "infinite": infinite homogeneous conductor, analytic gain at the contact
  positions. Fallback when the BEM cannot be built.

MNE's own BEM forward is not offered: it evaluates EEG potentials on the scalp,
so it would project every depth contact to the scalp.

Caching
-------
Source spaces are keyed by subject and grid, so every seizure of a subject shares
one source grid. Forward and inverse files are keyed by the channel set. The grid
is restricted to the inner skull when ``bem/inner_skull.surf`` exists.

Coordinate conventions
----------------------
Electrode positions are FreeSurfer surface RAS ("tkrRAS", RAVE's Coord_x/y/z) in
millimetres. ``trans=None`` is used, so MNE's "head" frame equals the MRI surface
RAS frame. ``rr_m`` returned to R is in the same frame in metres.
"""

import os
import re
import glob
import shutil
import hashlib
import warnings

import numpy as np
import mne

__all__ = [
    "configure_freesurfer",
    "check_bem_nesting",
    "ensure_bem_surfaces",
    "run_seeg_forward_sloreta",
    "save_source_volume_nifti",
    "read_source_grid",
    "tkr_to_scanner_matrix",
    "estimate_cache_bytes",
    "inverse_estimator_maps",
    "lambda2_from_svd",
    "ESTIMATORS",
]

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

_BEM_SURF_NAMES = ("inner_skull", "outer_skull", "outer_skin")


def _sanitize(s):
    s = re.sub(r"\s+", "_", str(s))
    return re.sub(r"[^A-Za-z0-9_\-]", "", s)


def _as_2d_data(x, n_channels, allow_1d=True):
    """Ensure data is a float ndarray with shape (n_channels, n_cols)."""
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        if not allow_1d:
            raise ValueError("1D input not allowed here.")
        if x.shape[0] != n_channels:
            raise ValueError(
                f"1D topo length ({x.shape[0]}) must match n_channels ({n_channels})."
            )
        return x.reshape(n_channels, 1)
    if x.ndim != 2:
        raise ValueError("data must be 1D or 2D (n_channels, n_cols).")
    if x.shape[0] != n_channels:
        raise ValueError(
            f"data rows ({x.shape[0]}) must match channels ({n_channels}); got {x.shape}."
        )
    return x


# Measured on a 2 mm grid, 70 channels, 179k sources: -fwd.fif 271 MB,
# -inv.fif 286 MB, -src.fif 120 MB.  The gain matrix itself is
# n_ch * n_src * 3 * 4 bytes; the FIF wrapper roughly doubles that.
_FWD_BYTES_PER_ELEMENT = 1.8 * 4
_INV_OVER_FWD = 1.06


def estimate_cache_bytes(n_channels, n_sources, cache_forward=True, cache_inverse=False):
    """Rough disk footprint of the forward/inverse caches, in bytes."""
    fwd = float(n_channels) * float(n_sources) * 3.0 * _FWD_BYTES_PER_ELEMENT
    total = (fwd if cache_forward else 0.0) + (fwd * _INV_OVER_FWD if cache_inverse else 0.0)
    return {"fwd": fwd, "inv": fwd * _INV_OVER_FWD, "total": total}


def _check_disk_space(path, need_bytes, what="cache files", margin=1.15):
    """Fail early and informatively instead of part-way through a long write."""
    if need_bytes <= 0:
        return
    import shutil as _shutil

    free = _shutil.disk_usage(path).free
    need = need_bytes * margin
    if free < need:
        raise OSError(
            f"Not enough free space on the volume holding {path}: writing the {what} "
            f"needs about {need / 1e9:.1f} GB but only {free / 1e9:.1f} GB is free.\n"
            "Options: free space on that disk; point work_dir/cache_base at a bigger "
            "disk; use a coarser grid (vol_pos_mm = 3 or 4 cuts the size by 3-8x); "
            "or set cache_forward = False to keep nothing on disk."
        )


def _ascii_safe_names(names):
    """Map channel names to ASCII, because the FIF writer cannot encode anything else.

    RAVE labels sometimes contain typographic characters (en dash, non-breaking
    space, micro sign) that come from the clinical montage. Writing such a name
    raises UnicodeEncodeError deep inside mne.write_forward_solution, after the
    forward has already been computed. Names are converted here instead, keeping
    them unique; the originals are returned to the caller unchanged.
    """
    import unicodedata

    dash_like = {"\u2010", "\u2011", "\u2012", "\u2013", "\u2014", "\u2015", "\u2212"}
    safe, used, renamed = [], set(), {}
    for nm in names:
        raw = str(nm)
        t = "".join("-" if ch in dash_like else ch for ch in raw)
        t = unicodedata.normalize("NFKD", t)
        t = t.encode("ascii", "ignore").decode("ascii")
        t = "".join(ch if (ch.isalnum() or ch in "-_.+ ") else "_" for ch in t).strip()
        if not t:
            t = "CH"
        base, k = t, 1
        while t in used:
            k += 1
            t = f"{base}_{k}"
        used.add(t)
        safe.append(t)
        if t != raw:
            renamed[raw] = t
    return safe, renamed


# --------------------------------------------------------------------------
# OpenMEEG: BEM lead field evaluated AT the intracranial contacts
# --------------------------------------------------------------------------

def _signed_volume(rr, tris):
    a, b, c = rr[tris[:, 0]], rr[tris[:, 1]], rr[tris[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def _inflated_shells(inner, skull_mm=6.0, scalp_mm=12.0):
    """Outer skull / scalp built by inflating the inner skull radially about its centroid.

    For potentials measured inside the brain the outer layers are a second-order
    correction (the skull is ~50x less conductive than brain). Used when the
    watershed outer surfaces intersect the inner skull, which is common with
    implanted hardware in the T1.
    """
    from mne.io.constants import FIFF
    from mne.surface import complete_surface_info

    rr0 = np.asarray(inner["rr"], float)
    c = rr0.mean(axis=0)
    tris = np.asarray(inner["tris"], np.int64)

    def inflate(d_m):
        v = rr0 - c
        n = np.linalg.norm(v, axis=1, keepdims=True)
        return c + v * (1.0 + d_m / n)

    out = []
    for rr, sid in ((inflate(scalp_mm / 1000.0), FIFF.FIFFV_BEM_SURF_ID_HEAD),
                    (inflate(skull_mm / 1000.0), FIFF.FIFFV_BEM_SURF_ID_SKULL),
                    (rr0, FIFF.FIFFV_BEM_SURF_ID_BRAIN)):
        surf = dict(rr=np.ascontiguousarray(rr), tris=tris.copy(), id=sid, ntri=len(tris), np=len(rr))
        out.append(complete_surface_info(surf, copy=False, verbose=False))
    return out                                          # MNE order: skin, skull, brain


def _openmeeg_geometry(subject, subjects_dir, ico, conductivity, layers="auto",
                       skull_mm=6.0, scalp_mm=12.0, verbose="ERROR"):
    """Nested 3-layer geometry for OpenMEEG from the FreeSurfer BEM surfaces.

    layers = "auto"     : the three watershed surfaces; if MNE's nesting check
                          fails, inflated shells built from the inner skull
    layers = "inflated" : always the inflated shells
    layers = 3          : the watershed surfaces or an error

    MNE decimates the watershed surfaces to the requested icosahedron level and
    checks nesting. OpenMEEG's nested-geometry helper needs the meshes ordered
    inner -> outer, with triangles oriented so that the signed volume is negative.
    The orientation affects only the domain look-up of contacts and dipoles, not
    the lead field.
    """
    import openmeeg as om
    from mne.bem import _check_surfaces

    cond = [float(c) for c in conductivity]             # brain, skull, scalp
    layers_used = None
    model = None
    if str(layers) in ("auto", "3"):
        try:
            model = mne.make_bem_model(
                subject=subject, ico=int(ico), conductivity=tuple(cond),
                subjects_dir=subjects_dir, verbose=verbose,
            )
            layers_used = "watershed"
        except RuntimeError as err:
            if str(layers) == "3":
                raise
            warnings.warn(
                f"{subject}: the watershed BEM surfaces do not nest ({err}); using outer "
                f"shells inflated from the inner skull by {skull_mm:.0f} mm (skull) and "
                f"{scalp_mm:.0f} mm (scalp) instead."
            )
    if model is None:
        inner_model = mne.make_bem_model(
            subject=subject, ico=int(ico), conductivity=(cond[0],),
            subjects_dir=subjects_dir, verbose=verbose,
        )
        model = _inflated_shells(inner_model[0], skull_mm=skull_mm, scalp_mm=scalp_mm)
        _check_surfaces(model, incomplete="raise")
        layers_used = "inflated"

    # MNE order: outer skin, outer skull, inner skull -> reverse for OpenMEEG
    meshes = []
    for surf in model[::-1]:
        rr = np.ascontiguousarray(np.asarray(surf["rr"], float))
        tris = np.asarray(surf["tris"], np.int64)
        if _signed_volume(rr, tris) > 0:
            tris = tris[:, [0, 2, 1]]
        meshes.append((rr, np.ascontiguousarray(tris)))
    geom = om.make_nested_geometry(meshes, cond)
    if not geom.selfCheck():
        raise RuntimeError("OpenMEEG geometry self-check failed (surfaces not nested/closed?)")
    n_verts = sum(len(m[0]) for m in meshes)
    return geom, n_verts, layers_used


def _openmeeg_internal_gain(subject, subjects_dir, ico, conductivity, source_rr_m, ch_pos_m,
                            chunk=4000, hminv_path=None, verbose="ERROR", geom=None, n_verts=None):
    """Gain (n_channels x 3*n_sources) at interior points via OpenMEEG.

    Uses HeadMat^-1, DipSourceMat (dipoles in the brain domain), Surf2VolMat
    (surface potentials -> interior points) and DipSource2InternalPotMat (the
    direct infinite-medium contribution), i.e. OpenMEEG's GainInternalPot,
    assembled here in dipole chunks so memory stays bounded for large grids.
    """
    import openmeeg as om
    import openmeeg._openmeeg_wrapper as w

    F = lambda a: om.Matrix(np.asfortranarray(np.asarray(a, dtype=np.float64)))
    if geom is None:
        geom, n_verts, _ = _openmeeg_geometry(subject, subjects_dir, ico, conductivity, verbose=verbose)

    # silence OpenMEEG's C++ chatter unless asked for
    quiet = str(verbose).upper() in ("ERROR", "WARNING", "CRITICAL")
    saved = None
    if quiet:
        saved = (os.dup(1), os.dup(2))
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, 1); os.dup2(devnull, 2); os.close(devnull)
    try:
        hminv = None
        if hminv_path and os.path.exists(hminv_path):
            try:
                hminv = w.SymMatrix(hminv_path)
                if hminv.nlin() != n_verts:
                    hminv = None
            except Exception:
                hminv = None
        if hminv is None:
            hminv = w.HeadMat(geom).inverse()
            if hminv_path:
                try:
                    _atomic_write(hminv_path, lambda p: hminv.save(p))
                except Exception:
                    pass
        pts = np.asarray(ch_pos_m, float)
        s2v = np.asarray(w.Surf2VolMat(geom, F(pts)).array())            # (n_ch x n_verts)
        A = s2v @ np.asarray(w.Matrix(hminv).array())                       # (n_ch x n_verts)

        src = np.asarray(source_rr_m, float)
        n_src = src.shape[0]
        dip_all = np.empty((3 * n_src, 6))
        dip_all[:, :3] = np.repeat(src, 3, axis=0)
        dip_all[:, 3:] = np.tile(np.eye(3), (n_src, 1))
        gain = np.empty((pts.shape[0], 3 * n_src))
        for start in range(0, 3 * n_src, int(chunk)):
            d = dip_all[start:start + int(chunk)]
            dsm = np.asarray(w.DipSourceMat(geom, F(d), "Brain").array())                 # (n_verts x n_d)
            ds2 = np.asarray(w.DipSource2InternalPotMat(geom, F(d), F(pts), "Brain").array())  # (n_ch x n_d)
            gain[:, start:start + d.shape[0]] = A @ dsm + ds2
    finally:
        if saved:
            os.dup2(saved[0], 1); os.dup2(saved[1], 2)
            os.close(saved[0]); os.close(saved[1])
    if not np.isfinite(gain).all():
        raise RuntimeError("OpenMEEG returned non-finite gain values (dipoles too close to a surface?)")
    return gain


def _tmp_path(path):
    """Sibling temp name that keeps the MNE-required suffix (e.g. -fwd.fif)."""
    d, b = os.path.split(path)
    return os.path.join(d, f".tmp{os.getpid()}_{b}")


def _atomic_write(path, writer):
    """Write via a temp file and rename, so a killed run never leaves a partial cache.

    MNE's FIF writers produce large files (a 2 mm forward is a few hundred MB);
    if the process dies mid-write the truncated file is still "present", and
    every later run fails on read with e.g. "No forward solutions in ...".
    """
    tmp = _tmp_path(path)
    try:
        writer(tmp)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass
        raise


def _read_cached(path, reader, label, overwrite=False):
    """Read a cache file, returning None (and quarantining it) if unusable."""
    if overwrite or not os.path.exists(path):
        return None
    try:
        return reader(path)
    except Exception as err:
        bad = path + ".corrupt"
        try:
            os.replace(path, bad)
        except OSError:
            bad = "(could not rename)"
        warnings.warn(
            f"Cached {label} could not be read ({type(err).__name__}: {err}). "
            f"Moved to {bad}; recomputing. If this keeps happening, check free disk "
            "space and avoid putting work_dir inside a cloud-synced folder."
        )
        return None


def _subject_bem_dir(subject, subjects_dir):
    return os.path.join(subjects_dir, subject, "bem")


def _bem_surface_paths(subject, subjects_dir):
    bem_dir = _subject_bem_dir(subject, subjects_dir)
    return {nm: os.path.join(bem_dir, f"{nm}.surf") for nm in _BEM_SURF_NAMES}


# Where FreeSurfer usually lives.  The macOS installer of FreeSurfer 7+ puts
# each release in its own folder (/Applications/freesurfer/7.4.1/bin/...), so
# /Applications/freesurfer itself has no bin/ -- every root below is therefore
# also searched one level down, newest version first.
_FS_DEFAULT_ROOTS = ("/Applications/freesurfer", "/usr/local/freesurfer", "/opt/freesurfer")
_FS_LICENSE_NAMES = ("license.txt", ".license")


def _has_watershed(fs_home):
    exe = os.path.join(fs_home, "bin", "mri_watershed")
    return os.path.isfile(exe) and os.access(exe, os.X_OK)


def _version_key(path):
    return tuple(int(x) for x in re.findall(r"\d+", os.path.basename(path.rstrip(os.sep))))


def _freesurfer_candidates(hint=None):
    roots = []

    def add(p):
        if p is None or not str(p).strip():
            return
        p = os.path.abspath(os.path.expanduser(str(p).strip()))
        if p not in roots:
            roots.append(p)

    add(hint)
    add(os.environ.get("FREESURFER_HOME"))
    try:
        add(mne.get_config("FREESURFER_HOME"))
    except Exception:
        pass
    exe = shutil.which("mri_watershed")
    if exe:                                             # already on PATH: <home>/bin/mri_watershed
        add(os.path.dirname(os.path.dirname(os.path.realpath(exe))))
    for r in _FS_DEFAULT_ROOTS:
        add(r)

    out = []
    for r in roots:
        subs = [d.rstrip(os.sep) for d in glob.glob(os.path.join(r, "*" + os.sep))]
        for c in [r] + sorted(subs, key=_version_key, reverse=True):
            if c not in out:
                out.append(c)
    return out


def configure_freesurfer(freesurfer_home=None, raise_error=False):
    """Find FreeSurfer and export it to THIS Python process.

    MNE launches ``mri_watershed`` with a copy of ``os.environ``, taken when
    reticulate started Python, so a later ``Sys.setenv()`` in R does not reach it.
    The environment is therefore set here.

    ``freesurfer_home`` may be the FreeSurfer folder itself or its parent
    (``/Applications/freesurfer`` for ``/Applications/freesurfer/7.4.1``).

    Returns dict(ok, freesurfer_home, bin_dir, license, searched, message).
    """
    searched = _freesurfer_candidates(freesurfer_home)
    home = next((c for c in searched if _has_watershed(c)), None)
    if home is None:
        msg = (
            "FreeSurfer not found: no bin/mri_watershed under "
            + ", ".join(searched)
            + ". Set freesurfer_home to the folder that contains bin/ (the macOS installer uses "
            "/Applications/freesurfer/<version>)."
        )
        if raise_error:
            raise RuntimeError(msg)
        return {"ok": False, "freesurfer_home": None, "bin_dir": None, "license": None,
                "searched": searched, "message": msg}

    bin_dir = os.path.join(home, "bin")
    os.environ["FREESURFER_HOME"] = home
    parts = [p for p in os.environ.get("PATH", "").split(os.pathsep) if p and p != bin_dir]
    os.environ["PATH"] = os.pathsep.join([bin_dir] + parts)

    lic = os.environ.get("FS_LICENSE")
    if not (lic and os.path.isfile(lic)):
        lic = next((os.path.join(home, n) for n in _FS_LICENSE_NAMES
                    if os.path.isfile(os.path.join(home, n))), None)
    msg = f"FreeSurfer: {home}"
    if lic is None:
        msg += (f" (no license file in {home} and FS_LICENSE is not set; if mri_watershed "
                "stops with a license error, copy license.txt there)")
    return {"ok": True, "freesurfer_home": home, "bin_dir": bin_dir, "license": lic,
            "searched": searched, "message": msg}


def check_bem_nesting(subject, subjects_dir, ico=3, conductivity=(0.3, 0.006, 0.3), verbose="ERROR"):
    """Do the three watershed surfaces nest (inner skull < outer skull < scalp)?

    This is the test that decides, per subject, between the watershed outer
    shells and the inflated ones (see ``_openmeeg_geometry``).  Returns
    dict(nested, message); ``nested`` is None when a surface is missing.
    """
    paths = _bem_surface_paths(subject, subjects_dir)
    missing = [nm for nm, p in paths.items() if not os.path.exists(p)]
    if missing:
        return {"nested": None, "message": "missing: " + ", ".join(missing)}
    try:
        mne.make_bem_model(subject=subject, ico=int(ico),
                           conductivity=tuple(float(c) for c in conductivity),
                           subjects_dir=subjects_dir, verbose=verbose)
    except RuntimeError as err:
        return {"nested": False, "message": str(err)}
    return {"nested": True, "message": "nested"}


def ensure_bem_surfaces(subject, subjects_dir, auto_watershed=True,
                        overwrite=True, verbose="ERROR", freesurfer_home=None):
    """Check that FreeSurfer/MNE BEM surfaces exist for ``subject``.

    Returns a dict with the surface paths, ``ok`` (all three present) and
    ``inner_skull_ok``.  If ``auto_watershed`` is True and surfaces are
    missing, FreeSurfer is located with ``configure_freesurfer`` (a clear
    error is raised if it cannot be found) and ``mne.bem.make_watershed_bem``
    is run.
    """
    mne.set_log_level(verbose)
    paths = _bem_surface_paths(subject, subjects_dir)
    present = {nm: os.path.exists(p) for nm, p in paths.items()}
    built = False

    if (not all(present.values())) and auto_watershed:
        configure_freesurfer(freesurfer_home, raise_error=True)
        # make_watershed_bem writes bem/watershed/* and copies them to bem/*.surf
        mne.bem.make_watershed_bem(
            subject=subject,
            subjects_dir=subjects_dir,
            overwrite=overwrite,
            verbose=verbose,
        )
        built = True
        present = {nm: os.path.exists(p) for nm, p in paths.items()}

    out = dict(paths)
    out["present"] = present
    out["ok"] = bool(all(present.values()))
    out["inner_skull_ok"] = bool(present["inner_skull"])
    out["bem_dir"] = _subject_bem_dir(subject, subjects_dir)
    out["built"] = built
    return out


def _surface_centroid_m(surf_path):
    rr, _ = mne.read_surface(surf_path)  # mm
    return np.asarray(rr, float).mean(axis=0) / 1000.0


def _infinite_medium_gain(source_rr_m, ch_pos_m, sigma=0.33):
    """Analytic free-orientation gain for an infinite homogeneous conductor.

    V(r_e) = (1 / 4*pi*sigma) * p . (r_e - r_s) / |r_e - r_s|^3

    Returns an array of shape (n_channels, 3 * n_sources) with columns ordered
    [src0_x, src0_y, src0_z, src1_x, ...] (MNE free-orientation layout).
    """
    src = np.asarray(source_rr_m, float)
    ch = np.asarray(ch_pos_m, float)
    d = ch[:, None, :] - src[None, :, :]               # (n_ch, n_src, 3)
    dist = np.linalg.norm(d, axis=2)                   # (n_ch, n_src)
    dist = np.maximum(dist, 1e-4)                      # 0.1 mm floor
    g = d / (dist ** 3)[..., None] / (4.0 * np.pi * float(sigma))
    return g.reshape(ch.shape[0], src.shape[0] * 3)


# --------------------------------------------------------------------------
# main entry point (called from R)
# --------------------------------------------------------------------------

def run_seeg_forward_sloreta(
    *,
    subject,
    subjects_dir,
    work_dir,
    sfreq,
    ch_names,
    ch_pos,
    data,
    out_prefix=None,
    cache_tag=None,                # name used for cache files (default: subject)
    # source space
    src_kind="volume",
    vol_pos_mm=2.0,
    mindist_mm=0.0,
    cortex_spacing="oct6",
    restrict_to_inner_skull=True,
    # conductor / forward
    forward_kind="openmeeg",
    conductivity=(0.3, 0.006, 0.3),
    openmeeg_ico=3,                # BEM mesh level for forward_kind="openmeeg" (3 ~ 1900 verts, 4 ~ 7700)
    openmeeg_chunk=4000,           # dipoles per OpenMEEG chunk (memory bound)
    openmeeg_layers="auto",        # "auto" | "inflated" | 3  (see _openmeeg_geometry)
    openmeeg_fallback="infinite",  # forward used if the OpenMEEG model cannot be built (None = raise)
    sphere_r0_mm=None,             # skeleton sphere for "infinite" (mm, tkrRAS); None -> inner-skull centroid
    sphere_radius_mm=None,         # None -> encloses all sources
    sigma_infinite=0.33,
    # inverse
    do_inverse=True,
    cache_forward=True,            # write -fwd.fif (a few hundred MB at 2 mm)
    cache_inverse=False,           # write -inv.fif (bigger than the forward, ~7 s to rebuild)
    method="sLORETA",              # MNE's own method name, used when inverse_method is None
    # Inverse estimator computed by this module. None uses MNE's apply_inverse_raw
    # with `method`.
    #   "sLORETA_block"    Pascual-Marqui 2002: the 3x3 resolution block is
    #                      inverted. Exact for a noise-free point source.
    #   "sLORETA_trace"    what MNE's method="sLORETA" computes, on this path.
    #   "sLORETA_compwise" each orientation component standardized separately.
    #   "dipole_scan"      goodness of fit of the best single dipole per grid point.
    #   "MNE"              weighted minimum norm, vector magnitude.
    inverse_method=None,
    also_estimators=(),            # extra estimators on the SAME gain/cov/lambda2
    snr=3.0,
    noise_cov_kind="identity",     # "identity" | "empirical" | "baseline" (needs baseline_data)
    baseline_data=None,            # (n_channels, n_times) pre-ictal data in the same units/reference
    lambda_data=None,              # (n_channels, n_times) sensor data of the localized window, for lambda_method="data_discrepancy"
    cov_method="ledoit_wolf",      # baseline covariance: "ledoit_wolf" | "oas" (numpy) | "shrunk" (needs scikit-learn) | "empirical"
    lambda_method="fixed",         # "fixed" (1/snr^2) | "data_discrepancy" (baseline cov + lambda_data)
    lambda_grid=(1e-4, 1e3),       # search range of lambda2 for "data_discrepancy"
    loose="auto",
    depth=None,
    # misc
    overwrite=False,
    verbose="ERROR",
    n_jobs=1,
    return_stc=False,
):
    """Forward model + sLORETA for a set of channel topographies.

    ``data`` : (n_channels, n_cols).  Each column is treated as one "sample"
    (e.g. one IC mixing column).  The returned ``mag_cols`` has shape
    (n_sources, n_cols) with the sLORETA magnitude of every source for every
    column.
    """
    mne.set_log_level(verbose)
    os.makedirs(work_dir, exist_ok=True)
    n_jobs = int(n_jobs)
    cache_tag = _sanitize(cache_tag if cache_tag else subject)

    forward_kind = str(forward_kind).lower()
    if forward_kind not in ("infinite", "openmeeg"):
        raise ValueError("forward_kind must be 'openmeeg' or 'infinite'")
    if forward_kind == "openmeeg" and float(mindist_mm) < 2.0:
        warnings.warn("forward_kind='openmeeg': raising mindist_mm to 2.0 (dipoles must stay off the inner skull).")
        mindist_mm = 2.0
    if src_kind not in ("volume", "cortex"):
        raise ValueError("src_kind must be 'volume' or 'cortex'")

    ch_names_in = [str(c) for c in ch_names]
    if not isinstance(ch_pos, dict):
        raise TypeError("ch_pos must be dict[name] -> (x, y, z) in mm")
    n_channels = len(ch_names_in)
    missing = [nm for nm in ch_names_in if nm not in ch_pos]
    if missing:
        raise ValueError(f"Missing positions for channels: {missing[:10]}")

    # FIF can only store ASCII channel names
    ch_names, renamed = _ascii_safe_names(ch_names_in)
    if renamed:
        shown = list(renamed.items())[:5]
        warnings.warn(
            f"{len(renamed)} channel name(s) contain characters the FIF format cannot store "
            f"and were renamed for MNE, e.g. {shown}. This affects only the cache files; "
            "the names returned to R are unchanged."
        )
    pos_by_safe = {safe: ch_pos[orig] for safe, orig in zip(ch_names, ch_names_in)}

    data = _as_2d_data(data, n_channels, allow_1d=True)
    n_cols = data.shape[1]

    # ------------------------------------------------------------------
    # Raw + montage (tkrRAS mm -> "head" m; trans=None => head == MRI)
    # ------------------------------------------------------------------
    ch_pos_m = {nm: np.asarray(pos_by_safe[nm], float).ravel()[:3] / 1000.0 for nm in ch_names}
    montage = mne.channels.make_dig_montage(ch_pos=ch_pos_m, coord_frame="head")
    info = mne.create_info(ch_names=ch_names, sfreq=float(sfreq), ch_types=["eeg"] * n_channels)
    raw = mne.io.RawArray(data, info, verbose=verbose)
    raw.set_montage(montage)
    raw.set_eeg_reference("average", projection=True, verbose=verbose)

    # ------------------------------------------------------------------
    # BEM surfaces (used for source restriction and/or conductor)
    # ------------------------------------------------------------------
    bem_info = ensure_bem_surfaces(subject, subjects_dir, auto_watershed=False, verbose=verbose)
    inner_skull = bem_info["inner_skull"] if bem_info["inner_skull_ok"] else None
    if forward_kind == "openmeeg" and not bem_info["ok"]:
        raise FileNotFoundError(
            f"forward_kind='openmeeg' needs bem/inner_skull.surf, outer_skull.surf and "
            f"outer_skin.surf under {bem_info['bem_dir']}. Run `mne watershed_bem` "
            "(or ensure_bem_surfaces(..., auto_watershed=True)) first, or use forward_kind='infinite'."
        )

    # ------------------------------------------------------------------
    # OpenMEEG preflight: build the geometry now (cheap) so that a bad BEM
    # falls back to `openmeeg_fallback` BEFORE cache names are decided
    # ------------------------------------------------------------------
    forward_kind_requested = forward_kind
    om_geom = None
    om_layers = None
    if forward_kind == "openmeeg":
        try:
            import openmeeg  # noqa: F401
            om_geom, om_nverts, om_layers = _openmeeg_geometry(
                subject, subjects_dir, openmeeg_ico, conductivity, layers=openmeeg_layers, verbose=verbose
            )
        except Exception as err:
            if openmeeg_fallback is None:
                raise
            warnings.warn(
                f"{subject}: OpenMEEG forward model unavailable ({type(err).__name__}: {err}); "
                f"falling back to forward_kind='{openmeeg_fallback}'."
            )
            forward_kind = str(openmeeg_fallback).lower()

    # ------------------------------------------------------------------
    # Source space (cached per subject + grid, NOT per channel set)
    # ------------------------------------------------------------------
    if src_kind == "volume":
        vol_tag = str(float(vol_pos_mm)).replace(".", "p")
        md_tag = str(float(mindist_mm)).replace(".", "p")
        restrict = bool(restrict_to_inner_skull and inner_skull is not None)
        src_prefix = f"{cache_tag}_vol{vol_tag}mm_md{md_tag}_{'skull' if restrict else 'sphere'}"
    else:
        src_prefix = f"{cache_tag}_cortex_{_sanitize(cortex_spacing)}"
    src_path = os.path.join(work_dir, f"{src_prefix}-src.fif")

    # forward/inverse cache key: channel names + positions (0.1 mm) + model params
    if out_prefix is None or str(out_prefix).strip() == "":
        key_src = "|".join(
            f"{nm}:{np.round(np.asarray(pos_by_safe[nm], float).ravel()[:3], 1).tolist()}" for nm in ch_names
        )
        fk_params = {
            "infinite": f"sig{float(sigma_infinite)}_r0{sphere_r0_mm}_R{sphere_radius_mm}",
            "openmeeg": f"om_ico{int(openmeeg_ico)}_{om_layers}_c{'-'.join(str(float(c)) for c in conductivity)}",
        }[forward_kind]
        h = hashlib.md5(f"{key_src}|{fk_params}|{src_prefix}".encode()).hexdigest()[:10]
        out_prefix = f"{cache_tag}_{src_prefix}_{forward_kind}_n{n_channels}_{h}"
    out_prefix = _sanitize(out_prefix)

    src = _read_cached(src_path, lambda p: mne.read_source_spaces(p, verbose=verbose),
                       "source space", overwrite)
    if src is None:
        if subjects_dir is None or str(subjects_dir).strip() == "":
            raise ValueError("subjects_dir is required for source space creation.")
        if src_kind == "volume":
            kwargs = dict(
                subject=subject,
                subjects_dir=subjects_dir,
                pos=float(vol_pos_mm),
                mindist=float(mindist_mm),
                add_interpolator=False,
                verbose=verbose,
            )
            if restrict_to_inner_skull and inner_skull is not None:
                kwargs["surface"] = inner_skull
            else:
                if restrict_to_inner_skull:
                    warnings.warn(
                        f"{subject}: bem/inner_skull.surf not found; the volume grid is "
                        "bounded by a 95 mm sphere instead of the inner skull."
                    )
            src = mne.setup_volume_source_space(**kwargs)
        else:
            src = mne.setup_source_space(
                subject=subject,
                subjects_dir=subjects_dir,
                spacing=cortex_spacing,
                add_dist=False,
                verbose=verbose,
            )
        _atomic_write(src_path, lambda p: mne.write_source_spaces(p, src, overwrite=True))

    # ------------------------------------------------------------------
    # Conductor model
    # ------------------------------------------------------------------
    # concentric-sphere model: only a skeleton for make_forward_solution; its
    # gain matrix is replaced below ("infinite": analytic, "openmeeg": BEM)
    if sphere_r0_mm is None:
        r0 = _surface_centroid_m(inner_skull) if inner_skull is not None else np.zeros(3)
    else:
        r0 = np.asarray(sphere_r0_mm, float).ravel()[:3] / 1000.0
    all_rr = np.concatenate([s["rr"][s["inuse"].astype(bool)] for s in src])
    max_src_r = float(np.max(np.linalg.norm(all_rr - r0, axis=1)))
    if sphere_radius_mm is None:
        # innermost shell (0.90 R) must enclose every source, otherwise
        # MNE silently zeroes the gain of sources outside it
        head_radius = max_src_r / 0.90 + 0.005
    else:
        head_radius = float(sphere_radius_mm) / 1000.0
    conductor = mne.make_sphere_model(r0=r0, head_radius=head_radius, verbose=verbose)

    # ------------------------------------------------------------------
    # Forward (cached per channel set + forward kind)
    # ------------------------------------------------------------------
    fwd_path = os.path.join(work_dir, f"{out_prefix}-fwd.fif")
    n_src_planned = int(sum(int(np.sum(sp["inuse"])) for sp in src))
    fwd = _read_cached(fwd_path, lambda p: mne.read_forward_solution(p, verbose=verbose),
                       "forward solution", overwrite) if cache_forward else None
    if fwd is None:
        est = estimate_cache_bytes(n_channels, n_src_planned, cache_forward, cache_inverse and do_inverse)
        _check_disk_space(work_dir, est["total"], "forward/inverse cache")
        # The sphere formula is singular when a contact lies on the ray between
        # the sphere centre and an (equivalent) dipole; for "infinite" the gain
        # is replaced anyway, so silence those numpy warnings there.
        with np.errstate(divide="ignore", invalid="ignore"):
            fwd = mne.make_forward_solution(
                info=raw.info,
                trans=None,
                src=src,
                bem=conductor,
                meg=False,
                eeg=True,
                mindist=float(mindist_mm),
                n_jobs=n_jobs,
                verbose=verbose,
            )
        if forward_kind == "infinite":
            # replace the gain matrix by the infinite-medium analytic gain,
            # evaluated at the true contact positions
            src_rr = fwd["source_rr"]                       # (n_src, 3) head(=MRI) m
            pos = np.array([ch["loc"][:3] for ch in fwd["info"]["chs"]])
            gain = _infinite_medium_gain(src_rr, pos, sigma=sigma_infinite)
            assert gain.shape == fwd["sol"]["data"].shape, (gain.shape, fwd["sol"]["data"].shape)
            fwd["sol"]["data"] = gain
            fwd["_orig_sol"] = gain.copy()
        if forward_kind == "openmeeg":
            src_rr = fwd["source_rr"]
            pos = np.array([ch["loc"][:3] for ch in fwd["info"]["chs"]])
            hminv_path = os.path.join(work_dir, f"{cache_tag}_openmeeg_ico{int(openmeeg_ico)}_{om_layers}_hminv.bin")
            gain = _openmeeg_internal_gain(
                subject, subjects_dir, openmeeg_ico, conductivity, src_rr, pos,
                chunk=openmeeg_chunk, hminv_path=hminv_path, verbose=verbose,
                geom=om_geom, n_verts=om_nverts,
            )
            assert gain.shape == fwd["sol"]["data"].shape, (gain.shape, fwd["sol"]["data"].shape)
            fwd["sol"]["data"] = gain
            fwd["_orig_sol"] = gain.copy()
        if cache_forward:
            _atomic_write(fwd_path, lambda p: mne.write_forward_solution(p, fwd, overwrite=True))
            # always use the on-disk (float32) version so results do not depend
            # on whether the cache existed before this call
            fwd = mne.read_forward_solution(fwd_path, verbose=verbose)

    vertices = np.asarray(fwd["src"][0]["vertno"], dtype=int)
    rr_m = np.asarray(fwd["source_rr"], float)              # (n_sources, 3) m, MRI/tkr frame

    outputs = {
        "src": src_path,
        "fwd": fwd_path if cache_forward else None,
        "inv": None,
        "forward_kind": forward_kind,
        "forward_kind_requested": forward_kind_requested,
        "openmeeg_layers": om_layers,
        "src_kind": src_kind,
        "n_channels": int(n_channels),
        "n_cols": int(n_cols),
        "n_sources": int(rr_m.shape[0]),
        "vertices": vertices,
        "rr_m": rr_m,
        "ch_names": ch_names_in,
        "ch_names_mne": ch_names,
        "ch_names_renamed": renamed,
    }

    if not do_inverse:
        return outputs

    # ------------------------------------------------------------------
    # Inverse (cached for the data-independent 'identity' covariance)
    # ------------------------------------------------------------------
    if noise_cov_kind not in ("identity", "empirical", "baseline"):
        raise ValueError("noise_cov_kind must be 'identity', 'empirical' or 'baseline'")
    if noise_cov_kind == "baseline" and baseline_data is None:
        warnings.warn("noise_cov_kind='baseline' but no baseline_data given; using the identity covariance.")
        noise_cov_kind = "identity"

    loose_tag = "auto" if isinstance(loose, str) else str(float(loose)).replace(".", "p")
    depth_tag = "none" if depth is None else str(float(depth)).replace(".", "p")
    inv_path = os.path.join(work_dir, f"{out_prefix}_cov-{noise_cov_kind}_loose-{loose_tag}_depth-{depth_tag}-inv.fif")

    cache_inv = bool(cache_inverse) and noise_cov_kind == "identity"
    inv = None
    if cache_inv:
        inv = _read_cached(inv_path, lambda p: mne.minimum_norm.read_inverse_operator(p, verbose=verbose),
                           "inverse operator", overwrite)

    # The noise covariance is always built: the estimators in this module need it for
    # whitening even when a cached inverse operator is read.
    if noise_cov_kind == "identity":
        cov = mne.make_ad_hoc_cov(raw.info, verbose=verbose)
    elif noise_cov_kind == "baseline":
        base = _as_2d_data(baseline_data, n_channels, allow_1d=False)
        raw_b = mne.io.RawArray(base, info.copy(), verbose=verbose)
        raw_b.set_montage(montage)
        raw_b.set_eeg_reference("average", projection=True, verbose=verbose)
        cov, cov_method = _baseline_covariance(raw_b, cov_method, verbose=verbose)
    else:
        if n_cols < 2 * n_channels:
            raise ValueError(
                f"noise_cov_kind='empirical' estimates the covariance from `data` itself, which "
                f"here has {n_cols} column(s) for {n_channels} channels - that is not a noise "
                "estimate. Use noise_cov_kind='baseline' with baseline_data, or 'identity'.")
        cov = mne.compute_raw_covariance(raw, verbose=verbose)

    if inv is None:
        inv = mne.minimum_norm.make_inverse_operator(
            raw.info, fwd, cov, loose=loose, depth=depth, verbose=verbose
        )
        if cache_inv:
            est = estimate_cache_bytes(n_channels, rr_m.shape[0], cache_forward=False, cache_inverse=True)
            _check_disk_space(work_dir, est["total"], "inverse operator cache")
            _atomic_write(inv_path, lambda p: mne.minimum_norm.write_inverse_operator(p, inv, overwrite=True))
            inv = mne.minimum_norm.read_inverse_operator(inv_path, verbose=verbose)

    lambda2_fixed = 1.0 / (float(snr) ** 2)
    gcv_info = None
    lm = str(lambda_method).lower()
    if lm not in ("fixed", "data_discrepancy"):
        raise ValueError("lambda_method must be 'fixed' or 'data_discrepancy'")
    if lm == "data_discrepancy" and (noise_cov_kind != "baseline" or lambda_data is None):
        warnings.warn("lambda_method='data_discrepancy' needs noise_cov_kind='baseline' and lambda_data; "
                      "using the fixed lambda2 = 1/snr^2 instead.")
        lm = "fixed"
    if lm == "data_discrepancy":
        # One lambda2 per seizure, from the measured sensor data of the localized
        # window, applied to every IC topography (see _data_discrepancy_lambda2).
        dat = _as_2d_data(lambda_data, n_channels, allow_1d=False)
        dat = dat - dat.mean(axis=1, keepdims=True)
        raw_d = mne.io.RawArray(dat, info.copy(), verbose=verbose)
        raw_d.set_montage(montage)
        raw_d.set_eeg_reference("average", projection=True, verbose=verbose)
        lam_d, gcv_info = _data_discrepancy_lambda2(inv, raw_d, (lambda_grid[0], lambda_grid[1], 200), lambda2_fixed)
        lambda2_cols = np.full(n_cols, lam_d)
    else:
        lambda2_cols = np.full(n_cols, lambda2_fixed)

    # ------------------------------------------------------------------
    # Estimators computed here rather than by MNE. They all use lambda2_cols from
    # above, so the maps differ only by estimator.
    # ------------------------------------------------------------------
    primary = None if inverse_method is None else str(inverse_method)
    extra = tuple(dict.fromkeys(str(m) for m in (also_estimators or ())))
    wanted = tuple(dict.fromkeys(([] if primary is None else [primary]) + list(extra)))
    _bad = [m for m in wanted if m not in ESTIMATORS]
    if _bad:
        raise ValueError(f"unknown estimator(s) {_bad}; choose from {ESTIMATORS}, or leave "
                         "inverse_method=None to use MNE's own `method`")

    maps_by_method = {}
    lambda2_info = None
    if wanted:
        P, _ = _projector(raw.info, ch_names)
        W, rank = _whitener(np.asarray(cov.data, float), P)
        Gw = W @ np.asarray(fwd["sol"]["data"], float)          # (rank, 3 * n_src)
        Mw = W @ np.asarray(data, float)                        # (rank, n_cols)
        # MNE's convention: scale the whitened gain so that trace(Gw Gw^T) = rank.
        # This makes lambda2 = 1/SNR^2 scale-free and gives lambda2_cols the same
        # meaning as in MNE's operator.
        gain_scale = float(np.sqrt(rank / max(np.sum(Gw ** 2), 1e-300)))
        Gw = Gw * gain_scale
        U, sv, _ = np.linalg.svd(Gw, full_matrices=False)
        lambda2_info = {"rank": int(rank), "gain_scale": gain_scale,
                        "lambda2_cols": np.asarray(lambda2_cols, float)}

        need_blocks = any(m.startswith("sLORETA") for m in wanted)
        same_lambda = bool(np.allclose(lambda2_cols, lambda2_cols[0]))
        B = None
        for j in range(n_cols):
            if need_blocks and (B is None or not same_lambda):
                Cm_inv = U @ ((1.0 / (sv ** 2 + float(lambda2_cols[j])))[:, None] * U.T)
                B = _resolution_blocks(Gw, Cm_inv)
            mj = inverse_estimator_maps(Gw, Mw[:, j], float(lambda2_cols[j]),
                                        methods=wanted, B=B, svd=(U, sv))
            for k, v in mj.items():
                maps_by_method.setdefault(k, np.empty((v.shape[0], n_cols)))[:, j] = v

    if primary is not None:
        est = maps_by_method[primary]
        stc = None
    elif np.allclose(lambda2_cols, lambda2_cols[0]):
        stc = mne.minimum_norm.apply_inverse_raw(
            raw, inv, lambda2=float(lambda2_cols[0]), method=method, verbose=verbose
        )
        est = np.asarray(stc.data, float)
    else:
        cols = []
        for j in range(n_cols):
            raw_j = mne.io.RawArray(data[:, j:j + 1], raw.info.copy(), verbose=verbose)
            stc_j = mne.minimum_norm.apply_inverse_raw(
                raw_j, inv, lambda2=float(lambda2_cols[j]), method=method, verbose=verbose
            )
            cols.append(np.asarray(stc_j.data, float)[:, 0])
            stc = stc_j
        est = np.stack(cols, axis=1)
    lambda2 = float(np.median(lambda2_cols))

    # est: (n_sources, n_cols) – for free-orientation volume sources this is
    # already the vector norm per source.
    if est.shape[0] != rr_m.shape[0]:
        raise RuntimeError(
            f"Source count mismatch: stc has {est.shape[0]} sources, fwd has {rr_m.shape[0]}."
        )
    stc_vertices = np.asarray(stc.vertices[0], dtype=int) if stc is not None else vertices
    if not np.array_equal(stc_vertices, vertices):
        # should never happen, but keep rr_m consistent with the estimate
        rr_all = fwd["src"][0]["rr"]
        rr_m = np.asarray(rr_all[stc_vertices], float)
        vertices = stc_vertices
        outputs["rr_m"] = rr_m
        outputs["vertices"] = vertices
        outputs["n_sources"] = int(rr_m.shape[0])

    mag_cols = np.abs(est)                                   # (n_sources, n_cols)
    mag = np.sqrt(np.mean(est ** 2, axis=1))                 # RMS across columns

    # per-source sensitivity of the implant (lead-field norm), for coverage masks
    G = np.asarray(fwd["sol"]["data"], float)
    sens = np.sqrt((G ** 2).reshape(G.shape[0], -1, 3).sum(axis=(0, 2)))
    sens_norm = sens / (np.max(sens) if np.max(sens) > 0 else 1.0)

    outputs.update({
        "inv": inv_path if cache_inv else None,
        "mag_cols": mag_cols,
        "mag": mag,
        "lambda2": float(lambda2),
        "lambda2_cols": np.asarray(lambda2_cols, float),
        "inverse_method": (str(method) if primary is None else primary),
        "estimators": tuple(maps_by_method.keys()),
        "mag_cols_by_method": {k: np.abs(v) for k, v in maps_by_method.items()},
        "lambda2_info": lambda2_info,
        "lambda_method": lm,
        "gcv": gcv_info,
        "noise_cov_kind": noise_cov_kind,
        "cov_method": cov_method if noise_cov_kind == "baseline" else None,
        "method": str(method),
        "sensitivity": sens_norm,
        "sensitivity_raw": sens,
    })
    if return_stc:
        outputs["stc"] = stc
    return outputs


# --------------------------------------------------------------------------
# Inverse estimators computed on one shared gain matrix
#
# All estimators use the same whitened gain, noise covariance and lambda^2, so
# differences between the maps are differences between the estimators.
#
# Estimators
# ----------
# "MNE"              ||j_v||, weighted minimum norm.
# "sLORETA_block"    Pascual-Marqui (2002): the 3x3 resolution block for each
#                    source is inverted, giving sqrt(j_v^T B_v^-1 j_v). Zero
#                    localization error for a noise-free point source.
# "sLORETA_trace"    ||j_v|| / sqrt(trace(B_v)): the vector norm divided by one
#                    scalar per source location. This is what MNE's
#                    method="sLORETA" computes for a free-orientation source
#                    space (see prepare_inverse_operator).
# "sLORETA_compwise" each component standardized by its own diagonal element and
#                    then combined.
# "dipole_scan"      Fraction of the whitened measurement power explained by the
#                    best-fitting single dipole at each grid point. No
#                    regularization enters.
# --------------------------------------------------------------------------

ESTIMATORS = ("MNE", "sLORETA_block", "sLORETA_trace", "sLORETA_compwise", "dipole_scan")


def _projector(info, ch_names):
    """(n_ch, n_ch) projector for the SSP operators in ``info``.

    With ``set_eeg_reference("average", projection=True)`` this is the centering
    projector.  It is applied to the gain and to the data so that both live in
    the same subspace; any constant reference shift is annihilated by it, which
    is why a prior common-average reference in the recording does no harm.
    """
    P, nproj, _ = _mne_make_projector()(info["projs"], list(ch_names))
    return np.asarray(P, float), int(nproj)


def _mne_make_projector():
    """``make_projector`` has moved between MNE versions; find it wherever it is."""
    import importlib
    for mod in ("mne._fiff.proj", "mne.io.proj", "mne.io.pick", "mne"):
        try:
            fn = getattr(importlib.import_module(mod), "make_projector", None)
        except Exception:
            continue
        if callable(fn):
            return fn
    raise ImportError("could not locate mne's make_projector in this MNE version")


def _whitener(C, P, rank_tol=1e-10):
    """``W`` with ``W (P C P^T) W^T = I`` on the retained subspace.

    Returns (W, rank) where W has shape (rank, n_ch) and already contains ``P``,
    so ``W @ x`` both projects and whitens.  The rank is the number of retained
    eigenvalues, i.e. n_ch - 1 for an average-referenced montage: shrinkage
    covariance estimators put a floor on the eigenvalue in the projector's null
    space, and dropping it here is what keeps that floor out of the whitener.
    """
    C = np.asarray(C, float)
    if C.ndim == 1:
        # noise_cov_kind='identity' goes through mne.make_ad_hoc_cov(), which
        # returns a DIAGONAL covariance: cov.data is a vector of per-channel
        # variances, not a matrix. make_inverse_operator() accepts that, but the
        # projector and eigendecomposition below need the full form.
        C = np.diag(C)
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        raise ValueError(f"noise covariance must be square; got shape {C.shape}")
    Cp = P @ C @ P.T
    Cp = 0.5 * (Cp + Cp.T)
    w, V = np.linalg.eigh(Cp)
    if w.max() <= 0:
        raise ValueError("noise covariance is not positive")
    keep = w > rank_tol * w.max()
    W = (V[:, keep] / np.sqrt(w[keep])).T @ P
    return np.ascontiguousarray(W), int(keep.sum())


def lambda2_from_svd(s, c, n_dof, method="discrepancy", snr=3.0,
                     grid=(1e-8, 1e10, 600)):
    """Regularization parameter in the whitened SVD basis.

    ``s`` singular values of the whitened gain, ``c = U^T m_w`` the whitened
    data in that basis, ``n_dof`` the rank.  After whitening with a calibrated
    covariance the noise has unit variance per degree of freedom, so:

    "discrepancy" smallest lambda^2 whose residual power reaches ``n_dof``
                  (Morozov).
    "gcv"         minimizer of generalized cross-validation.
    "fixed"       1/snr^2.
    """
    method = str(method).lower()
    fixed = 1.0 / float(snr) ** 2
    if method == "fixed":
        return fixed, {"method": "fixed", "saturated": False}
    lo, hi, n = grid
    lams = np.logspace(np.log10(lo), np.log10(hi), int(n))
    s2 = np.asarray(s, float)[:, None] ** 2
    f = lams[None, :] / (s2 + lams[None, :])              # (n_dof, n_lam)
    c2 = np.asarray(c, float)[:, None] ** 2
    resid = np.sum((f ** 2) * c2, axis=0)                 # residual power
    total = float(np.sum(c2))
    info = {"method": method, "total_power": total, "n_dof": int(n_dof),
            "whitened_snr": float(max(total / max(n_dof, 1) - 1.0, 0.0) ** 0.5)}
    if method == "discrepancy":
        if total <= n_dof:
            # no power above the calibrated noise floor; maximal regularization
            # would flatten the map into the null space
            info.update(saturated=True, reason="power_below_noise_floor")
            return fixed, info
        hit = np.nonzero(resid >= n_dof)[0]
        if len(hit) == 0:
            info.update(saturated=True, reason="grid_exhausted")
            return float(lams[-1]), info
        info.update(saturated=bool(hit[0] >= len(lams) - 1), reason="ok")
        return float(lams[hit[0]]), info
    if method == "gcv":
        denom = np.sum(f, axis=0) ** 2
        g = np.where(denom > 0, resid / np.maximum(denom, 1e-300), np.inf)
        k = int(np.argmin(g))
        info.update(saturated=bool(k in (0, len(lams) - 1)), reason="ok")
        return float(lams[k]), info
    raise ValueError("lambda method must be 'discrepancy', 'gcv' or 'fixed'")


def _resolution_blocks(Gw, Cm_inv, chunk=4000):
    """``B_v = G_v^T Cm^-1 G_v`` for every source: (n_src, 3, 3).

    Independent of the data, so it is computed once and reused for every
    topography column.  Chunked over sources to bound memory.
    """
    rank, n3 = Gw.shape
    n_src = n3 // 3
    B = np.empty((n_src, 3, 3))
    for a in range(0, n_src, int(chunk)):
        b = min(a + int(chunk), n_src)
        g = Gw[:, 3 * a:3 * b].reshape(rank, b - a, 3)
        B[a:b] = np.einsum("isc,isd->scd", g, np.einsum("ij,jsk->isk", Cm_inv, g),
                           optimize=True)
    return B


def _dipole_scan(Gw, mw, chunk=4000, eps=1e-10):
    """Explained power fraction, fitted moment and residual for a single dipole.

    At source v the moment is the least-squares solution over the three columns
    ``G_v``, so the explained power is ``m^T P_v m`` with ``P_v`` the orthogonal
    projector onto span(G_v).  Returned as a fraction of ``||m||^2``, i.e. the
    goodness of fit of a one-dipole model at that location.
    """
    rank, n3 = Gw.shape
    n_src = n3 // 3
    mm = float(mw @ mw)
    gof = np.empty(n_src)
    mom = np.empty((n_src, 3))
    for a in range(0, n_src, int(chunk)):
        b = min(a + int(chunk), n_src)
        g = Gw[:, 3 * a:3 * b].reshape(rank, b - a, 3)
        GtG = np.einsum("isc,isd->scd", g, g, optimize=True)
        Gtm = np.einsum("isc,i->sc", g, mw, optimize=True)
        tr = np.maximum(np.einsum("scc->s", GtG) / 3.0, 1e-300)
        GtGr = GtG + (eps * tr)[:, None, None] * np.eye(3)[None]
        q = np.linalg.solve(GtGr, Gtm[:, :, None])[:, :, 0]
        mom[a:b] = q
        gof[a:b] = np.einsum("sc,sc->s", Gtm, q) / (mm if mm > 0 else 1.0)
    return np.clip(gof, 0.0, 1.0), mom


def inverse_estimator_maps(Gw, mw, lambda2, methods=("sLORETA_block",), B=None,
                           svd=None, chunk=4000, block_ridge=1e-8):
    """Per-source scalar maps for one whitened measurement vector.

    Gw : (rank, 3 * n_src) whitened gain
    mw : (rank,) whitened measurement
    Returns {method: (n_src,) array}.  ``B`` and ``svd`` may be passed in so the
    expensive data-independent parts are shared across topography columns.
    """
    methods = tuple(methods)
    bad = [m for m in methods if m not in ESTIMATORS]
    if bad:
        raise ValueError(f"unknown estimator(s) {bad}; choose from {ESTIMATORS}")
    out = {}

    if methods == ("dipole_scan",):
        out["dipole_scan"] = _dipole_scan(Gw, mw, chunk=chunk)[0]
        return out

    if svd is None:
        U, s, _ = np.linalg.svd(Gw, full_matrices=False)
    else:
        U, s = svd
    Cm_inv = U @ ((1.0 / (s ** 2 + float(lambda2)))[:, None] * U.T)
    J = (Gw.T @ (Cm_inv @ mw)).reshape(-1, 3)              # (n_src, 3)

    if "MNE" in methods:
        out["MNE"] = np.linalg.norm(J, axis=1)
    if "dipole_scan" in methods:
        out["dipole_scan"] = _dipole_scan(Gw, mw, chunk=chunk)[0]
    if any(m.startswith("sLORETA") for m in methods):
        if B is None:
            B = _resolution_blocks(Gw, Cm_inv, chunk=chunk)
        if "sLORETA_compwise" in methods:
            diag = np.maximum(np.einsum("scc->sc", B), 1e-300)
            out["sLORETA_compwise"] = np.sqrt(np.sum(J ** 2 / diag, axis=1))
        if "sLORETA_trace" in methods:
            trB = np.maximum(np.einsum("scc->s", B), 1e-300)
            out["sLORETA_trace"] = np.linalg.norm(J, axis=1) / np.sqrt(trB)
        if "sLORETA_block" in methods:
            tr = np.maximum(np.einsum("scc->s", B) / 3.0, 1e-300)
            Br = B + (float(block_ridge) * tr)[:, None, None] * np.eye(3)[None]
            sol = np.linalg.solve(Br, J[:, :, None])[:, :, 0]
            out["sLORETA_block"] = np.sqrt(np.maximum(np.einsum("sc,sc->s", J, sol), 0.0))
    return out


# --------------------------------------------------------------------------
# utilities for R
# --------------------------------------------------------------------------

def _shrinkage_intensity(X, S, method):
    """Ledoit-Wolf (2004) or OAS (Chen et al. 2010) shrinkage toward the scaled identity."""
    p, n = X.shape
    mu = np.trace(S) / p
    delta2 = np.sum((S - mu * np.eye(p)) ** 2) / p
    if delta2 <= 0:
        return 0.0
    if method == "oas":
        tr_s2 = np.sum(S * S); tr_s = np.trace(S)
        num = (1.0 - 2.0 / p) * tr_s2 + tr_s ** 2
        den = (n + 1.0 - 2.0 / p) * (tr_s2 - tr_s ** 2 / p)
        rho = num / den if den > 0 else 1.0
    else:                                                # ledoit_wolf
        beta2 = 0.0
        for t in range(n):
            x = X[:, t:t + 1]
            beta2 += np.sum((x @ x.T - S) ** 2)
        beta2 /= (n * n * p)
        rho = min(beta2, delta2) / delta2
    return float(min(max(rho, 0.0), 1.0))


def _baseline_covariance(raw_b, cov_method="ledoit_wolf", verbose="ERROR"):
    """Noise covariance from a baseline Raw.  scikit-learn is optional:
    "shrunk" uses MNE's cross-validated shrinkage when sklearn is present and
    falls back to a numpy Ledoit-Wolf otherwise; "ledoit_wolf" / "oas" never
    need sklearn."""
    method = str(cov_method).lower()
    if method == "shrunk":
        try:
            import sklearn  # noqa: F401
            return mne.compute_raw_covariance(raw_b, method="shrunk", rank=None, verbose=verbose), "shrunk"
        except (ImportError, ValueError, RuntimeError):
            warnings.warn("scikit-learn not available: using a numpy Ledoit-Wolf shrinkage for the baseline covariance.")
            method = "ledoit_wolf"
    cov = mne.compute_raw_covariance(raw_b, method="empirical", rank=None, verbose=verbose)
    if method == "empirical":
        return cov, "empirical"
    if method not in ("ledoit_wolf", "oas"):
        raise ValueError("cov_method must be 'ledoit_wolf', 'oas', 'shrunk' or 'empirical'")
    X = raw_b.copy().apply_proj(verbose=verbose).get_data()
    X = X - X.mean(axis=1, keepdims=True)
    S = np.asarray(cov.data, float)
    rho = _shrinkage_intensity(X, S, method)
    mu = np.trace(S) / S.shape[0]
    S_shr = (1.0 - rho) * S + rho * mu * np.eye(S.shape[0])
    cov_shr = mne.Covariance(S_shr, cov.ch_names, cov["bads"], cov["projs"], cov["nfree"])
    return cov_shr, f"{method}(rho={rho:.3f})"


def _whitened_coeffs(inv, raw, fallback=1.0 / 9.0):
    """Singular values of the whitened gain and the data coefficients in that basis."""
    from mne.minimum_norm.inverse import prepare_inverse_operator

    inv_p = prepare_inverse_operator(inv, nave=1, lambda2=fallback, method="MNE", verbose="ERROR")
    sing = np.asarray(inv_p["sing"], float)
    U = np.asarray(inv_p["eigen_fields"]["data"], float)
    W = np.asarray(inv_p["whitener"], float)
    P = np.asarray(inv_p["proj"], float)
    n_nzero = int(np.sum(sing > 0))
    C = U[:n_nzero] @ (W @ (P @ raw.get_data()))                  # (n_nzero, n_cols)
    return sing[:n_nzero], C, n_nzero


def _data_discrepancy_lambda2(inv, raw, grid=(1e-4, 1e3, 200), fallback=1.0 / 9.0, min_snr=1.0):
    """Morozov's discrepancy principle on the MEASURED data of the localized window.

    The principle is applied to the sensor data y(t) of the localized window
    (signal + noise, full rank), whitened with the baseline covariance. It is not
    applied to single IC topographies: a mixing column is a rank-1, essentially
    noise-free pattern, so its residual says nothing about the noise level. With
    c_i(t) the coefficients of the whitened y(t) in the SVD basis of the whitened
    gain, the expected residual is

        R(lambda2) = sum_i (lambda2 / (s_i^2 + lambda2))^2 * mean_t c_i(t)^2

    and lambda2 is the smallest grid value with R >= n_nzero. The single value is
    applied to every retained IC of the seizure.

    If the whitened amplitude SNR of the window is below ``min_snr`` (signal
    power below noise power) the criterion is only met at very large lambda2,
    so the fixed ``fallback`` is used and ``fell_back`` is set.
    """
    sing, C, n_nzero = _whitened_coeffs(inv, raw, fallback)
    c2 = np.mean(C ** 2, axis=1)                                    # mean power per SVD mode
    total = float(c2.sum())
    snr = max(total / n_nzero - 1.0, 0.0) ** 0.5                    # whitened amplitude SNR of the window
    lo, hi, n = grid
    lams = np.logspace(np.log10(lo), np.log10(hi), int(n))
    f = lams[None, :] / (sing[:, None] ** 2 + lams[None, :])
    resid = ((f ** 2) * c2[:, None]).sum(axis=0)
    fell_back = False
    if snr < float(min_snr):
        # Signal power below the calibrated noise power: the residual criterion is
        # then met only at very large lambda2 (over-smoothed maps), so do not trust it.
        lam, fell_back = fallback, True
    else:
        hit = np.nonzero(resid >= n_nzero)[0]
        if len(hit) == 0 or hit[0] >= int(n) - 1:
            lam, fell_back = fallback, True
        else:
            lam = float(lams[hit[0]])
    if fell_back:
        warnings.warn(
            f"data discrepancy principle: whitened SNR of the localized window below {min_snr:g} "
            f"(whitened SNR {snr:.2f}); using lambda2 = {fallback:.4g}."
        )
    return float(lam), {"grid": lams, "residual": resid, "n_nzero": n_nzero, "whitened_snr": float(snr),
                        "fell_back": bool(fell_back), "source": "data"}


def read_source_grid(src_path):
    """Return dict(vertices, rr_m) of the in-use sources of a saved source space."""
    src = mne.read_source_spaces(src_path, verbose="ERROR")
    s = src[0]
    vert = np.asarray(s["vertno"], dtype=int)
    return {"vertices": vert, "rr_m": np.asarray(s["rr"][vert], float), "n_sources": int(len(vert))}


def tkr_to_scanner_matrix(t1_path):
    """4x4 matrix (mm) mapping FreeSurfer surface RAS (tkrRAS) -> scanner RAS.

    Uses the MGH header of ``T1.mgz``: vox2ras @ inv(vox2ras_tkr).
    """
    import nibabel as nib

    img = nib.load(str(t1_path))
    hdr = img.header
    vox2ras = np.asarray(img.affine, float)
    if hasattr(hdr, "get_vox2ras_tkr"):
        vox2tkr = np.asarray(hdr.get_vox2ras_tkr(), float)
    else:
        # generic fallback: FreeSurfer's tkr convention (centered voxel grid)
        zooms = np.asarray(hdr.get_zooms()[:3], float)
        shape = np.asarray(img.shape[:3], float)
        M = vox2ras[:3, :3] / zooms                      # direction cosines
        vox2tkr = np.eye(4)
        vox2tkr[:3, :3] = M * zooms
        vox2tkr[:3, 3] = -M @ (zooms * shape / 2.0)
    return vox2ras @ np.linalg.inv(vox2tkr)


def _t1_path(subject, subjects_dir, t1_path=None):
    if t1_path is not None and str(t1_path).strip():
        return str(t1_path)
    if subject is None or subjects_dir is None:
        return None
    p = os.path.join(subjects_dir, subject, "mri", "T1.mgz")
    return p if os.path.exists(p) else None


def save_source_volume_nifti(
    values,
    src_path,
    out_path,
    vertices=None,
    subject=None,
    subjects_dir=None,
    t1_path=None,
    t1_resolution=False,
    out_path_t1=None,
    interpolation="linear",
    dest="mri",
    dtype="float32",
    verbose="ERROR",
):
    """Write a per-source vector as a NIfTI volume.

    Parameters
    ----------
    values : array (n_sources,)
        One value per in-use source (same order as ``rr_m`` / ``vertices``
        returned by ``run_seeg_forward_sloreta``).
    src_path : str
        The ``-src.fif`` file of the grid the values live on.
    out_path : str
        Output ``.nii.gz`` at the source-grid resolution (e.g. 2 mm).  The
        affine maps voxels to scanner RAS of the subject's T1 (``dest="mri"``)
        or to surface RAS (``dest="surf"``).
    vertices : array | None
        Source-space vertex numbers of ``values``.  If None, the in-use
        vertices of the source space are assumed.
    t1_resolution : bool
        Additionally resample the grid volume onto the T1.mgz voxel grid
        (written to ``out_path_t1``; default: ``<out_path>`` with
        ``_T1res`` inserted).  Requires nibabel + scipy.
    interpolation : "linear" | "nearest"
        Interpolation used for the T1-resolution resampling.
    """
    import nibabel as nib

    mne.set_log_level(verbose)
    src = mne.read_source_spaces(src_path, verbose=verbose)
    s = src[0]
    if s["type"] != "vol":
        raise ValueError("save_source_volume_nifti only supports volume source spaces.")

    values = np.asarray(values, float).ravel()
    if vertices is None:
        vertices = np.asarray(s["vertno"], dtype=int)
    else:
        vertices = np.asarray(vertices, dtype=int).ravel()
    if values.shape[0] != vertices.shape[0]:
        raise ValueError(
            f"values has {values.shape[0]} entries but vertices has {vertices.shape[0]}."
        )
    order = np.argsort(vertices)
    vertices = vertices[order]
    values = values[order]
    values = np.where(np.isfinite(values), values, 0.0)

    stc = mne.VolSourceEstimate(
        values.reshape(-1, 1), vertices=[vertices], tmin=0.0, tstep=1.0, subject=subject
    )

    img = None
    try:
        img = stc.as_volume(src, dest=dest, mri_resolution=False, format="nifti1")
    except Exception as err:  # fall back to a manual nearest-voxel scatter
        warnings.warn(f"stc.as_volume failed ({err}); falling back to manual grid export.")
        shape = tuple(int(v) for v in s["shape"])
        aff = np.array(s["src_mri_t"]["trans"], float)         # grid vox -> MRI surf RAS (m)
        if dest == "mri":
            aff = np.dot(np.array(s["mri_ras_t"]["trans"], float), aff)
        aff = aff.copy()
        aff[:3] *= 1e3                                         # -> mm
        rr_mm = np.asarray(s["rr"][vertices], float) * 1e3
        if dest == "mri":
            T = np.array(s["mri_ras_t"]["trans"], float).copy()   # surf RAS -> scanner RAS (m)
            T[:3, 3] *= 1e3                                          # translation -> mm
            rr_mm = mne.transforms.apply_trans(T, rr_mm)
        ijk = np.rint(mne.transforms.apply_trans(np.linalg.inv(aff), rr_mm)).astype(int)
        vol = np.zeros(shape, dtype=float)
        ok = np.all((ijk >= 0) & (ijk < np.array(shape)), axis=1)
        vol[ijk[ok, 0], ijk[ok, 1], ijk[ok, 2]] = values[ok]
        img = nib.Nifti1Image(vol, aff)

    data = np.asarray(img.dataobj)
    if data.ndim == 4:
        data = data[..., 0]
    img = nib.Nifti1Image(data.astype(dtype), img.affine)
    img.header.set_xyzt_units("mm")
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    nib.save(img, out_path)

    result = {
        "out_path": out_path,
        "out_path_t1": None,
        "shape": tuple(int(v) for v in img.shape),
        "affine": np.asarray(img.affine, float),
        "n_nonzero": int(np.count_nonzero(data)),
        "dest": dest,
    }

    if t1_resolution:
        t1 = _t1_path(subject, subjects_dir, t1_path)
        if t1 is None:
            warnings.warn("t1_resolution=True but no T1.mgz found; skipping T1 resampling.")
        else:
            from nibabel.processing import resample_from_to
            t1_img = nib.load(t1)
            if dest != "mri":
                warnings.warn("T1 resampling expects dest='mri' (scanner RAS); results may be misaligned.")
            order = 0 if str(interpolation).lower().startswith("near") else 1
            img_t1 = resample_from_to(img, (t1_img.shape[:3], t1_img.affine), order=order)
            if out_path_t1 is None:
                root, ext = os.path.splitext(out_path)
                if root.endswith(".nii"):
                    root, ext2 = os.path.splitext(root)
                    ext = ext2 + ext
                out_path_t1 = root + "_T1res" + ext
            img_t1 = nib.Nifti1Image(np.asarray(img_t1.dataobj).astype(dtype), img_t1.affine)
            img_t1.header.set_xyzt_units("mm")
            nib.save(img_t1, out_path_t1)
            result["out_path_t1"] = out_path_t1

    return result

# --------------------------------------------------------------------------
# Nonlinear correlation h2 with Wendling's directionality index
# --------------------------------------------------------------------------

def _h2_from_bins(bin_idx, nbins, Y):
    """h2 = 1 - var(y - E[y|x]) / var(y) for every column of Y, x already binned."""
    n = Y.shape[0]
    B = np.zeros((n, nbins)); B[np.arange(n), bin_idx] = 1.0
    counts = B.sum(axis=0)
    means = (B.T @ Y) / np.maximum(counts, 1.0)[:, None]
    resid = Y - B @ means
    vy = Y.var(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        h2 = 1.0 - resid.var(axis=0) / vy
    h2[~np.isfinite(h2)] = 0.0
    return np.clip(h2, 0.0, 1.0)


def h2_directed_graph(S, sfreq, max_lag_ms=100.0, nbins=16, win_sec=2.0, step_sec=1.0, min_samples=200):
    """Directed h2 connectivity graph between component time courses.

    Parameters
    ----------
    S : array (n_times, n_comp)
    sfreq : float
    max_lag_ms : maximum |lag| searched (both directions)
    nbins : number of equal-count bins for the conditional mean
    win_sec, step_sec : sliding windows; results are averaged over windows

    For every ordered pair (i, j) and lag tau, h2_{i->j}(tau) measures how well
    y_j(t + tau) is predicted by a nonlinear function of x_i(t).  Following
    Wendling et al. (2001), for each pair the maximum over lags is taken in
    both directions and the directionality index

        D_ij = (sign(h2_ij - h2_ji) + sign(tau_ij - tau_ji)) / 2

    combines the asymmetry of h2 with the sign of the delays; D_ij > 0 means
    i drives j.  Link strength is the mean h2 of the two directions.  The
    out-strength of a node is the sum of the strengths of its outgoing links
    (weighted by D), as used to pick "network leaders" in Medina Villalon et
    al. (2024).

    Returns dict with h2 (mean over both directions), D, tau (samples), and
    out/in/net strength per node, all averaged over windows.
    """
    S = np.asarray(S, float)
    n_t, n_c = S.shape
    # R passes every numeric as a double, and numpy needs integers here.
    nbins = int(nbins)
    min_samples = int(min_samples)
    L = int(round(float(max_lag_ms) * float(sfreq) / 1000.0))
    win = int(round(win_sec * sfreq)); step = max(1, int(round(step_sec * sfreq)))
    if win > n_t:
        win = n_t
    starts = list(range(0, max(1, n_t - win + 1), step))
    lags = np.arange(-L, L + 1)

    H = np.zeros((n_c, n_c)); Dsum = np.zeros((n_c, n_c)); TAU = np.zeros((n_c, n_c)); n_win = 0
    for st in starts:
        X = S[st:st + win]
        if X.shape[0] < min_samples:
            continue
        # h2max[i, j] and lag of the max for i -> j
        h2max = np.zeros((n_c, n_c)); lagmax = np.zeros((n_c, n_c))
        for tau in lags:
            if tau >= 0:
                xs = X[: X.shape[0] - tau] if tau > 0 else X
                ys = X[tau:]
            else:
                xs = X[-tau:]
                ys = X[: X.shape[0] + tau]
            if xs.shape[0] < min_samples:
                continue
            for i in range(n_c):
                edges = np.quantile(xs[:, i], np.linspace(0, 1, nbins + 1)[1:-1])
                bidx = np.searchsorted(edges, xs[:, i], side="right")
                h = _h2_from_bins(bidx, nbins, ys)                   # x_i(t) -> y_j(t + tau), all j
                better = h > h2max[i]
                h2max[i, better] = h[better]; lagmax[i, better] = tau
        np.fill_diagonal(h2max, 0.0)
        d_h2 = np.sign(h2max - h2max.T)
        d_tau = np.sign(lagmax - lagmax.T)
        D = 0.5 * (d_h2 + d_tau)
        np.fill_diagonal(D, 0.0)
        H += 0.5 * (h2max + h2max.T); Dsum += D; TAU += lagmax; n_win += 1
    if n_win == 0:
        raise ValueError("h2_directed_graph: no window had enough samples")
    H /= n_win; D = Dsum / n_win; TAU /= n_win
    out_strength = (H * np.clip(D, 0, None)).sum(axis=1)
    in_strength = (H * np.clip(-D, 0, None)).sum(axis=1)
    return {
        "h2": H, "D": D, "tau_samples": TAU, "n_windows": int(n_win),
        "out_strength": out_strength, "in_strength": in_strength,
        "net_strength": out_strength - in_strength,
        "mean_h2": H.sum(axis=1) / max(n_c - 1, 1),
        "lags": lags, "max_lag_samples": int(L),
    }



def ic_h2_out_strength(S, sfreq, target_hz=500.0, max_lag_ms=100.0, nbins=16,
                       win_sec=2.0, step_sec=1.0, min_samples=200):
    """Out/net strength per IC from the directed h2 graph, on a decimated copy.

    The cost of the graph grows with the square of the sampling rate, and with a
    100 ms maximum lag h2 resolves nothing above a few hundred Hz (Wendling et al.
    2001 worked at ~200 Hz), so the time courses are first decimated to target_hz.
    target_hz = None or 0 disables this.
    """
    S = np.asarray(S, float)
    fs = float(sfreq)
    nbins = int(nbins)
    min_samples = int(min_samples)
    if target_hz and float(target_hz) > 0 and fs > float(target_hz) * 1.5:
        q = int(round(fs / float(target_hz)))
        if q > 1:
            from scipy.signal import decimate
            S = decimate(S, q, axis=0, ftype="fir", zero_phase=True)
            fs = fs / q
    g = h2_directed_graph(S, fs, max_lag_ms=max_lag_ms, nbins=nbins,
                          win_sec=win_sec, step_sec=step_sec, min_samples=min_samples)
    return {
        "out_strength": np.asarray(g["out_strength"], float),
        "net_strength": np.asarray(g["net_strength"], float),
        "mean_h2": np.asarray(g["mean_h2"], float),
        "sfreq_used": float(fs),
        "n_windows": int(g["n_windows"]),
    }
