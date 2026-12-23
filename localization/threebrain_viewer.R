# ==============================================================================
# threebrain_viewer.R
# Turn the saved source-localization volumes into interactive threeBrain models.
#
# Produces a standalone HTML viewer per subject showing
#   * the subject's FreeSurfer surfaces and T1 slices,
#   * the sLORETA source map(s) as a colour overlay volume,
#   * the sEEG contacts (optionally coloured by SOZ / resection status),
#   * the implanted RNS lead contacts, drawn larger and in a contrasting colour
#     (cyan by default) so they read separately from the sEEG/ECoG contacts.
#     They come from rns_lead_coords.xlsx (RAVE electrode export, tkrRAS); pass
#     leads_path = NULL to leave them out. In the viewer, "Display Data" =
#     ContactType colours contacts by type.
#   * the cerebellum and brainstem, and a faint outline of the source volume (every
#     point of the source grid, the grey background of the 2D figures). The grid is
#     bounded by the inner skull, so maps and contacts can lie outside the pial mesh.
#     Set show_source_volume = FALSE to leave these out.
#   * the consensus viewer shows the voxel-wise minimum across seizures; maps in
#     RNS_MAPS_UPDATE_DIR replace those of the same patient in out_base
#
# Usage (after ICA_Patient_Analysis.R has run):
#
#   source("threebrain_viewer.R")
#   # one subject, consensus map across seizures:
#   viewer_from_results("PTRNS04", out_base, raw_base)
#   # one particular seizure:
#   viewer_from_results("PTRNS04", out_base, raw_base, which = "sz1")
#   # every subject in the patient CSV (consensus + one viewer per seizure):
#   viewer_from_csv(csv_path, out_base, raw_base)
#
# The HTML files are written to <out_base>/<subject>/threebrain/ and open in any
# browser. RAVE does not need to be loaded.
# ==============================================================================

suppressPackageStartupMessages({
  library(threeBrain)
  library(oro.nifti)
})

if (!exists("logp")) logp <- function(...) { cat(sprintf(...), "\n"); flush.console() }
if (!exists("sanitize_filename")) sanitize_filename <- function(x) gsub("[^A-Za-z0-9_\\-]", "", gsub("[[:space:]]+", "_", x))

# ------------------------------------------------------------------------------
# 1. Colour maps
# ------------------------------------------------------------------------------

# A continuous "heat" colour map over integer keys 0..n_keys, with key 0 fully
# transparent so that sub-threshold voxels do not hide the anatomy.
source_colormap <- function(n_keys = 255,
                            colors = c("#2b0a52", "#7d1e6a", "#c3423f", "#f08215", "#ffe14d"),
                            alpha_from = 0.15, alpha_to = 0.95, name = "SourceHeat") {
  keys <- 0:n_keys
  ramp <- grDevices::colorRampPalette(colors)(n_keys)
  rgbm <- grDevices::col2rgb(ramp) / 255
  alph <- seq(alpha_from, alpha_to, length.out = n_keys)
  cols <- c(
    grDevices::rgb(0, 0, 0, 0),                                   # key 0 -> invisible
    grDevices::rgb(rgbm[1, ], rgbm[2, ], rgbm[3, ], alph)
  )
  cmap <- threeBrain::create_colormap(
    gtype = "volume", dtype = "continuous",
    key = keys, value = keys / n_keys, color = cols, alpha = TRUE
  )
  attr(cmap, "name") <- name
  cmap
}

# Contact colours: sEEG/ECoG neutral, RNS a saturated cyan that stands apart from
# both the grey contacts and the purple-to-yellow source heat map.
CONTACT_COLORS <- c("RNS lead" = "#00E5FF", "sEEG/ECoG" = "#BDBDBD")

# ------------------------------------------------------------------------------
# 1b. RNS lead contacts
# ------------------------------------------------------------------------------

# RNS contacts for one subject, as a threeBrain-ready table in tkrRAS.
# Accepts the RAVE electrode export (Patient + Coord_x/y/z) or a resolved table
# (subject_code + x_tkr/y_tkr/z_tkr).
read_rns_leads_for_viewer <- function(leads_path, subject_code) {
  if (is.null(leads_path) || !nzchar(leads_path) || !file.exists(leads_path)) return(NULL)
  d <- if (grepl("\\.xlsx?$", leads_path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("readxl is needed to read ", leads_path)
    as.data.frame(readxl::read_excel(leads_path))
  } else {
    utils::read.csv(leads_path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  }
  names(d) <- trimws(names(d))
  id_col <- intersect(c("Patient", "subject_code", "SubjectCode", "Subject"), names(d))[1]
  if (is.na(id_col)) stop("Lead file has no Patient / subject_code column: ", leads_path)
  d <- d[trimws(as.character(d[[id_col]])) == subject_code, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  xyz <- if (all(c("x_tkr", "y_tkr", "z_tkr") %in% names(d))) c("x_tkr", "y_tkr", "z_tkr") else c("Coord_x", "Coord_y", "Coord_z")
  if (!all(xyz %in% names(d))) stop("Lead file needs Coord_x/y/z (tkrRAS) or x_tkr/y_tkr/z_tkr: ", leads_path)
  cid <- if ("Contact" %in% names(d)) d$Contact else if ("contact" %in% names(d)) d$contact else seq_len(nrow(d))
  out <- data.frame(Coord_x = as.numeric(d[[xyz[1]]]), Coord_y = as.numeric(d[[xyz[2]]]),
                    Coord_z = as.numeric(d[[xyz[3]]]),
                    Label = paste0("RNS", trimws(as.character(cid))),
                    FSLabel = if ("FSLabel" %in% names(d)) as.character(d$FSLabel) else NA_character_,
                    stringsAsFactors = FALSE)
  out[is.finite(out$Coord_x) & is.finite(out$Coord_y) & is.finite(out$Coord_z), , drop = FALSE]
}

# ------------------------------------------------------------------------------
# 2. Prepare a NIfTI for display
# ------------------------------------------------------------------------------

# The pipeline writes float maps scaled 0..1. threeBrain maps *integer* voxel
# values onto colour-map keys, so rescale to 0..n_keys and threshold. Values at
# or below `threshold` become 0 (transparent).
#
# `mode = "quantile"` : threshold is a quantile of the non-zero values
# `mode = "absolute"` : threshold is a raw value on the 0..1 scale
prepare_overlay_nifti <- function(in_path, out_path, threshold = 0.5,
                                  mode = c("quantile", "absolute"), n_keys = 255,
                                  rescale_to_max = TRUE) {
  mode <- match.arg(mode)
  if (!file.exists(in_path)) stop("Volume not found: ", in_path)
  nii <- oro.nifti::readNIfTI(in_path, reorient = FALSE)
  arr <- as.array(nii)
  arr[!is.finite(arr)] <- 0
  nz <- arr[arr > 0]
  if (length(nz) == 0) stop("Volume is empty: ", in_path)

  # Binary volumes (top-source masks, consensus masks) have a single non-zero
  # value, so any quantile of the non-zero voxels equals that value and
  # thresholding would erase the whole overlay. Show every non-zero voxel.
  is_binary <- length(unique(round(nz, 6))) <= 1
  if (is_binary && mode == "quantile") {
    mode <- "absolute"
    threshold <- 0
    logp("[3D] %s is a binary mask: showing all non-zero voxels (threshold ignored)", basename(in_path))
  }

  thr <- if (mode == "quantile") as.numeric(stats::quantile(nz, threshold, na.rm = TRUE)) else as.numeric(threshold)
  hi <- if (isTRUE(rescale_to_max)) max(nz, na.rm = TRUE) else 1
  if (!is.finite(hi) || hi <= thr) hi <- max(thr + 1e-6, max(nz, na.rm = TRUE))

  keys <- (arr - thr) / (hi - thr)
  keys[!is.finite(keys)] <- 0
  keys <- round(pmin(pmax(keys, 0), 1) * n_keys)
  keys[arr <= thr] <- 0
  keys[arr > thr & keys < 1] <- 1        # keep faint-but-suprathreshold voxels visible

  out <- nii
  out@.Data <- array(as.integer(keys), dim = dim(arr))
  out@datatype <- 8L          # INT32 (oro.nifti writes .Data as stored)
  out@bitpix <- 32L
  out@cal_min <- 0
  out@cal_max <- n_keys
  out@scl_slope <- 0          # no scaling: the stored value *is* the colour key
  out@scl_inter <- 0
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  root <- sub("\\.nii(\\.gz)?$", "", out_path)
  oro.nifti::writeNIfTI(out, root, gzipped = grepl("\\.gz$", out_path))
  final <- paste0(root, if (grepl("\\.gz$", out_path)) ".nii.gz" else ".nii")

  logp("[3D] %s -> %s | threshold=%.4f (%s) | %d/%d voxels above threshold",
       basename(in_path), basename(final), thr, mode, sum(keys > 0), length(keys))
  list(path = final, threshold = thr, max = hi, n_voxels = sum(keys > 0))
}

# ------------------------------------------------------------------------------
# 3. Build the brain
# ------------------------------------------------------------------------------

# fs_dir: the FreeSurfer subject folder (contains mri/ and surf/)
# volumes: named list of paths to the pipeline's 0..1 NIfTI maps
build_source_brain <- function(
    subject_code,
    fs_dir,
    volumes,
    electrode_table = NULL,
    electrode_values = NULL,
    rns_table = NULL,               # from read_rns_leads_for_viewer(): Coord_x/y/z (tkrRAS), Label
    seeg_radius = 1,
    rns_radius = 2,
    threshold = 0.5,
    threshold_mode = "quantile",
    surface_types = c("pial"),
    work_dir = tempfile("threebrain_overlay_"),
    n_keys = 255
) {
  # threshold / threshold_mode may be a single value or one per volume (named)
  pick <- function(x, nm, default) {
    if (is.null(x)) return(default)
    if (!is.null(names(x)) && nm %in% names(x)) return(unname(x[[nm]]))
    if (length(x) == 1) return(if (is.list(x)) x[[1]] else x)
    default
  }
  if (!dir.exists(fs_dir)) stop("FreeSurfer folder not found: ", fs_dir)
  if (!length(volumes)) stop("No volumes given")
  if (is.null(names(volumes))) names(volumes) <- paste0("Source", seq_along(volumes))
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

  brain <- threeBrain::threeBrain(path = fs_dir, subject_code = subject_code,
                                  surface_types = surface_types)

  # scanner RAS (the frame of our NIfTI files) -> tkrRAS (threeBrain world)
  trans_mat <- brain$Torig %*% solve(brain$Norig)

  prepared <- list()
  for (nm in names(volumes)) {
    ov <- prepare_overlay_nifti(
      volumes[[nm]], file.path(work_dir, paste0(sanitize_filename(nm), "_keys.nii.gz")),
      threshold = pick(threshold, nm, 0.5), mode = pick(threshold_mode, nm, "quantile"),
      n_keys = n_keys
    )
    threeBrain::add_nifti(
      brain, name = nm, path = ov$path,
      trans_mat = trans_mat, trans_space_from = "scannerRAS",
      color_format = "RGBAFormat"
    )
    prepared[[nm]] <- ov
  }

  # sEEG/ECoG contacts and RNS lead contacts go into ONE electrode table (threeBrain
  # keeps a single table per subject); RNS contacts are numbered after the sEEG
  # ones and tagged by the ContactType value so they can be coloured separately.
  tbl <- NULL
  if (!is.null(electrode_table) && nrow(electrode_table) > 0) {
    et <- electrode_table
    keep <- is.finite(et$Coord_x) & !(et$Coord_x == 0 & et$Coord_y == 0 & et$Coord_z == 0)
    et <- et[keep, , drop = FALSE]
    if (nrow(et) > 0) {
      tbl <- data.frame(
        Electrode = as.integer(et$Electrode),
        Coord_x = as.numeric(et$Coord_x), Coord_y = as.numeric(et$Coord_y), Coord_z = as.numeric(et$Coord_z),
        Label = if (!is.null(et$Label)) as.character(et$Label) else paste0("E", et$Electrode),
        Radius = seeg_radius, ContactType = "sEEG/ECoG",
        stringsAsFactors = FALSE
      )
    }
  }
  n_rns <- 0L
  if (!is.null(rns_table) && nrow(rns_table) > 0) {
    start <- if (is.null(tbl)) 0L else max(tbl$Electrode)
    rt <- data.frame(
      Electrode = start + seq_len(nrow(rns_table)),
      Coord_x = rns_table$Coord_x, Coord_y = rns_table$Coord_y, Coord_z = rns_table$Coord_z,
      Label = rns_table$Label, Radius = rns_radius, ContactType = "RNS lead",
      stringsAsFactors = FALSE
    )
    tbl <- rbind(tbl, rt)
    n_rns <- nrow(rt)
  }
  if (!is.null(tbl) && nrow(tbl) > 0) {
    # RAVE's Coord_x/y/z are FreeSurfer surface RAS (tkrRAS)
    etab <- tbl[, c("Electrode", "Coord_x", "Coord_y", "Coord_z", "Label", "Radius")]
    if ("coord_sys" %in% names(formals(brain$set_electrodes))) {
      brain$set_electrodes(etab, coord_sys = "tkrRAS")
    } else {
      brain$set_electrodes(etab)          # older threeBrain: tkrRAS is the only/implicit space
    }
    vals <- data.frame(Electrode = tbl$Electrode,
                       ContactType = factor(tbl$ContactType, levels = names(CONTACT_COLORS)),
                       stringsAsFactors = FALSE)
    if (!is.null(electrode_values) && nrow(electrode_values) > 0) {
      vals <- merge(vals, electrode_values, by = "Electrode", all.x = TRUE)
    }
    brain$set_electrode_values(vals)
    logp("[3D] %s | %d sEEG/ECoG contacts + %d RNS contacts added", subject_code, nrow(tbl) - n_rns, n_rns)
  }
  attr(brain, "has_contact_type") <- !is.null(tbl) && nrow(tbl) > 0

  attr(brain, "prepared_volumes") <- prepared
  attr(brain, "work_dir") <- work_dir
  brain
}

# ------------------------------------------------------------------------------
# 3b. Cerebellum, brainstem and source volume (what the maps can lie in)
# ------------------------------------------------------------------------------

# Closed surface around the TRUE voxels of a 3-D array; ijk2xyz maps 0-based voxel
# indices to mm. Smoothed; `level` below 0.5 puts the surface just outside the voxels.
.mask_surface <- function(mask, ijk2xyz, sigma = 1, level = 0.5) {
  pad <- 4L; a <- array(0, dim(mask) + 2L * pad)
  a[pad + seq_len(dim(mask)[1]), pad + seq_len(dim(mask)[2]), pad + seq_len(dim(mask)[3])] <- mask
  k <- stats::dnorm(-3:3, sd = sigma); k <- k / sum(k)
  for (ax in 1:3) {                                   # Gaussian smoothing along each axis
    p <- c(ax, setdiff(1:3, ax)); b <- aperm(a, p); d <- dim(b); m <- matrix(b, d[1]); s <- m * 0
    for (h in -3:3) { i <- seq_len(d[1]) + h; ok <- i >= 1 & i <= d[1]; s[ok, ] <- s[ok, ] + k[h + 4] * m[i[ok], ] }
    a <- aperm(array(s, d), order(p))
  }
  # vcgIsosurface truncates the array to whole numbers, hence the factor 1000
  g <- Rvcg::vcgIsosurface(a * 1000, threshold = level * 1000, spacing = c(1, 1, 1), origin = c(0, 0, 0), IJK2RAS = diag(4))
  g <- Rvcg::vcgSmooth(g, "HC", iteration = 3)
  v <- t(g$vb[1:3, ]) - pad
  list(v = (cbind(v, 1) %*% t(ijk2xyz))[, 1:3], f = t(g$it) - 1L)
}

# rr_mm: source grid points in tkrRAS (as saved by the pipeline); fs_dir: FreeSurfer subject folder
source_volume_surfaces <- function(rr_mm, fs_dir, Torig) {
  out <- list()
  seg <- file.path(fs_dir, "mri", c("wmparc.mgz", "aparc+aseg.mgz", "aseg.mgz")); seg <- seg[file.exists(seg)]
  if (length(seg)) {
    s <- freesurferformats::read.fs.mgh(seg[[1]], drop_empty_dims = TRUE)
    m <- array(s %in% c(7, 8, 46, 47, 15, 16), dim(s))   # cerebellum, 4th ventricle, brainstem
    if (any(m)) {
      w <- which(m, arr.ind = TRUE); lo <- apply(w, 2, min); hi <- apply(w, 2, max)
      shift <- diag(4); shift[1:3, 4] <- lo - 1
      out$hindbrain <- c(.mask_surface(m[lo[1]:hi[1], lo[2]:hi[2], lo[3]:hi[3], drop = FALSE], Torig %*% shift),
                         list(color = "#8c8c8c", edge = 0.26, face = 0.05, power = 1.5))
    }
  }
  if (!is.null(rr_mm) && nrow(rr_mm)) {
    lo <- apply(rr_mm, 2, min); step <- min(diff(sort(unique(round(rr_mm[, 1], 2)))))
    ijk <- round(sweep(rr_mm, 2, lo) / step); m <- array(FALSE, apply(ijk, 2, max) + 1); m[ijk + 1] <- TRUE
    aff <- diag(c(rep(step, 3), 1)); aff[1:3, 4] <- lo
    out$source_volume <- c(.mask_surface(m, aff, level = 0.3), list(color = "#6f93b8", edge = 0.42, face = 0.012, power = 3.5))
  }
  out
}

# JavaScript run by the viewer once it is ready: adds the surfaces to the 3-D scene.
.surfaces_js <- function(surfaces) {
  b64 <- function(x, size) base64enc::base64encode(writeBin(as.vector(t(x)), raw(), size = size, endian = "little"))
  one <- function(n) { s <- surfaces[[n]]; storage.mode(s$v) <- "double"; storage.mode(s$f) <- "integer"
    sprintf("['%s','%s','%s','%s',%.3f,%.3f,%.1f]", n, b64(s$v, 4L), b64(s$f, 4L), s$color, s$edge, s$face, s$power) }
  paste0("(()=>{const dec=(s,T)=>{const b=atob(s),u=new Uint8Array(b.length);for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return new T(u.buffer)};",
    "let pial=null;canvas.scene.traverse(x=>{if(/^mesh_free_FreeSurfer/.test(x.name))pial=x});",
    "for(const [n,p,f,col,edge,face,pw] of [", paste(vapply(names(surfaces), one, ""), collapse = ","), "]){",
    "const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(dec(p,Float32Array),3));",
    "g.setIndex(new THREE.BufferAttribute(dec(f,Uint32Array),1));g.computeVertexNormals();",
    "const m=new THREE.ShaderMaterial({transparent:true,depthWrite:false,side:THREE.DoubleSide,uniforms:{c:{value:new THREE.Color(col)}},",
    "vertexShader:'varying vec3 n;void main(){n=normalize(normalMatrix*normal);gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}',",
    "fragmentShader:'varying vec3 n;uniform vec3 c;void main(){float e=pow(1.-abs(normalize(n).z),'+pw.toFixed(1)+');gl_FragColor=vec4(c,'+face.toFixed(3)+'+'+edge.toFixed(3)+'*e);}'});",
    "const o=new THREE.Mesh(g,m);o.name='context_'+n;o.renderOrder=-10;if(pial)o.layers.mask=pial.layers.mask;canvas.scene.add(o)}",
    "canvas.needsUpdate=true})()")
}

# ------------------------------------------------------------------------------
# 4. Render / save
# ------------------------------------------------------------------------------

save_source_brain_html <- function(brain, out_html, title = NULL,
                                   cmap = source_colormap(),
                                   default_volume = NULL,
                                   controllers = list(),
                                   background = "#000000",
                                   side_canvas = TRUE, control_panel = TRUE) {
  vols <- names(attr(brain, "prepared_volumes"))
  if (is.null(default_volume) && length(vols)) default_volume <- vols[[1]]

  ctrl <- list(
    "Voxel Type" = default_volume,
    "Voxel Opacity" = 0.85,
    "Left Opacity" = 0.25,
    "Right Opacity" = 0.25,
    "Background Color" = background,
    "Overlay Coronal" = TRUE,
    "Overlay Axial" = TRUE,
    "Overlay Sagittal" = TRUE
  )
  has_ct <- isTRUE(attr(brain, "has_contact_type"))
  if (has_ct) ctrl[["Display Data"]] <- "ContactType"
  ctrl[names(controllers)] <- controllers
  ctrl <- ctrl[!vapply(ctrl, is.null, logical(1))]

  widget <- brain$plot(
    voxel_colormap = cmap,
    palettes = if (has_ct) list(ContactType = unname(CONTACT_COLORS)) else NULL,
    controllers = ctrl,
    side_canvas = side_canvas,
    control_panel = control_panel,
    background = background,
    title = if (is.null(title)) "" else title,
    custom_javascript = attr(brain, "surfaces_js")
  )
  dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)
  threeBrain::save_brain(widget, path = out_html,
                         title = if (is.null(title)) "sEEG source localization" else title)
  logp("[3D] wrote %s", out_html)
  invisible(out_html)
}

# ------------------------------------------------------------------------------
# 5. Convenience: build a viewer straight from the pipeline's output folders
# ------------------------------------------------------------------------------

# Locate the FreeSurfer folder the same way the pipeline does
.viewer_fs_dir <- function(raw_base, subject_code) {
  if (exists("get_fs_subject_info")) {
    info <- get_fs_subject_info(raw_base, subject_code)
    if (!is.null(info)) return(list(fs_dir = info$fs_dir, fs_subject = info$fs_subject))
  }
  img <- file.path(raw_base, subject_code, "rave-imaging")
  cands <- c(file.path(img, "fs"), file.path(img, "fs_subjects", subject_code))
  for (p in cands) if (file.exists(file.path(p, "mri", "T1.mgz"))) {
    return(list(fs_dir = p, fs_subject = basename(p)))
  }
  NULL
}

# which = "consensus" (default, the across-seizure map) or a condition name ("sz1")
viewer_from_results <- function(
    subject_code, out_base, raw_base,
    which = "consensus", run_type = "FULL",
    threshold = 0.5, threshold_mode = "quantile",
    include_top_mask = FALSE, open = FALSE, out_html = NULL,
    surface_types = c("pial"), extra_volumes = NULL,
    leads_path = NULL, rns_radius = 2, show_source_volume = TRUE,
    # maps found here replace those in out_base for the same patient
    update_base = Sys.getenv("RNS_MAPS_UPDATE_DIR", file.path(dirname(out_base), "source_maps_update"))
) {
  html_base <- out_base; rr <- NULL
  if (!is.null(update_base) && dir.exists(file.path(update_base, subject_code))) {
    out_base <- update_base
    logp("[3D] %s | replacement maps read from %s", subject_code, update_base)
  }
  fs <- .viewer_fs_dir(raw_base, subject_code)
  if (is.null(fs)) stop("No FreeSurfer subject found for ", subject_code, " under ", raw_base)

  vols <- list()
  et <- NULL
  agg_dir <- file.path(out_base, subject_code, "ALL_SEIZURES_VOLUME")

  if (identical(which, "consensus")) {
    # voxel-wise minimum: the consensus used in the analysis
    hits <- list.files(agg_dir, pattern = "_consensus_magnitude_min\\.nii\\.gz$", full.names = TRUE)
    if (length(hits) != 1) stop("Need exactly one voxel-wise minimum consensus volume in ", agg_dir,
                            " -- run the batch (and its aggregation step) first, or pass which = <condition>.")
    vols[["Consensus"]] <- hits[[1]]
    mean_map <- list.files(agg_dir, pattern = "_mean_source_map\\.nii\\.gz$", full.names = TRUE)
    mean_map <- mean_map[!grepl("_T1res", mean_map)]
    if (length(mean_map)) vols[["Mean"]] <- mean_map[[1]]
    cons <- list.files(agg_dir, pattern = "_top_consistency\\.nii\\.gz$", full.names = TRUE)
    cons <- cons[!grepl("_T1res", cons)]
    if (length(cons)) vols[["Consistency"]] <- cons[[1]]
    rds <- list.files(agg_dir, pattern = "_source_localization\\.rds$", full.names = TRUE)
    if (length(rds)) {
      rr <- tryCatch(readRDS(rds[[1]])$rr_mm, error = function(e) NULL)
      one <- list.files(file.path(out_base, subject_code), pattern = "_source_localization\\.rds$",
                        full.names = TRUE, recursive = TRUE)
      one <- one[!grepl("ALL_SEIZURES_VOLUME", one)]
      if (length(one)) et <- tryCatch(readRDS(one[[1]])$electrode_table, error = function(e) NULL)
    }
    label <- sprintf("%s | consensus across seizures", subject_code)
  } else {
    run_dir <- file.path(out_base, subject_code, which, paste0(run_type, "_VOLUME"))
    if (!dir.exists(run_dir)) stop("No results folder: ", run_dir)
    sm <- list.files(run_dir, pattern = "_source_map\\.nii\\.gz$", full.names = TRUE)
    sm <- sm[!grepl("_T1res|IC[0-9]+_source_map", sm)]
    if (!length(sm)) stop("No source_map.nii.gz in ", run_dir)
    vols[[which]] <- sm[[1]]
    if (isTRUE(include_top_mask)) {
      tm <- list.files(run_dir, pattern = "_top_sources_mask\\.nii\\.gz$", full.names = TRUE)
      tm <- tm[!grepl("_T1res", tm)]
      if (length(tm)) vols[["TopMask"]] <- tm[[1]]
    }
    rds <- list.files(run_dir, pattern = "_source_localization\\.rds$", full.names = TRUE)
    if (length(rds)) {
      res <- tryCatch(readRDS(rds[[1]]), error = function(e) NULL)
      et <- res$electrode_table; rr <- res$source$rr_mm
    }
    label <- sprintf("%s | %s (%s)", subject_code, which, run_type)
  }
  if (!is.null(extra_volumes)) vols <- c(vols, extra_volumes)

  # binary masks / consistency maps want an absolute threshold, not a quantile
  thr <- setNames(rep(list(threshold), length(vols)), names(vols))
  mds <- setNames(rep(list(threshold_mode), length(vols)), names(vols))
  for (nm in intersect(names(vols), c("TopMask", "Consistency"))) {
    thr[[nm]] <- 0; mds[[nm]] <- "absolute"
  }

  rns <- tryCatch(read_rns_leads_for_viewer(leads_path, subject_code),
                  error = function(e) { logp("[3D] %s | RNS leads not read: %s", subject_code, conditionMessage(e)); NULL })
  if (!is.null(leads_path) && is.null(rns)) logp("[3D] %s | no RNS contacts for this subject in %s", subject_code, basename(leads_path))

  brain <- build_source_brain(
    subject_code = subject_code, fs_dir = fs$fs_dir, volumes = vols,
    electrode_table = et, rns_table = rns, rns_radius = rns_radius,
    threshold = thr, threshold_mode = mds,
    surface_types = surface_types
  )

  if (isTRUE(show_source_volume)) {
    ctx <- source_volume_surfaces(rr, fs$fs_dir, brain$Torig)
    if (is.null(ctx$source_volume)) logp("[3D] %s | no source grid in the saved results: outline left out", subject_code)
    if (is.null(ctx$hindbrain)) logp("[3D] %s | no FreeSurfer segmentation: cerebellum and brainstem left out", subject_code)
    if (length(ctx)) attr(brain, "surfaces_js") <- .surfaces_js(ctx)
  }

  if (is.null(out_html)) {
    tag <- if (identical(which, "consensus")) "consensus" else paste(which, run_type, sep = "_")
    out_html <- file.path(html_base, subject_code, "threebrain",
                          sprintf("%s_%s_viewer.html", subject_code, sanitize_filename(tag)))
  }
  save_source_brain_html(brain, out_html, title = label)
  if (isTRUE(open) && interactive()) utils::browseURL(out_html)
  invisible(list(brain = brain, html = out_html, volumes = vols))
}

# Build the viewers listed in the patient CSV: a consensus viewer for every
# subject and (by default) one viewer per seizure.
#
#   viewer_from_csv(csv_path, out_base, raw_base)                     # consensus + every seizure
#   viewer_from_csv(csv_path, out_base, raw_base, seizures = FALSE)   # consensus only
#   viewer_from_csv(csv_path, out_base, raw_base, run_types = c("FULL", "NO_RESECT"))
#
# Returns a data.frame logging what was built or why it was skipped; nothing
# throws, so one missing subject does not stop the rest.
viewer_from_csv <- function(
    csv_path, out_base, raw_base,
    consensus = TRUE, seizures = TRUE, run_types = "FULL",
    threshold = 0.9, threshold_mode = "quantile",
    include_top_mask = FALSE, skip_existing = FALSE, surface_types = c("pial"),
    leads_path = file.path(dirname(csv_path), "rns_lead_coords.xlsx"), ...
) {
  if (!is.null(leads_path) && !file.exists(leads_path)) {
    logp("[3D] lead file not found (%s): viewers will show sEEG contacts only", leads_path)
    leads_path <- NULL
  }
  df <- utils::read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE,
                        fileEncoding = "UTF-8-BOM")
  names(df) <- trimws(gsub("^\ufeff", "", names(df)))
  if (!all(c("subject_code", "condition") %in% names(df))) {
    stop("CSV needs subject_code and condition columns: ", csv_path)
  }
  df$subject_code <- trimws(as.character(df$subject_code))
  df$condition <- trimws(as.character(df$condition))
  df <- df[nzchar(df$subject_code) & nzchar(df$condition), , drop = FALSE]

  jobs <- list()
  for (subj in unique(df$subject_code)) {
    if (isTRUE(consensus)) jobs[[length(jobs) + 1]] <- list(subject = subj, which = "consensus", run_type = NA)
    if (isTRUE(seizures)) {
      for (cond in unique(df$condition[df$subject_code == subj])) {
        for (rt in run_types) jobs[[length(jobs) + 1]] <- list(subject = subj, which = cond, run_type = rt)
      }
    }
  }
  logp("[3D] %d viewer(s) to build for %d subject(s) from %s",
       length(jobs), length(unique(df$subject_code)), basename(csv_path))

  rows <- vector("list", length(jobs))
  for (i in seq_along(jobs)) {
    j <- jobs[[i]]
    tag <- if (identical(j$which, "consensus")) "consensus" else paste(j$which, j$run_type, sep = "_")
    html <- file.path(out_base, j$subject, "threebrain",
                      sprintf("%s_%s_viewer.html", j$subject, sanitize_filename(tag)))
    if (isTRUE(skip_existing) && file.exists(html)) {
      rows[[i]] <- data.frame(subject_code = j$subject, which = j$which,
                              run_type = ifelse(is.na(j$run_type), "", j$run_type),
                              html = html, status = "exists", message = "", stringsAsFactors = FALSE)
      next
    }
    res <- tryCatch({
      viewer_from_results(
        subject_code = j$subject, out_base = out_base, raw_base = raw_base,
        which = j$which, run_type = if (is.na(j$run_type)) "FULL" else j$run_type,
        threshold = threshold, threshold_mode = threshold_mode,
        include_top_mask = include_top_mask, surface_types = surface_types,
        out_html = html, leads_path = leads_path, ...
      )
    }, error = function(e) e)
    ok <- !inherits(res, "error")
    if (!ok) logp("[3D] %s | %s | skipped: %s", j$subject, tag, conditionMessage(res))
    rows[[i]] <- data.frame(subject_code = j$subject, which = j$which,
                            run_type = ifelse(is.na(j$run_type), "", j$run_type),
                            html = if (ok) res$html else NA_character_,
                            status = if (ok) "OK" else "SKIP",
                            message = if (ok) "" else conditionMessage(res), stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  logp("[3D] done: %d built, %d existing, %d skipped",
       sum(out$status == "OK"), sum(out$status == "exists"), sum(out$status == "SKIP"))
  index <- file.path(out_base, "threebrain_viewers.csv")
  utils::write.csv(out, index, row.names = FALSE)
  logp("[3D] index written: %s", index)
  invisible(out)
}

viewer_all_subjects <- function(out_base, raw_base, which = "consensus", ...) {
  subs <- list.dirs(out_base, full.names = FALSE, recursive = FALSE)
  subs <- subs[nzchar(subs) & !grepl("^cache", subs)]
  # keep only folders that actually contain pipeline results
  subs <- subs[vapply(subs, function(s) {
    length(list.files(file.path(out_base, s), pattern = "_VOLUME$", include.dirs = TRUE,
                      recursive = TRUE)) > 0
  }, logical(1))]
  out <- list()
  for (s in subs) {
    r <- tryCatch(viewer_from_results(s, out_base, raw_base, which = which, ...),
                  error = function(e) { logp("[3D] %s | skipped: %s", s, conditionMessage(e)); NULL })
    if (!is.null(r)) out[[s]] <- r$html
  }
  if (length(out)) logp("[3D] %d viewer(s) written", length(out))
  invisible(out)
}
