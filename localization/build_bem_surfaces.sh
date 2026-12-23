#!/usr/bin/env bash
# ==============================================================================
# build_bem_surfaces.sh
# Build FreeSurfer watershed BEM surfaces for every subject in the patient CSV.
# Run once per cohort (and again whenever patients are added: subjects that
# already have surfaces are skipped); the pipeline reuses the result for every
# seizure.
#
#   ./build_bem_surfaces.sh                        # all subjects in the CSV
#   ./build_bem_surfaces.sh PTRNS04 PTRNS16        # just these
#   OVERWRITE=1 ./build_bem_surfaces.sh PTRNS09    # rebuild even if surfaces exist
#   PREFLOOD=25 ./build_bem_surfaces.sh PTRNS09    # retry a failed subject (see below)
#
# After building, every subject is checked for NESTING (inner skull inside
# outer skull inside scalp) with the same test the pipeline uses:
#   nested      -> the pipeline uses the three watershed surfaces
#   NOT nested  -> the pipeline keeps the watershed inner skull and replaces the
#                  outer skull / scalp by shells inflated from it (6 / 12 mm).
#
# If a subject fails or the surfaces look wrong (inner_skull clipping the brain,
# or a huge inner_skull swallowing the skull), retry with a different preflood
# height: lower (~15-20) shrinks the surfaces, higher (~30-35) grows them.
# To let the script try several heights until the surfaces nest:
#   OVERWRITE=1 RETRY_PREFLOODS="20 15 30 35" ./build_bem_surfaces.sh PTRNS04
# Off by default: surfaces that nest can still clip the brain, so inspect them.
# Inspect with:
#   freeview -v <fs>/mri/T1.mgz \
#            -f <fs>/bem/inner_skull.surf:edgecolor=yellow \
#               <fs>/bem/outer_skull.surf:edgecolor=red \
#               <fs>/bem/outer_skin.surf:edgecolor=blue
#
# Settings (environment variables):
#   RAVE_ROOT        folder with raw_dir/
#   CSV_PATH         patient CSV, subject codes in the first column
#   FREESURFER_HOME  FreeSurfer folder, or its parent: the macOS installer puts
#                    each release in /Applications/freesurfer/<version>, and the
#                    newest one that has bin/mri_watershed is used
#   MNE_ENV          Python environment that has MNE (its bin/ is put on PATH)
#   CHECK_NESTING=0  skip the nesting check
# ==============================================================================
set -uo pipefail

INPUT="${RNS_INPUT_DIR:-$(cd "$(dirname "$0")/.." && pwd)/input}"
RAVE_ROOT="${RAVE_ROOT:-${RNS_RAVE_ROOT:-$INPUT/rave_data}}"
CSV_PATH="${CSV_PATH:-${RNS_PATIENT_CSV:-$INPUT/patient_runs.csv}}"
FS_HINT="${FREESURFER_HOME:-/Applications/freesurfer}"
MNE_ENV="${MNE_ENV:-$HOME/mne-env}"
OVERWRITE="${OVERWRITE:-0}"
PREFLOOD="${PREFLOOD:-}"
RETRY_PREFLOODS="${RETRY_PREFLOODS:-}"
CHECK_NESTING="${CHECK_NESTING:-1}"

RAW_DIR="$RAVE_ROOT/raw_dir"

# --- environment ---------------------------------------------------------
# First folder (or version subfolder, newest first) that has bin/mri_watershed
SORT_NEWEST="sort -r"
printf '1\n' | sort -rV >/dev/null 2>&1 && SORT_NEWEST="sort -rV"
find_fs_home() {
  local root cand
  for root in "$@"; do
    [ -n "$root" ] || continue
    root="${root%/}"
    if [ -x "$root/bin/mri_watershed" ]; then echo "$root"; return 0; fi
    while IFS= read -r cand; do
      cand="${cand%/}"
      if [ -x "$cand/bin/mri_watershed" ]; then echo "$cand"; return 0; fi
    done < <(ls -1d "$root"/*/ 2>/dev/null | $SORT_NEWEST)
  done
  return 1
}

ON_PATH=""
if command -v mri_watershed >/dev/null 2>&1; then
  ON_PATH="$(dirname "$(dirname "$(command -v mri_watershed)")")"
fi
if ! FREESURFER_HOME="$(find_fs_home "$FS_HINT" "$ON_PATH" /Applications/freesurfer /usr/local/freesurfer /opt/freesurfer)"; then
  echo "FreeSurfer not found: no bin/mri_watershed under $FS_HINT (or one level below it)," >&2
  echo "/Applications/freesurfer, /usr/local/freesurfer or /opt/freesurfer." >&2
  echo "Run as:  FREESURFER_HOME=/path/to/freesurfer ./build_bem_surfaces.sh ..." >&2
  exit 1
fi
export FREESURFER_HOME
export PATH="$FREESURFER_HOME/bin:$PATH"
echo "FreeSurfer: $FREESURFER_HOME"
if [ ! -f "${FS_LICENSE:-$FREESURFER_HOME/license.txt}" ] && [ ! -f "$FREESURFER_HOME/.license" ]; then
  echo "  note: no license.txt in $FREESURFER_HOME (and FS_LICENSE is not set); if mri_watershed stops with a license error, copy it there"
fi

[ -d "$MNE_ENV/bin" ] && export PATH="$MNE_ENV/bin:$PATH"
command -v mne >/dev/null || { echo "the 'mne' command is not on PATH: set MNE_ENV to the Python environment that has MNE (now: $MNE_ENV)" >&2; exit 1; }
PYTHON="$(dirname "$(command -v mne)")/python"
[ -x "$PYTHON" ] || PYTHON="$(command -v python3 || command -v python)"
echo "MNE:        $(command -v mne)"

# --- subject list --------------------------------------------------------
if [ "$#" -gt 0 ]; then
  SUBJECTS=("$@")
else
  [ -f "$CSV_PATH" ] || { echo "CSV not found: $CSV_PATH" >&2; exit 1; }
  # column 1 of the CSV, minus the header, unique, BOM and CR stripped
  SUBJECTS=($(tail -n +2 "$CSV_PATH" | cut -d, -f1 | tr -d '\r"' | sed $'s/^\xef\xbb\xbf//' | awk 'NF' | sort -u))
fi
echo "Subjects (${#SUBJECTS[@]}): ${SUBJECTS[*]}"
echo

have_surfaces() {   # $1 = bem dir
  [ -e "$1/inner_skull.surf" ] && [ -e "$1/outer_skull.surf" ] && [ -e "$1/outer_skin.surf" ]
}

# Run the watershed once.  $1 = subjects_dir, $2 = FreeSurfer subject, $3 = preflood ("" = default)
build_one() {
  local sd="$1" fs_subj="$2" pre="$3" log="$1/$2/watershed_bem_log.txt"
  local cmd=(mne watershed_bem -s "$fs_subj" -d "$sd" --copy --overwrite)
  [ -n "$pre" ] && cmd+=(-p "$pre")
  { echo; echo "=== $(date '+%Y-%m-%d %H:%M:%S') | ${cmd[*]}"; } >> "$log"
  "${cmd[@]}" >> "$log" 2>&1 && have_surfaces "$sd/$fs_subj/bem"
}

# Same nesting test as the pipeline (mne.make_bem_model on the three surfaces).
# Prints "nested" or the reason they do not nest.
NEST_PY='
import sys
import mne
mne.set_log_level("ERROR")
try:
    mne.make_bem_model(subject=sys.argv[2], ico=3, conductivity=(0.3, 0.006, 0.3), subjects_dir=sys.argv[1])
    print("nested")
except Exception as err:
    print((str(err).strip().splitlines() or [type(err).__name__])[0])
'
nesting() {         # $1 = subjects_dir, $2 = FreeSurfer subject
  local out
  out="$("$PYTHON" -c "$NEST_PY" "$1" "$2" 2>/dev/null)"
  echo "${out:-nesting check could not run}"
}

ok=(); skipped=(); failed=(); not_nested=()

for subj in "${SUBJECTS[@]}"; do
  # RAVE default layout first, then the older fs_subjects layout
  if   [ -f "$RAW_DIR/$subj/rave-imaging/fs/mri/T1.mgz" ]; then
    SD="$RAW_DIR/$subj/rave-imaging";              FS_SUBJ="fs"
  elif [ -f "$RAW_DIR/$subj/rave-imaging/fs_subjects/$subj/mri/T1.mgz" ]; then
    SD="$RAW_DIR/$subj/rave-imaging/fs_subjects";  FS_SUBJ="$subj"
  else
    echo "[$subj] no T1.mgz found -- skipping"; failed+=("$subj(noT1)"); continue
  fi

  BEM="$SD/$FS_SUBJ/bem"
  built_now=0
  if [ "$OVERWRITE" != "1" ] && have_surfaces "$BEM"; then
    echo "[$subj] surfaces already present -- skipping (OVERWRITE=1 to rebuild)"
    skipped+=("$subj")
  else
    echo "[$subj] building watershed BEM in $BEM${PREFLOOD:+ (preflood $PREFLOOD)}"
    start=$SECONDS
    if build_one "$SD" "$FS_SUBJ" "$PREFLOOD"; then
      echo "[$subj] done in $((SECONDS - start)) s"
      ok+=("$subj"); built_now=1
    else
      echo "[$subj] FAILED -- see $SD/$FS_SUBJ/watershed_bem_log.txt"
      tail -5 "$SD/$FS_SUBJ/watershed_bem_log.txt" | sed "s/^/    /"
      failed+=("$subj")
      echo; continue
    fi
  fi

  if [ "$CHECK_NESTING" = "1" ]; then
    status="$(nesting "$SD" "$FS_SUBJ")"
    # retries only touch surfaces built in this run, never ones that were already there
    if [ "$status" != "nested" ] && [ -n "$RETRY_PREFLOODS" ] && [ "$built_now" = "1" ]; then
      echo "[$subj] not nested ($status) -- trying preflood heights: $RETRY_PREFLOODS"
      for h in $RETRY_PREFLOODS; do
        if build_one "$SD" "$FS_SUBJ" "$h"; then
          status="$(nesting "$SD" "$FS_SUBJ")"
          echo "[$subj]   preflood $h: $status"
          [ "$status" = "nested" ] && { echo "[$subj]   keeping preflood $h -- CHECK IT IN FREEVIEW"; break; }
        else
          echo "[$subj]   preflood $h: watershed failed"
        fi
      done
      if [ "$status" != "nested" ]; then
        # nothing nested: put the original build back so the result does not depend on the retries
        build_one "$SD" "$FS_SUBJ" "$PREFLOOD" || { echo "[$subj] could not restore the original build"; failed+=("$subj"); }
        status="$(nesting "$SD" "$FS_SUBJ")"
      fi
    fi
    if [ "$status" = "nested" ]; then
      echo "[$subj] nesting: ok (3 watershed layers)"
    else
      echo "[$subj] nesting: NOT nested -- $status"
      echo "[$subj]          the pipeline will use inflated outer shells for this subject"
      not_nested+=("$subj")
    fi
  fi
  echo
done

echo "================================================"
echo "built:      ${#ok[@]}  ${ok[*]:-}"
echo "skipped:    ${#skipped[@]}  ${skipped[*]:-}"
echo "failed:     ${#failed[@]}  ${failed[*]:-}"
if [ "$CHECK_NESTING" = "1" ]; then
  echo "not nested: ${#not_nested[@]}  ${not_nested[*]:-}   (inflated outer shells; fine to run)"
fi
[ "${#failed[@]}" -eq 0 ]
