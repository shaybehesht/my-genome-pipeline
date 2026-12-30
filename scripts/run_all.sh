#!/usr/bin/env bash
#
# Run the whole pipeline on one genome and write one HTML report.
#
#   bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name"
#
# That is the whole thing. It picks up where it left off, so you can stop it
# and run it again. A step is skipped only when its results are proven to come
# from this very file (by SHA-256), this sample, this profile and the reference
# panel in use now. See scripts/lib/provenance.py.
#
# Pick a profile with -p:
#
#   global   (default) works for anyone, anywhere. Global ancestry, local
#            ancestry, country fits, Neanderthal. No regional zoom and no
#            qpAdm, because both need a region chosen in advance.
#   iran     the above plus a fine-scale West Asian panel and West Asian
#            ancient models.
#   europe   the above plus a fine-scale European panel and the European
#            ancient models.
#
# Everyone gets global, local and ancient ancestry. The profile only changes
# which regional panel is zoomed into and which ancient sources qpAdm is given,
# because those are the two places where a wrong region is worse than none.
# See resources/profiles/ for what each one sets, and docs/DATASETS.md for the
# databases behind every step.
#
# Your genome file is read by the steps that need it, and never changed, moved
# or uploaded. If it is plain gzip rather than bgzip, step 1 writes a bgzipped
# copy into results/, on this computer, because it cannot be indexed otherwise.
# Nothing here contacts a network except the reference downloads,
# which fetch public data only and send nothing about you.

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
cd "$REPO_DIR"

INPUT=""
OWNER=""
NAME=""
SAMPLE=""
PROFILE="global"
THREADS=4
FORCE=0
FORCE_REFS=0
LEAVE_OUT=""
DRYRUN=0
STOP_ON_ERROR=0

usage() {
  cat <<EOF
Usage: bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" [options]

  -i FILE   Your whole-genome VCF on GRCh38 (required). Quote paths with spaces.
  -o NAME   Your name, shown on the report, e.g. "Ada Lovelace" (required)
  -p PROF   Profile: global (default), iran, europe. See resources/profiles/
  -n NAME   Folder name under results/ (default: the VCF's file name)
  -s ID     Sample to analyse if the VCF holds several (default: the first)
  -t N      Threads (default: 4)
  -F        Start again: delete everything in results/NAME, intermediate files
            included, and redo every step. Shared reference panels are kept
  -R        Rebuild the shared reference panels too (slow: ~10 hours)
  -x STEPS  Leave steps out, e.g. -x "10 11" to go without local ancestry
  -d        Show the plan and exit without running anything
  -e        Stop at the first failure instead of carrying on
  -h        This message

Fetch the prebuilt panels first and this takes about two hours, not thirteen:

  bash scripts/fetch_prebuilt.sh -u URL    # 1.2 GB, see README

What it costs on a laptop:

  with prebuilt panels         ~2 hours total (~3 with -p iran or -p europe)
  building them yourself       add ~29 GB and ~10 hours of phasing, once
  a second person, same box    ~1 hour, every panel is reused

Building them yourself is worth running overnight, plugged in and awake:

  caffeinate -s nohup bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" &
EOF
}

while getopts ":i:o:p:n:s:t:x:FRdeh" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    o) OWNER=$OPTARG ;;
    p) PROFILE=$OPTARG ;;
    n) NAME=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    F) FORCE=1 ;;
    R) FORCE_REFS=1 ;;
    x) LEAVE_OUT=$OPTARG ;;
    d) DRYRUN=1 ;;
    e) STOP_ON_ERROR=1 ;;
    h) usage; exit 0 ;;
    \?) echo "unknown option: -$OPTARG" >&2; usage >&2; exit 2 ;;
    :) echo "option -$OPTARG needs a value" >&2; exit 2 ;;
  esac
done

die() { echo "ERROR: $*" >&2; exit 1; }
log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
rule() { printf '%s\n' "------------------------------------------------------------" >&2; }

[[ -n $INPUT ]] || { usage >&2; exit 1; }
[[ -n $OWNER ]] || die "-o is required: the name to show on the report"
[[ -f $INPUT ]] || die "no such file: $INPUT"

CONF="resources/profiles/${PROFILE}.conf"
[[ -f $CONF ]] || die "no profile '$PROFILE'. Available: $(ls resources/profiles/ | sed 's/\.conf//' | tr '\n' ' ')"
SOURCES="west_eurasia_full"
# shellcheck disable=SC1090
source "$CONF"

if [[ -z $NAME ]]; then
  NAME=$(basename "$INPUT"); NAME=${NAME%%.*}
fi
[[ $NAME != */* && $NAME != .* ]] || die "-n is a folder name, not a path: $NAME"
RESULTS="results/$NAME"
command -v python3 >/dev/null 2>&1 || die "python3 not found. Run: conda activate genome-pipeline"
prov() { python3 -I scripts/lib/provenance.py "$@"; }

KEPT=""
for s in $STEPS; do [[ " $LEAVE_OUT " == *" $s "* ]] || KEPT="$KEPT $s"; done
STEPS=${KEPT# }

# ------------------------------------------------------------- whose genome?
# The whole file is hashed, every time: a name, a path or a date can belong to
# two different people. The answer is handed to each step so it is done once.
log "identifying your genome (reads the whole file, a few seconds per GB)"
KEY=$(prov genome "$INPUT" ${SAMPLE:+"$SAMPLE"}) || exit 1
GENOME=${KEY%%$'\t'*}
SAMPLE=${KEY#*$'\t'}          # from here on every step is told the sample
PIPELINE_GENOME_ID=$(python3 -I -c 'import os, sys
p = os.path.abspath(sys.argv[1]); s = os.stat(p)
print(p, s.st_size, s.st_mtime_ns, sys.argv[2], sep="\t")' "$INPUT" "$GENOME")
export PIPELINE_GENOME_ID

step_label() {
  case $1 in
    1)  echo "look at your VCF" ;;
    2)  echo "build the global reference panel (slow, downloads)" ;;
    3)  echo "global ancestry and PCA" ;;
    4)  echo "build the regional panel (slow, downloads)" ;;
    4b) echo "regional ancestry: you against that panel" ;;
    5)  echo "deep (ancient) ancestry" ;;
    7)  echo "country-level fits" ;;
    7b) echo "country-level fits, regional panel" ;;
    8)  echo "qpAdm ancient ancestry" ;;
    9)  echo "Neanderthal ancestry" ;;
    10) echo "phase the local-ancestry reference (SLOWEST, ~10 h)" ;;
    11) echo "local ancestry along your chromosomes" ;;
    12) echo "ancestry maps" ;;
  esac
}

REGION_NAME=""
[[ -n ${REGION_FILE:-} ]] && { REGION_NAME=$(basename "$REGION_FILE"); REGION_NAME=${REGION_NAME%.tsv}; }

# %q keeps spaces, quotes and apostrophes in a path from being read as code.
q() { printf '%q' "$1"; }
YOU="-i $(q "$INPUT") -n $(q "$NAME") -s $(q "$SAMPLE")"
REGIONAL_REF="reference/aadr_${PROFILE}/prepared"
REBUILD=""; [[ $FORCE_REFS -eq 1 ]] && REBUILD=" -F"

step_command() {
  case $1 in
    1)  echo "bash scripts/01_explore_vcf.sh $YOU -t $THREADS" ;;
    2)  echo "bash scripts/02_prepare_reference.sh" ;;
    3)  echo "bash scripts/03_ancestry.sh $YOU" ;;
    4)  echo "bash scripts/04_prepare_regional.sh -r $(q "$REGION_FILE") -d reference/aadr_${PROFILE} -t $THREADS$REBUILD$REGION_CHANGED" ;;
    4b) echo "bash scripts/03_ancestry.sh $YOU -r $REGIONAL_REF -o $(q "$RESULTS/04_regional")" ;;
    5)  echo "bash scripts/05_deep_ancestry.sh $YOU -r $REGIONAL_REF -S $(q "$SOURCES")" ;;
    7)  echo "bash scripts/07_countries.sh $YOU" ;;
    7b) echo "bash scripts/07_countries.sh $YOU -r $REGIONAL_REF -o $(q "$RESULTS/07_countries_regional")" ;;
    8)  echo "bash scripts/08_qpadm.sh $YOU -m $(q "$QPADM_FILE")" ;;
    9)  echo "bash scripts/09_archaic.sh $YOU" ;;
    10) echo "bash scripts/10_prepare_local_ref.sh -g $(q "$RFMIX_GROUPS") -t $THREADS$REBUILD" ;;
    11) echo "bash scripts/11_local_ancestry.sh $YOU -t $THREADS" ;;
    12) echo "bash scripts/12_maps.sh -n $(q "$NAME") -s $(q "$NAME") -x $(q "${NOT_OURS:-}")" ;;
  esac
}

rule
echo "  genome   $INPUT" >&2
echo "  name     $NAME" >&2
echo "  report   $OWNER" >&2
echo "  sample   $SAMPLE" >&2
echo "  profile  $PROFILE -- ${DESCRIPTION:-}" >&2
[[ -z $LEAVE_OUT ]] || echo "  without  step(s) $LEAVE_OUT" >&2
rule
ABOUT=(--results "$RESULTS" --input "$INPUT" --sample "$SAMPLE" --profile "$PROFILE" --exclude "$LEAVE_OUT")
PLAN=$(prov plan "${ABOUT[@]}" --steps "$STEPS" \
  $([[ $FORCE -eq 1 ]] && echo --force) $([[ $FORCE_REFS -eq 1 ]] && echo --force-references)) || exit 1
PLANNED=(); REGION_CHANGED=""
while IFS=$'\t' read -r s what why; do
  [[ -n $s ]] || continue
  if [[ $what == skip ]]; then
    printf '  [skip] step %-3s %-45s %s\n' "$s" "$(step_label "$s")" "$why" >&2
  else
    PLANNED+=("$s")
    printf '  [run ] step %-3s %-45s %s\n' "$s" "$(step_label "$s")" "$why" >&2
    [[ $s == 4 && $why == *"region file changed"* ]] && REGION_CHANGED=" -F"
  fi
done <<< "$PLAN"
printf '  [run ] report  build the single HTML page\n' >&2
rule

# The two expensive steps are identical for everybody, so say so before the
# user spends a night on them.
SLOW=""
for s in "${PLANNED[@]:-}"; do
  case "$s" in 2) SLOW="$SLOW 2" ;; 10) SLOW="$SLOW 10" ;; esac
done
if [[ -n ${SLOW// /} && $DRYRUN -eq 0 ]]; then
  echo >&2
  echo "  Steps$SLOW build reference panels. They are the same for everyone and" >&2
  echo "  cost a 29 GB download and about ten hours of phasing. If someone has" >&2
  echo "  published prebuilt ones, roughly 1.2 GB gets you the same thing:" >&2
  echo >&2
  echo "    bash scripts/fetch_prebuilt.sh -u <URL>" >&2
  echo >&2
  echo "  See docs/HOSTING.md. Carrying on with the build in 10 seconds;" >&2
  echo "  press Ctrl-C to stop." >&2
  sleep 10
fi

# ------------------------------------------------- does the machine have it?
# Checked here, before anything runs, because the alternative is finding out
# ten hours in that the one tool step 11 needs was never installed. Each step
# re-checks its own tools; this only moves the bad news to the front.
step_tools() {
  case $1 in
    1)  echo "bcftools" ;;
    2)  echo "plink2 bcftools" ;;
    3)  echo "plink2 bcftools" ;;
    4)  echo "plink2" ;;
    4b) echo "bcftools" ;;
    5)  echo "plink2 bcftools" ;;
    7|7b) echo "bcftools" ;;
    8)  echo "plink2 bcftools Rscript" ;;
    9)  echo "plink2 bcftools Rscript" ;;
    10) echo "plink2 bcftools SHAPEIT5_phase_common" ;;
    11) echo "plink2 bcftools rfmix SHAPEIT5_phase_common" ;;
    12) echo "" ;;
  esac
}

MISSING=""
for s in "${PLANNED[@]:-}"; do
  [[ -n $s ]] || continue
  for t in $(step_tools "$s"); do
    command -v "$t" >/dev/null 2>&1 || case " $MISSING " in
      *" $t "*) ;;
      *) MISSING="$MISSING $t" ;;
    esac
  done
done
# The R package is not a command, so ask R for it. Steps 8 and 9 need it.
case " ${PLANNED[*]:-} " in
  *" 8 "*|*" 9 "*)
    if command -v Rscript >/dev/null 2>&1 && ! R_LIBS_USER="$(source scripts/lib/files.sh; r_library "$REPO_DIR")" Rscript -e '
         .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
         quit(status = if (requireNamespace("admixtools", quietly = TRUE)) 0 else 1)' >/dev/null 2>&1; then
      MISSING="$MISSING ADMIXTOOLS2"
    fi ;;
esac

if [[ -n ${MISSING// /} ]]; then
  echo >&2
  echo "  Missing tools:$MISSING" >&2
  echo >&2
  echo "  Everything comes from one environment plus one R package:" >&2
  echo >&2
  echo "    conda env update -n genome-pipeline -f environment.yml" >&2
  echo "    conda activate genome-pipeline" >&2
  [[ $MISSING != *Rscript* && $MISSING != *ADMIXTOOLS2* ]] || echo "    bash scripts/08_qpadm.sh -I" >&2
  echo >&2
  echo "  Or go without the steps that need them:" >&2
  case "$MISSING" in *rfmix*|*SHAPEIT5*) echo "    -x \"10 11\"   no local ancestry" >&2 ;; esac
  case "$MISSING" in *Rscript*|*ADMIXTOOLS2*) echo "    -x \"8 9\"     no qpAdm, no Neanderthal ancestry" >&2 ;; esac
  echo "  The report says which analyses are missing." >&2
  echo >&2
  [[ $DRYRUN -eq 1 ]] || die "install what is missing, then run this again"
fi

if [[ $DRYRUN -eq 1 ]]; then
  echo >&2
  echo "Dry run. The commands that would run:" >&2
  for s in "${PLANNED[@]:-}"; do [[ -n $s ]] && echo "  $(step_command "$s")" >&2; done
  echo "  python3 scripts/build_ancestry_report.py --name $(q "$NAME") --owner $(q "$OWNER") --profile $PROFILE --exclude $(q "$LEAVE_OUT")" >&2
  exit 0
fi

# ------------------------------------------------------------------- run it
# -F means nothing personal survives: a kept intermediate would quietly feed
# the old genotypes into the new run. Only folders the pipeline makes go.
if [[ $FORCE -eq 1 && -d $RESULTS ]]; then
  log "-F: deleting the earlier results and intermediate files in $RESULTS"
  for d in .provenance 01_explore 03_ancestry 04_regional 05_deep_ancestry 07_countries \
           07_countries_regional 08_qpadm 09_archaic 11_local_ancestry 12_maps; do
    rm -rf "${RESULTS:?}/$d"
  done
  rm -f "$RESULTS/ancestry_report.json" "$RESULTS/ancestry_report.html"
fi
mkdir -p "$RESULTS"
prov claim "${ABOUT[@]}" || die "could not write to $RESULTS"

FAILED=()
START=$(date +%s)
for s in "${PLANNED[@]:-}"; do
  [[ -n $s ]] || continue
  rule
  log "step $s: $(step_label "$s")"
  rm -f "$RESULTS/.provenance/step_$s.json"      # unproven until it finishes
  [[ $s == 12 ]] && NOT_OURS=$(prov invalid --results "$RESULTS" --profile "$PROFILE" --exclude "$LEAVE_OUT")
  cmd=$(step_command "$s")
  if eval "$cmd" && { case $s in 2|4|10) true ;; *) prov stamp "${ABOUT[@]}" --step "$s" ;; esac; }; then
    log "step $s finished"
  else
    log "step $s FAILED"
    FAILED+=("$s")
    if [[ $STOP_ON_ERROR -eq 1 ]]; then
      die "stopping at step $s (-e). Fix it and run again; finished steps are kept."
    fi
  fi
done

# The report is built only from results proven to be this genome's. A step that
# failed or was never run shows as "Analysis pending" rather than guessed at.
rule
log "building the report"
if python3 scripts/build_ancestry_report.py --name "$NAME" --owner "$OWNER" --profile "$PROFILE" --exclude "$LEAVE_OUT"; then
  log "report written"
else
  log "report build FAILED"
  FAILED+=("report")
fi

ELAPSED=$(( $(date +%s) - START ))
rule
printf '  finished in %dh %dm\n' $((ELAPSED / 3600)) $(((ELAPSED % 3600) / 60)) >&2
if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "  these did not finish: ${FAILED[*]}" >&2
  echo "  the report was still built, and says which analyses are missing." >&2
  rule
  exit 1
fi
echo "  open $(cat "$RESULTS/report_path.txt")" >&2
rule
