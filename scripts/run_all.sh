#!/usr/bin/env bash
#
# Run the whole pipeline on one genome and write one HTML report.
#
#   bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name"
#
# That is the whole thing. It picks up where it left off, so you can stop it
# and run it again; a step whose output already exists is skipped unless you
# pass -F.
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
  -F        Redo every step, even ones already finished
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

while getopts ":i:o:p:n:s:t:Fdeh" opt; do
  case $opt in
    i) INPUT=$OPTARG ;;
    o) OWNER=$OPTARG ;;
    p) PROFILE=$OPTARG ;;
    n) NAME=$OPTARG ;;
    s) SAMPLE=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    F) FORCE=1 ;;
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
RESULTS="results/$NAME"
mkdir -p "$RESULTS"

# ------------------------------------------------------------------ the plan
# Each entry: step number, label, the output that proves it finished, command.
step_outputs() {
  case $1 in
    1)  echo "$RESULTS/01_explore/summary.txt" ;;
    2)  echo "reference/hgdp1kgp/prepared/labels.tsv" ;;
    3)  echo "$RESULTS/03_ancestry/ancestry_proportions.tsv" ;;
    4)  echo "reference/aadr_${PROFILE}/prepared/selection.tsv" ;;
    4b) echo "$RESULTS/04_regional/ancestry_proportions.tsv" ;;
    5)  echo "$RESULTS/05_deep_ancestry/summary.txt" ;;
    7)  echo "$RESULTS/07_countries/by_country.tsv" ;;
    7b) echo "$RESULTS/07_countries_regional/by_country.tsv" ;;
    8)  echo "$RESULTS/08_qpadm/models.tsv" ;;
    9)  echo "$RESULTS/09_archaic/summary.txt" ;;
    10) echo "reference/local_ancestry/chr22.phased.bcf" ;;
    11) echo "$RESULTS/11_local_ancestry/segments.tsv" ;;
    12) echo "$RESULTS/12_maps/maps.html" ;;
  esac
}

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

step_command() {
  case $1 in
    1)  echo "bash scripts/01_explore_vcf.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'} -t $THREADS" ;;
    2)  echo "bash scripts/02_prepare_reference.sh" ;;
    3)  echo "bash scripts/03_ancestry.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'}" ;;
    4)  echo "bash scripts/04_prepare_regional.sh -r '$REGION_FILE' -d reference/aadr_${PROFILE} -t $THREADS" ;;
    4b) echo "bash scripts/03_ancestry.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'} -r reference/aadr_${PROFILE}/prepared -o '$RESULTS/04_regional'" ;;
    5)  echo "bash scripts/05_deep_ancestry.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'} -r reference/aadr_${PROFILE}/prepared -S '$SOURCES'" ;;
    7)  echo "bash scripts/07_countries.sh -n '$NAME' -i '$INPUT' ${SAMPLE:+-s '$SAMPLE'} -t $THREADS" ;;
    7b) echo "bash scripts/07_countries.sh -n '$NAME' -r reference/aadr_${PROFILE}/prepared -c '$RESULTS/04_regional/work/calls_at_reference_sites.tsv' -o '$RESULTS/07_countries_regional'" ;;
    8)  echo "bash scripts/08_qpadm.sh -i '$INPUT' -n '$NAME' -m '$QPADM_FILE' ${SAMPLE:+-s '$SAMPLE'}" ;;
    9)  echo "bash scripts/09_archaic.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'}" ;;
    10) echo "bash scripts/10_prepare_local_ref.sh -g '${RFMIX_GROUPS}' -t $THREADS" ;;
    11) echo "bash scripts/11_local_ancestry.sh -i '$INPUT' -n '$NAME' ${SAMPLE:+-s '$SAMPLE'} -t $THREADS" ;;
    12) echo "bash scripts/12_maps.sh -n '$NAME' -s '$NAME'" ;;
  esac
}

# Step 4's output folder is named after the region file, not the profile.
if [[ -n $REGION_NAME ]]; then
  step_outputs() {
    case $1 in
      1)  echo "$RESULTS/01_explore/summary.txt" ;;
      2)  echo "reference/hgdp1kgp/prepared/labels.tsv" ;;
      3)  echo "$RESULTS/03_ancestry/ancestry_proportions.tsv" ;;
      4)  echo "reference/aadr_${PROFILE}/prepared/selection.tsv" ;;
    4b) echo "$RESULTS/04_regional/ancestry_proportions.tsv" ;;
      5)  echo "$RESULTS/05_deep_ancestry/summary.txt" ;;
      7)  echo "$RESULTS/07_countries/by_country.tsv" ;;
    7b) echo "$RESULTS/07_countries_regional/by_country.tsv" ;;
      8)  echo "$RESULTS/08_qpadm/models.tsv" ;;
      9)  echo "$RESULTS/09_archaic/summary.txt" ;;
      10) echo "reference/local_ancestry/chr22.phased.bcf" ;;
      11) echo "$RESULTS/11_local_ancestry/segments.tsv" ;;
      12) echo "$RESULTS/12_maps/maps.html" ;;
    esac
  }
fi

rule
echo "  genome   $INPUT" >&2
echo "  name     $NAME" >&2
echo "  report   $OWNER" >&2
echo "  profile  $PROFILE -- ${DESCRIPTION:-}" >&2
rule
# Step 5 done with another profile's ancient sources is not done for this one.
# Results from before the list was recorded were made with west_eurasia_full.
other_sources() {
  [[ $1 == 5 && -s "$RESULTS/05_deep_ancestry/summary.txt" ]] || return 1
  local used=west_eurasia_full
  [[ -s "$RESULTS/05_deep_ancestry/source_list.txt" ]] && used=$(cat "$RESULTS/05_deep_ancestry/source_list.txt")
  [[ $used != "$SOURCES" ]]
}
PLANNED=(); SKIPPED=()
for s in $STEPS; do
  out=$(step_outputs "$s")
  # The maps draw on the steps before them and take seconds, so they are
  # redrawn whenever one of those runs again.
  if [[ $FORCE -eq 0 && -s $out ]] && ! other_sources "$s" && [[ ! ( $s == 12 && ${#PLANNED[@]} -gt 0 ) ]]; then
    SKIPPED+=("$s")
    printf '  [skip] step %-3s %s\n' "$s" "$(step_label "$s")" >&2
  else
    PLANNED+=("$s")
    printf '  [run ] step %-3s %s\n' "$s" "$(step_label "$s")" >&2
  fi
done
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
command -v python3 >/dev/null 2>&1 || MISSING="$MISSING python3"

if [[ -n ${MISSING// /} ]]; then
  echo >&2
  echo "  Missing tools:$MISSING" >&2
  echo >&2
  case "$MISSING" in
    *rfmix*|*SHAPEIT5*)
      echo "  rfmix and SHAPEIT5 live in their own conda environment, because" >&2
      echo "  they conflict with the main one. Create it once:" >&2
      echo >&2
      echo "    conda create -n rfmix -c bioconda -c conda-forge rfmix shapeit5 bcftools plink2" >&2
      echo >&2
      echo "  Then put both environments on PATH for this run:" >&2
      echo >&2
      echo "    conda activate genome-pipeline" >&2
      echo "    export PATH=\"\$(conda info --base)/envs/rfmix/bin:\$PATH\"" >&2
      echo >&2
      echo "  Or skip local ancestry for now: everything else still runs, and" >&2
      echo "  the report will say which analyses are missing." >&2
      ;;
    *)
      echo "  conda env create -f environment.yml && conda activate genome-pipeline" >&2
      ;;
  esac
  echo >&2
  [[ $DRYRUN -eq 1 ]] || die "install what is missing, then run this again"
fi

if [[ $DRYRUN -eq 1 ]]; then
  echo >&2
  echo "Dry run. The commands that would run:" >&2
  for s in "${PLANNED[@]:-}"; do [[ -n $s ]] && echo "  $(step_command "$s")" >&2; done
  echo "  python3 scripts/build_ancestry_report.py --name '$NAME' --owner '$OWNER' --profile '$PROFILE'" >&2
  exit 0
fi

# ------------------------------------------------------------------- run it
FAILED=()
START=$(date +%s)
for s in "${PLANNED[@]:-}"; do
  [[ -n $s ]] || continue
  rule
  log "step $s: $(step_label "$s")"
  cmd=$(step_command "$s")
  if eval "$cmd"; then
    log "step $s finished"
  else
    log "step $s FAILED"
    FAILED+=("$s")
    if [[ $STOP_ON_ERROR -eq 1 ]]; then
      die "stopping at step $s (-e). Fix it and run again; finished steps are kept."
    fi
  fi
done

# The report is built from whatever exists. A step that failed or was never
# run shows as "Analysis pending" rather than being guessed at.
rule
log "building the report"
if python3 scripts/build_ancestry_report.py --name "$NAME" --owner "$OWNER" --profile "$PROFILE"; then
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
FIRST=${OWNER%% *}
echo "  open reports/${FIRST}s_Genome.html" >&2
rule
