# Shared file checks. Source this from a step that defines log().

# r_library REPO -- where this R keeps the packages the pipeline installs.
# A compiled package works only with the R it was built for. Another R may load
# it all the same and crash, so every R installation gets a folder of its own
# and packages from an earlier one are never seen.
r_library() {
  Rscript --vanilla -e 'cat(sprintf("%s/.rlib/R-%s.%s-%s-%s", commandArgs(TRUE)[1], R.version$major,
    sub("[.].*", "", R.version$minor), R.version$platform, {
      h <- 7; for (i in utf8ToInt(R.home())) h <- (h * 31 + i) %% 2147483647; sprintf("%08x", as.integer(h))}))' "$1"
}

# The same lines, in any order. `sort` follows the terminal's language
# settings, so one list can come out in a different order on another terminal;
# comparing the files as they are would call that a change.
same_lines() { cmp -s <(LC_ALL=C sort -u "$1") <(LC_ALL=C sort -u "$2"); }

# Can bcftools go straight to one position? That needs bgzip compression and
# an index. The position does not have to exist.
can_jump() { bcftools view -H -r 1:1-1 "$1" >/dev/null 2>&1; }

PROVENANCE="${BASH_SOURCE[0]%/*}/provenance.py"

# genome_key VCF SAMPLE -- SHA-256 of the VCF, a tab, the sample ID.
genome_key() { "${PYTHON:-python3}" -I "$PROVENANCE" genome "$1" ${2:+"$2"}; }
sites_key() { LC_ALL=C sort -u "$1" | "${PYTHON:-python3}" -I -c 'import hashlib,sys; print(hashlib.sha256(sys.stdin.buffer.read()).hexdigest())'; }

# Goes up when genotypes are read by different rules, so that calls read by the
# old ones are read again. 2: FORMAT/FT counts as well as FILTER.
CALL_RULES=2

# sample_calls VCF SAMPLE -T|-R SITES
# CHROM POS REF ALT FILTER GT for one person. Every step reads genotypes here.
#
# A VCF can reject a call in two places: FILTER judges the site, FORMAT/FT
# judges this sample's genotype there. Failing either one is failing, so a
# failed FT is reported in the FILTER column.
#
# FT is optional, and bcftools refuses to name a field that a file does not
# have, so a file without it is read a second way. If FT turns up after all,
# undeclared and part way through, that is an error: carrying on would ignore
# the very field that says which calls are bad.
sample_calls() {
  local err fields='%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%GT' rc=0
  err=$(mktemp) || return 1
  if ! bcftools query -s "$2" "$3" "$4" -f "$fields"'\t%FT]\n' "$1" 2>"$err" \
       | awk -F'\t' 'BEGIN {OFS = FS} $7 != "" && $7 != "." && $7 != "PASS" {$5 = "FT=" $7} {print $1, $2, $3, $4, $5, $6}'; then
    if grep -q 'no such tag defined in the VCF header: FORMAT/FT' "$err"; then
      bcftools query -s "$2" "$3" "$4" -f "$fields"']\n' "$1" 2>"$err" || rc=1
      if grep -q "FORMAT 'FT'" "$err"; then
        echo "ERROR: this VCF uses the genotype filter FT without declaring it in its header, so failed calls cannot be told apart. Add the header line with: bcftools annotate -h" >&2
        rc=1
      fi
    else
      rc=1
    fi
  fi
  [[ $rc -eq 0 ]] || cat "$err" >&2
  rm -f "$err"
  return $rc
}

# find_calls RESULTS SITES [GENOME_KEY]
# A calls file an earlier step read at exactly these sites. Each one carries a
# note (.from) of the genome, sample and sites it was read from; without a
# matching note it is not reused, because it may be another person's.
find_calls() {
  local results=$1 want c
  want="$(sites_key "$2")"$'\t'"rules$CALL_RULES" || return 1
  for c in "$results"/*/work/calls_at_reference_sites.tsv "$results"/*/work/calls.tsv; do
    [[ -f $c && -s $c.from ]] || continue
    if [[ -n ${3:-} ]]; then
      [[ "$(cat "$c.from")" == "$3"$'\t'"$want" ]] || continue
    else
      [[ "$(cut -f3,4 "$c.from")" == "$want" ]] || continue
    fi
    printf '%s\n' "$c"; return 0
  done
  return 1
}

# read_calls VCF SAMPLE SITES OUT -- your genotypes at the panel's sites.
# Written under a temporary name, so an interrupted read is never mistaken
# for a short one.
read_calls() {
  local key
  key=$(genome_key "$1" "$2") || return 1
  rm -f "$4" "$4.from"
  sample_calls "$1" "$2" -T "$3" > "$4.part" || return 1
  mv "$4.part" "$4" && printf '%s\t%s\trules%s\n' "$key" "$(sites_key "$3")" "$CALL_RULES" > "$4.from"
}

# indexed_vcf INPUT STEP1_COPY NEW_COPY [THREADS]
# Prints the file to read when a step has to jump to a chromosome: INPUT when
# it can be indexed, otherwise the bgzipped copy step 1 made, otherwise a new
# copy. Plain gzip looks the same as bgzip from outside but cannot be indexed.
indexed_vcf() {
  local input=$1 step1=$2 new=$3 threads=${4:-4} c key
  if can_jump "$input"; then printf '%s\n' "$input"; return 0; fi
  key=$(genome_key "$input" "") || return 1
  for c in "$step1" "$new"; do
    # Only a copy of this very file. A date and matching sample names are not
    # enough: many labs call every sample "SAMPLE".
    if [[ -s $c && -s $c.from && "$(cat "$c.from")" == "$key" ]] && can_jump "$c"; then
      log "Your VCF cannot be indexed as it is, so reading the bgzipped copy: $c" >&2
      printf '%s\n' "$c"; return 0
    fi
  done
  log "Your VCF has no usable index, so making a bgzipped, indexed copy: $new" >&2
  mkdir -p "$(dirname "$new")" && rm -f "$new.from" || return 1
  bcftools view --threads "$threads" -Oz -o "$new.part" "$input" >&2 || return 1
  mv "$new.part" "$new" && bcftools index -f -t "$new" >&2 || return 1
  printf '%s\n' "$key" > "$new.from"
  printf '%s\n' "$new"
}
