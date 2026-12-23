# Shared file checks. Source this from a step that defines log().

# The same lines, in any order. `sort` follows the terminal's language
# settings, so one list can come out in a different order on another terminal;
# comparing the files as they are would call that a change.
same_lines() { cmp -s <(LC_ALL=C sort -u "$1") <(LC_ALL=C sort -u "$2"); }

# Can bcftools go straight to one position? That needs bgzip compression and
# an index. The position does not have to exist.
can_jump() { bcftools view -H -r 1:1-1 "$1" >/dev/null 2>&1; }

# indexed_vcf INPUT STEP1_COPY NEW_COPY [THREADS]
# Prints the file to read when a step has to jump to a chromosome: INPUT when
# it can be indexed, otherwise the bgzipped copy step 1 made, otherwise a new
# copy. Plain gzip looks the same as bgzip from outside but cannot be indexed.
indexed_vcf() {
  local input=$1 step1=$2 new=$3 threads=${4:-4} c
  if can_jump "$input"; then printf '%s\n' "$input"; return 0; fi
  for c in "$step1" "$new"; do
    # Not older than the genome it was made from, and the same people in it.
    if [[ -s $c && ! $c -ot $input ]] && can_jump "$c" \
       && [[ "$(bcftools query -l "$c")" == "$(bcftools query -l "$input")" ]]; then
      log "Your VCF cannot be indexed as it is, so reading the bgzipped copy: $c" >&2
      printf '%s\n' "$c"; return 0
    fi
  done
  log "Your VCF has no usable index, so making a bgzipped, indexed copy: $new" >&2
  mkdir -p "$(dirname "$new")" || return 1
  bcftools view --threads "$threads" -Oz -o "$new.part" "$input" >&2 || return 1
  mv "$new.part" "$new" && bcftools index -f -t "$new" >&2 || return 1
  printf '%s\n' "$new"
}
