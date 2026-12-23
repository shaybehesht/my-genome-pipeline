# Shared AADR metadata cache, sourced by steps 4, 5, 8 and 9.
#
# Every AADR step needs the same four files: the .anno, .ind and .snp from the
# release, and the UCSC liftover chain. Together they are about 51 MB. Before
# this, each step kept its own copy inside its own panel directory -- six
# copies on a full run, roughly 300 MB of the same bytes -- and found them by
# scanning reference/ with `find`, so which copy you got depended on directory
# order.
#
# They now live once in reference/aadr_common/ and every step reads them from
# there. An existing copy left by an older run is adopted rather than
# re-downloaded, so upgrading costs nothing.
#
# The caller must already define REPO_DIR and log(). The release's file names
# and addresses are filled in here when the caller has not set them, so a step
# that only reuses the metadata does not have to repeat them.
#
# AADR v66.p1 on Harvard Dataverse, doi:10.7910/DVN/FFIDCW (CC0).
: "${AADR_VERSION:=v66.p1}"
: "${DV:=https://dataverse.harvard.edu/api/access/datafile}"
: "${UA:=my-genome-pipeline/0.1 (reference panel builder)}"
: "${ANNO_NAME:=v66.p1_HO.aadr.PUB.anno}"       "${ANNO_ID:=13994528}"
: "${IND_NAME:=v66.p1_HO.aadr.patch.PUB.ind}"   "${IND_ID:=13994526}"
: "${SNP_NAME:=v66.p1_HO.aadr.patch.PUB.snp}"   "${SNP_ID:=13994527}"
: "${GENO_NAME:=v66.p1_HO.aadr.patch.PUB.geno}" "${GENO_ID:=13994808}" "${GENO_BYTES:=4029634650}"
: "${CHAIN_URL:=https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz}"

# The caller's log() may write to stdout (step 8 does) or stderr (step 4
# does). These functions print their result on stdout for $(...) to capture,
# so route every message to stderr regardless of which kind it is.
_aadr_log() { log "$@" >&2; }

# aadr_meta_dir -- make sure the shared metadata is present, print its path.
aadr_meta_dir() {
  local cache="${AADR_CACHE:-$REPO_DIR/reference/aadr_common}"
  mkdir -p "$cache"

  local pair fname fid found
  for pair in "$ANNO_NAME:$ANNO_ID" "$IND_NAME:$IND_ID" "$SNP_NAME:$SNP_ID"; do
    fname=${pair%:*}; fid=${pair#*:}
    [[ -s "$cache/$fname" ]] && continue

    # Adopt a copy an earlier run left in a panel directory. Moving rather
    # than copying is deliberate: it reclaims the duplicate, and every step
    # reads the cache now, so nothing is left pointing at the old path.
    found=$(find "$REPO_DIR/reference" -maxdepth 2 -name "$fname" -size +1k \
              -not -path "$cache/*" 2>/dev/null | head -1 || true)
    if [[ -n $found ]]; then
      _aadr_log "adopting $fname from $(basename "$(dirname "$found")")"
      mv "$found" "$cache/$fname"
    else
      _aadr_log "downloading $fname"
      curl -fL --retry 5 -C - -A "$UA" -o "$cache/$fname.part" "$DV/$fid" \
        || { rm -f "$cache/$fname.part"; echo "ERROR: could not fetch $fname" >&2; return 1; }
      mv "$cache/$fname.part" "$cache/$fname"
    fi
  done

  local chain="$cache/hg19ToHg38.over.chain.gz"
  if [[ ! -s $chain ]]; then
    found=$(find "$REPO_DIR/reference" -maxdepth 2 -name "hg19ToHg38.over.chain.gz" \
              -size +1k -not -path "$cache/*" 2>/dev/null | head -1 || true)
    if [[ -n $found ]]; then
      _aadr_log "adopting the liftover chain from $(basename "$(dirname "$found")")"
      mv "$found" "$chain"
    else
      _aadr_log "downloading the liftover chain"
      curl -fL --retry 5 -A "$UA" -o "$chain.part" "$CHAIN_URL" \
        || { rm -f "$chain.part"; echo "ERROR: could not fetch the liftover chain" >&2; return 1; }
      mv "$chain.part" "$chain"
    fi
  fi

  printf '%s\n' "$cache"
}

# aadr_geno_source DIR -- print where to read genotypes from.
#
# Normally the release's address: the builder fetches only the individuals it
# needs, a few hundred MB at most. If the whole 4 GB file is already in the
# shared folder it is used instead, which is how to carry on while Dataverse
# is down. Its size is checked here because a cut-off copy would otherwise be
# read as if the missing people had no data.
aadr_geno_source() {
  local file="$1/$GENO_NAME" size
  if [[ -s $file ]]; then
    size=$(wc -c < "$file" | tr -d ' ')
    if [[ $size -ne $GENO_BYTES ]]; then
      echo "ERROR: $file is $size bytes, not $GENO_BYTES -- it is incomplete; delete it or finish the copy" >&2
      return 1
    fi
    _aadr_log "reading genotypes from the local copy of $GENO_NAME"
    printf '%s\n' "$file"
  else
    printf '%s\n' "$DV/$GENO_ID"
  fi
}

# aadr_verify_meta DIR -- check the three release files against the release's
# own md5 list, fetching the list if needed. Returns non-zero on a mismatch.
aadr_verify_meta() {
  local cache=$1 md5file="$1/${AADR_VERSION}__files.md5sum" name want got md5cmd
  [[ -n ${MD5_ID:-} ]] || return 0
  if [[ ! -s $md5file ]]; then
    curl -fsSL --retry 5 -A "$UA" -o "$md5file.part" "$DV/$MD5_ID" \
      && mv "$md5file.part" "$md5file" || { rm -f "$md5file.part"; return 0; }
  fi
  if command -v md5sum >/dev/null; then md5cmd="md5sum"; else md5cmd="md5 -r"; fi
  for name in "$ANNO_NAME" "$IND_NAME" "$SNP_NAME"; do
    want=$(awk -v f="$name" '$NF == f || $NF == "./"f || $NF == "aadr_"f {print $(NF-1); exit}' \
           "$md5file" 2>/dev/null || true)
    [[ -n $want ]] || { _aadr_log "WARNING: no checksum listed for $name"; continue; }
    got=$($md5cmd "$cache/$name" | awk '{print $1}')
    if [[ $want != "$got" ]]; then
      echo "ERROR: checksum mismatch for $name -- delete $cache/$name and rerun" >&2
      return 1
    fi
  done
  _aadr_log "AADR metadata checksums verified"
}
