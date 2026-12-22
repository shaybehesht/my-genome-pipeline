#!/usr/bin/env bash
# Remove duplicate AADR metadata left in panel directories by older runs.
#
# Every AADR step used to keep its own copy of the same four files, about
# 51 MB each. They now live once in reference/aadr_common/ (see
# scripts/lib/aadr_common.sh) and the steps read them from there, so the
# per-panel copies are dead weight.
#
# Lists what it would remove and stops. Pass -y to actually remove it.
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${AADR_CACHE:-$REPO_DIR/reference/aadr_common}"
APPLY=0
while getopts "yh" o; do case $o in
  y) APPLY=1 ;;
  h) sed -n '2,11p' "$0"; exit 0 ;;
  *) exit 2 ;;
esac; done

NAMES=(
  "v66.p1_HO.aadr.PUB.anno"
  "v66.p1_HO.aadr.patch.PUB.ind"
  "v66.p1_HO.aadr.patch.PUB.snp"
  "hg19ToHg38.over.chain.gz"
)

if [[ ! -d $CACHE ]]; then
  echo "No shared cache at $CACHE yet."
  echo "Run any AADR step (4, 5, 8 or 9) once; it builds the cache from what you already have."
  exit 0
fi

total=0; found=0
echo "Shared cache: $CACHE"
echo
for n in "${NAMES[@]}"; do
  [[ -s "$CACHE/$n" ]] || { echo "  note: $n is not in the cache yet, skipping it"; continue; }
  while IFS= read -r f; do
    [[ -n $f ]] || continue
    sz=$(du -k "$f" | cut -f1)
    total=$(( total + sz )); found=$(( found + 1 ))
    printf '  %6s MB  %s\n' "$(( sz / 1024 ))" "${f#"$REPO_DIR"/}"
    [[ $APPLY -eq 1 ]] && rm -f "$f"
  done < <(find "$REPO_DIR/reference" -maxdepth 2 -name "$n" -not -path "$CACHE/*" 2>/dev/null || true)
done

echo
if [[ $found -eq 0 ]]; then
  echo "Nothing to remove: no duplicates outside the cache."
elif [[ $APPLY -eq 1 ]]; then
  echo "Removed $found duplicate file(s), reclaiming about $(( total / 1024 )) MB."
else
  echo "$found duplicate file(s), about $(( total / 1024 )) MB. Nothing was removed."
  echo "Re-run with -y to remove them:  bash scripts/tidy_aadr_cache.sh -y"
fi
