"""Minimal UCSC chain-file liftover for single coordinates.

Only what a genotype panel needs: map one base position from a source build to a
target build, and say whether the alignment is on the opposite strand (in which
case alleles must be complemented).

Chain format reference: https://genome.ucsc.edu/goldenPath/help/chain.html
In a FROM-to-TO chain file the "t" (target) fields describe the FROM build and
the "q" (query) fields describe the TO build. tStrand is always '+'; qStrand may
be '-', in which case query coordinates are counted on the reverse strand.
"""

from __future__ import annotations

import bisect
import gzip
import io


def _open_maybe_gzip(path):
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, encoding="utf-8")


def normalize_chrom(name: str) -> str:
    """'chr1' and '1' both become '1'; 'chrM'/'MT' both become 'M'."""
    name = str(name)
    if name.lower().startswith("chr"):
        name = name[3:]
    if name.upper() == "MT":
        return "M"
    return name


class LiftOver:
    """Position-level liftover built from a UCSC chain file.

    same_chrom_only (default True) keeps only chains that stay on the same
    chromosome. A reference panel must not have variants hop between
    chromosomes, and cross-chromosome chains are almost always paralogous
    sequence rather than the locus we meant.
    """

    def __init__(self, chain_path, same_chrom_only: bool = True):
        # chrom -> parallel lists, sorted by block start
        self._starts: dict[str, list[int]] = {}
        self._ends: dict[str, list[int]] = {}
        self._qstarts: dict[str, list[int]] = {}
        self._qsizes: dict[str, list[int]] = {}
        self._flips: dict[str, list[bool]] = {}
        self._scores: dict[str, list[int]] = {}
        self._qnames: dict[str, list[str]] = {}
        self._maxend: dict[str, list[int]] = {}
        self._load(chain_path, same_chrom_only)

    # ------------------------------------------------------------------ load

    def _load(self, chain_path, same_chrom_only):
        blocks: dict[str, list[tuple]] = {}
        with _open_maybe_gzip(chain_path) as fh:
            t_chrom = q_chrom = None
            score = 0
            t_pos = q_pos = 0
            q_size = 0
            flip = False
            keep = False
            for raw in fh:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith("chain"):
                    f = line.split()
                    # chain score tName tSize tStrand tStart tEnd
                    #             qName qSize qStrand qStart qEnd id
                    score = int(f[1])
                    t_chrom = normalize_chrom(f[2])
                    q_chrom = normalize_chrom(f[7])
                    q_size = int(f[8])
                    flip = f[9] == "-"
                    t_pos = int(f[5])
                    q_pos = int(f[10])
                    keep = (not same_chrom_only) or (t_chrom == q_chrom)
                    continue
                if t_chrom is None:
                    continue
                f = line.split()
                size = int(f[0])
                if keep and size:
                    blocks.setdefault(t_chrom, []).append(
                        (t_pos, t_pos + size, q_pos, q_size, flip, score, q_chrom)
                    )
                if len(f) == 1:  # last line of this chain
                    t_chrom = None
                    continue
                t_pos += size + int(f[1])
                q_pos += size + int(f[2])

        for chrom, items in blocks.items():
            items.sort(key=lambda b: b[0])
            self._starts[chrom] = [b[0] for b in items]
            self._ends[chrom] = [b[1] for b in items]
            self._qstarts[chrom] = [b[2] for b in items]
            self._qsizes[chrom] = [b[3] for b in items]
            self._flips[chrom] = [b[4] for b in items]
            self._scores[chrom] = [b[5] for b in items]
            self._qnames[chrom] = [b[6] for b in items]
            # Running maximum of block ends, so a backward scan can stop early
            # even where blocks from different chains overlap.
            run = []
            best = -1
            for end in self._ends[chrom]:
                best = end if end > best else best
                run.append(best)
            self._maxend[chrom] = run

    # ------------------------------------------------------------------ query

    def lift(self, chrom, pos_1based: int):
        """Map a 1-based position. Returns (chrom, pos, flipped) or None.

        Where chains overlap, the highest-scoring chain wins.
        """
        chrom = normalize_chrom(chrom)
        starts = self._starts.get(chrom)
        if not starts:
            return None
        pos0 = pos_1based - 1
        ends = self._ends[chrom]
        maxend = self._maxend[chrom]

        idx = bisect.bisect_right(starts, pos0) - 1
        best = None
        best_score = None
        i = idx
        while i >= 0 and maxend[i] > pos0:
            if starts[i] <= pos0 < ends[i]:
                score = self._scores[chrom][i]
                if best_score is None or score > best_score:
                    best_score = score
                    best = i
            i -= 1
        if best is None:
            return None

        offset = pos0 - starts[best]
        q = self._qstarts[chrom][best] + offset
        if self._flips[chrom][best]:
            q = self._qsizes[chrom][best] - 1 - q
        return self._qnames[chrom][best], q + 1, self._flips[chrom][best]

    def __len__(self):
        return sum(len(v) for v in self._starts.values())


COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def complement(allele: str) -> str:
    return "".join(COMPLEMENT.get(b, "N") for b in allele.upper())
