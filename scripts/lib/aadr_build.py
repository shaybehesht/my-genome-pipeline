#!/usr/bin/env python3
"""Build a PLINK reference panel from the Allen Ancient DNA Resource (AADR).

Reads the AADR Human Origins release (.anno, .ind, .snp, .geno), keeps the
present-day individuals named by a region file, lifts the SNP coordinates from
hg19 to GRCh38, and writes ref.bed / ref.bim / ref.fam plus labels.tsv.

Only the selected individuals' genotype records are read. The v66-style
"patch" .geno file is individual-major (magic TGENO), so a regional panel can be
fetched over HTTP with byte ranges instead of downloading the whole 4 GB file.

Allele coding, verified against GRCh37 for v66.p1:
  * the first allele column of the .snp file is the hg19 reference base;
  * a packed genotype value counts copies of that first allele (3 = missing).
So the PLINK A2 (.bim column 6) is the reference allele and A1 (column 5) is the
alternate, matching what step 3 expects from variant IDs of the form
chrom:pos:REF:ALT.
"""

from __future__ import annotations

import argparse
import csv
import re
import os
import sys
import time
import urllib.error
import urllib.request

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from liftover import LiftOver, complement, normalize_chrom  # noqa: E402

# .anno columns are long sentences; these are their fixed positions in v66.
ANNO_GENETIC_ID = 0
ANNO_INDIVIDUAL_ID = 2
ANNO_DATE_BP = 10
ANNO_GROUP = 14
ANNO_LOCALITY = 15
ANNO_COUNTRY = 16
ANNO_DATA_TYPE = 21
ANNO_SEX = 30
ANNO_LAT = 17
ANNO_LON = 18
ANNO_SNPS_HO = 27
ANNO_ASSESSMENT = 47

# Curator flags that mark an individual as an outlier, a duplicate or a reject.
BAD_SUFFIXES = (
    "-o", "-oPCA", "-oAfrica", "-oRelative", "-oContam", "-oLowCov",
    "-QCremove", "-Dup", "-Discovery", "-Ignore", "-lc", "-lowcov",
)
BAD_PREFIXES = ("Ignore_",)
BAD_SUBSTRINGS = ("-QCremove", "_WGA", "_contam", "-outlier")
# AADR marks members of a related/duplicate pair as Group_1-1, Group_2-2 etc.
RELATED_PAIR = re.compile(r"_\d+-\d+$")
GOOD_ASSESSMENTS = ("pass", "provisional_pass", "merge_pass")
# Preference order when the same person appears more than once.
DATA_TYPE_RANK = {
    "humanorigins": 0,
    "shotgun.diploid": 1,
    "shotgun": 2,
    "1240k": 3,
    "2m": 4,
}
AUTOSOMES = {str(c) for c in range(1, 23)}

# Harvard Dataverse refuses the default Python-urllib user agent.
USER_AGENT = "my-genome-pipeline/0.1 (reference panel builder)"

# EIGENSTRAT value (copies of the reference allele) -> PLINK1 two-bit code.
# PLINK: 00 = two copies of A1 (alt), 10 = het, 11 = two copies of A2 (ref),
# 01 = missing.
EIG_TO_PLINK = np.array([0b00, 0b10, 0b11, 0b01], dtype=np.uint8)


def log(msg):
    print(f"[aadr] {msg}", file=sys.stderr, flush=True)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def _as_float(value):
    try:
        return float(str(value).replace(",", "").strip())
    except ValueError:
        return 0.0


def flagged(group: str) -> bool:
    if group.startswith(BAD_PREFIXES):
        return True
    if group.endswith(BAD_SUFFIXES):
        return True
    if RELATED_PAIR.search(group):
        return True
    return any(s in group for s in BAD_SUBSTRINGS)


# --------------------------------------------------------------- region file


class Rule:
    __slots__ = ("match", "value", "region", "label", "locality")

    def __init__(self, match, value, region, label, locality):
        self.match = match
        self.value = value
        self.region = region
        self.label = label
        self.locality = locality


def read_region_file(path):
    rules = []
    with open(path, encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            f = [x.strip() for x in line.split("\t")]
            if len(f) < 3:
                die(f"{path}:{lineno}: need at least 3 tab-separated fields")
            match, value, region = f[0], f[1], f[2]
            label = f[3] if len(f) > 3 and f[3] not in ("", "-") else None
            locality = f[4] if len(f) > 4 and f[4] not in ("", "-") else None
            if match not in ("group", "country", "locality"):
                die(f"{path}:{lineno}: match must be group, country or locality")
            rules.append(Rule(match, value, region, label, locality))
    if not rules:
        die(f"{path}: no rules found")
    return rules


def classify(row, rules):
    """First matching rule wins; returns (region, label) or None."""
    group = row[ANNO_GROUP].strip()
    country = row[ANNO_COUNTRY].strip()
    locality = row[ANNO_LOCALITY].strip()
    for r in rules:
        if r.match == "group" and group != r.value:
            continue
        if r.match == "country" and country != r.value:
            continue
        if r.match == "locality":
            if group != r.value:
                continue
            if r.locality and r.locality.lower() not in locality.lower():
                continue
        elif r.locality and r.locality.lower() not in locality.lower():
            continue
        return r.region, (r.label or group)
    return None


# ------------------------------------------------------------- AADR metadata


def read_anno(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if len(rows) < 2:
        die(f"{path}: looks empty")
    return rows[1:]


def read_ind(path):
    ids = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            f = raw.split()
            if f:
                ids.append(f[0])
    return ids


def select_individuals(anno_rows, ind_ids, rules, max_date_bp=0, keep_flagged=False):
    if len(anno_rows) != len(ind_ids):
        die(
            f".ind has {len(ind_ids)} individuals but .anno has {len(anno_rows)} rows; "
            "they must be the same release"
        )

    chosen = {}  # individual id -> dict
    counts = {"not_present_day": 0, "assessment": 0, "flagged": 0, "no_region": 0,
              "non_human": 0, "duplicate": 0}

    for idx, (row, gid) in enumerate(zip(anno_rows, ind_ids)):
        if len(row) <= ANNO_ASSESSMENT:
            continue
        data_type = row[ANNO_DATA_TYPE].strip()
        if data_type == "Reference Genome" or gid.endswith(".REF"):
            counts["non_human"] += 1
            continue
        date = row[ANNO_DATE_BP].strip()
        try:
            date_bp = float(date) if date not in ("", "..") else float("inf")
        except ValueError:
            date_bp = float("inf")
        if date_bp > max_date_bp:
            counts["not_present_day"] += 1
            continue
        if row[ANNO_ASSESSMENT].strip().lower() not in GOOD_ASSESSMENTS:
            counts["assessment"] += 1
            continue
        group = row[ANNO_GROUP].strip()
        if not keep_flagged and flagged(group):
            counts["flagged"] += 1
            continue
        hit = classify(row, rules)
        if hit is None:
            counts["no_region"] += 1
            continue
        region, label = hit

        key = row[ANNO_INDIVIDUAL_ID].strip() or gid
        rank = DATA_TYPE_RANK.get(data_type.lower(), 9)
        cand = {
            "row_index": idx,
            "genetic_id": gid,
            "individual_id": key,
            "region": region,
            "label": label,
            "group": group,
            "country": row[ANNO_COUNTRY].strip(),
            "locality": row[ANNO_LOCALITY].strip(),
            "sex": row[ANNO_SEX].strip(),
            "data_type": data_type,
            "date_bp": 0.0 if date_bp == float("inf") else date_bp,
            "rank": rank,
            "coverage": _as_float(row[ANNO_SNPS_HO]),
            "lat": row[ANNO_LAT].strip(),
            "lon": row[ANNO_LON].strip(),
        }
        prev = chosen.get(key)
        if prev is None:
            chosen[key] = cand
        else:
            counts["duplicate"] += 1
            if rank < prev["rank"]:
                chosen[key] = cand

    picked = sorted(chosen.values(), key=lambda d: d["row_index"])
    return picked, counts


# -------------------------------------------------------------- genotype I/O


class GenoSource:
    """Reads whole individual records from a .geno file, local or over HTTP."""

    def __init__(self, location, retries=4):
        self.location = location
        self.retries = retries
        self.is_url = str(location).startswith(("http://", "https://"))
        self._resolved = None
        head = self._read(0, 48)
        magic = head[:8].decode("ascii", "replace").strip()
        fields = head.decode("ascii", "replace").split()
        if magic.startswith("TGENO"):
            self.transposed = True
        elif magic.startswith("GENO"):
            self.transposed = False
        else:
            die(f"{location}: not an EIGENSTRAT packed .geno file (magic {magic!r})")
        try:
            self.n_ind = int(fields[1])
            self.n_snp = int(fields[2])
        except (IndexError, ValueError):
            die(f"{location}: cannot read individual/SNP counts from the header")
        if not self.transposed:
            die(
                f"{location}: this is a SNP-major (GENO) file. Only the "
                "individual-major (TGENO) 'patch' files support selecting "
                "individuals without reading everything; download the "
                "v*_HO.aadr.patch.PUB.geno file instead."
            )
        self.record_len = max(48, (self.n_snp + 3) // 4)

    # -- transport

    def _resolve(self):
        """Current URL to range-request.

        Dataverse answers with a redirect to a storage URL that is signed for
        GET only, so a HEAD request to it is refused. The first ranged GET is
        therefore sent to the Dataverse URL itself and the URL it lands on is
        reused for the rest of the run, until it expires.
        """
        return self._resolved or self.location

    def _read(self, offset, length):
        if not self.is_url:
            with open(self.location, "rb") as fh:
                fh.seek(offset)
                data = fh.read(length)
            if len(data) != length:
                die(f"{self.location}: short read at offset {offset}")
            return data

        last = None
        for attempt in range(self.retries):
            url = self._resolve()
            try:
                req = urllib.request.Request(url, headers={
                    "Range": f"bytes={offset}-{offset + length - 1}",
                    "User-Agent": USER_AGENT,
                })
                with urllib.request.urlopen(req, timeout=300) as resp:
                    data = resp.read()
                    landed = resp.geturl()
                if len(data) == length:
                    self._resolved = landed
                    return data
                last = f"got {len(data)} bytes, wanted {length}"
            except (urllib.error.URLError, OSError, TimeoutError) as exc:
                last = str(exc)
                # During an outage Dataverse redirects every download to its
                # status page, which then refuses scripts with a bare 403.
                if "support.dataverse" in (getattr(exc, "url", None) or ""):
                    die("Harvard Dataverse, which hosts the AADR, is down. See "
                        "https://support.dataverse.harvard.edu/status and run "
                        "this again once it is back; finished steps are kept.")
            # A signed link expires; go back to the original URL next time.
            self._resolved = None
            time.sleep(3 * (attempt + 1))
        die(f"{self.location}: range request failed ({last})")

    # -- records

    def fetch_records(self, indices, gap_tolerance=8):
        """Return {index: bytes} for the given individual indices.

        Neighbouring indices are fetched in one request; a gap of up to
        gap_tolerance records is bridged rather than split, since one larger
        read beats two round trips.
        """
        order = sorted(set(indices))
        runs = []
        for i in order:
            if runs and i - runs[-1][1] <= gap_tolerance + 1:
                runs[-1][1] = i
            else:
                runs.append([i, i])

        out = {}
        wanted = set(order)
        total = sum(r[1] - r[0] + 1 for r in runs)
        done = 0
        for first, last in runs:
            offset = 48 + first * self.record_len
            length = (last - first + 1) * self.record_len
            blob = self._read(offset, length)
            for i in range(first, last + 1):
                if i in wanted:
                    start = (i - first) * self.record_len
                    out[i] = blob[start:start + self.record_len]
            done += last - first + 1
            log(f"  genotypes {done}/{total} records ({len(runs)} ranges)")
        return out


def decode_chunk(records, first_snp, n_snps, n_total_snps):
    """Decode SNPs [first_snp, first_snp + n_snps) for every record.

    Returns a (n_records, n_snps) uint8 array of EIGENSTRAT values.
    """
    byte_start = first_snp // 4
    byte_end = (first_snp + n_snps + 3) // 4
    offset = first_snp - byte_start * 4
    out = np.empty((len(records), n_snps), dtype=np.uint8)
    for r, rec in enumerate(records):
        b = np.frombuffer(rec[byte_start:byte_end], dtype=np.uint8)
        # Two bits per SNP, most significant pair first.
        vals = np.stack([(b >> 6) & 3, (b >> 4) & 3, (b >> 2) & 3, b & 3], axis=1).ravel()
        out[r] = vals[offset:offset + n_snps]
    return out


# ------------------------------------------------------------------ SNP prep


def prepare_snps(snp_path, lifter, autosomes_only=True, drop_ambiguous=False,
                 keep_minus_strand=False):
    """Read the .snp file and lift every position. Returns (keep, bim_rows).

    Variants whose chain alignment is on the minus strand are dropped by
    default. Complementing their alleles is correct in principle, and was
    right for 187 of the 198 such variants on the Human Origins array when
    checked against the GRCh38 reference; the 11 exceptions sit in the
    rearranged 1q21.1 region, where the lifted position carries the other
    allele. They are 0.03% of the array, so dropping the class costs nothing
    and removes a category of silent error.
    """
    keep = []
    bim = []
    stats = {"total": 0, "non_autosome": 0, "not_lifted": 0, "bad_alleles": 0,
             "ambiguous": 0, "flipped": 0, "minus_strand_dropped": 0}
    with open(snp_path, encoding="utf-8", errors="replace") as fh:
        for i, raw in enumerate(fh):
            f = raw.split()
            if len(f) < 6:
                continue
            stats["total"] += 1
            name, chrom, cm, pos, a_ref, a_alt = f[0], f[1], f[2], f[3], f[4].upper(), f[5].upper()
            # AADR numbers X as 23 and Y as 24.
            chrom = {"23": "X", "24": "Y", "90": "M", "91": "M"}.get(chrom, chrom)
            if autosomes_only and chrom not in AUTOSOMES:
                stats["non_autosome"] += 1
                continue
            if a_ref not in "ACGT" or a_alt not in "ACGT" or a_ref == a_alt:
                stats["bad_alleles"] += 1
                continue
            lifted = lifter.lift(chrom, int(pos))
            if lifted is None:
                stats["not_lifted"] += 1
                continue
            new_chrom, new_pos, flip = lifted
            if new_chrom != chrom:
                stats["not_lifted"] += 1
                continue
            if flip:
                if not keep_minus_strand:
                    stats["minus_strand_dropped"] += 1
                    continue
                a_ref, a_alt = complement(a_ref), complement(a_alt)
                stats["flipped"] += 1
            if drop_ambiguous and {a_ref, a_alt} in ({"A", "T"}, {"C", "G"}):
                stats["ambiguous"] += 1
                continue
            keep.append(i)
            bim.append(
                (new_chrom, f"{new_chrom}:{new_pos}:{a_ref}:{a_alt}", cm, str(new_pos),
                 a_alt, a_ref, name)
            )
    return keep, bim, stats


# --------------------------------------------------------------------- write


def write_panel(out_dir, picked, bim_rows, keep_idx, records, n_total_snps,
                chunk=20000):
    os.makedirs(out_dir, exist_ok=True)
    fam_path = os.path.join(out_dir, "ref.fam")
    bim_path = os.path.join(out_dir, "ref.bim")
    bed_path = os.path.join(out_dir, "ref.bed")

    sex_code = {"M": "1", "F": "2"}
    with open(fam_path, "w", encoding="utf-8") as fh:
        for p in picked:
            fh.write(
                f"{p['label']}\t{p['genetic_id']}\t0\t0\t"
                f"{sex_code.get(p['sex'].upper()[:1], '0')}\t-9\n"
            )

    with open(bim_path, "w", encoding="utf-8") as fh:
        for chrom, vid, cm, pos, a1, a2, _name in bim_rows:
            fh.write(f"{chrom}\t{vid}\t{cm}\t{pos}\t{a1}\t{a2}\n")

    recs = [records[p["row_index"]] for p in picked]
    n_ind = len(recs)
    keep = np.asarray(keep_idx, dtype=np.int64)
    bytes_per_variant = (n_ind + 3) // 4

    with open(bed_path, "wb") as fh:
        fh.write(bytes([0x6C, 0x1B, 0x01]))
        for start in range(0, len(keep), chunk):
            sel = keep[start:start + chunk]
            lo, hi = int(sel[0]), int(sel[-1]) + 1
            block = decode_chunk(recs, lo, hi - lo, n_total_snps)
            sub = block[:, sel - lo]                      # (n_ind, n_variants)
            codes = EIG_TO_PLINK[sub].T                   # (n_variants, n_ind)
            pad = (-n_ind) % 4
            if pad:
                codes = np.pad(codes, ((0, 0), (0, pad)), constant_values=0b01)
            g = codes.reshape(codes.shape[0], -1, 4)
            packed = (g[:, :, 0] | (g[:, :, 1] << 2) | (g[:, :, 2] << 4) | (g[:, :, 3] << 6))
            fh.write(packed.astype(np.uint8).tobytes())
            log(f"  wrote {min(start + chunk, len(keep))}/{len(keep)} variants")
    return bytes_per_variant


def write_labels(out_dir, picked):
    with open(os.path.join(out_dir, "labels.tsv"), "w", encoding="utf-8") as fh:
        fh.write("IID\tgroup\tpopulation\n")
        for p in picked:
            fh.write(f"{p['genetic_id']}\t{p['region']}\t{p['label']}\n")
    with open(os.path.join(out_dir, "selection.tsv"), "w", encoding="utf-8") as fh:
        fh.write("genetic_id\tindividual_id\tregion\tlabel\taadr_group\tcountry\t"
                 "locality\tdata_type\tdate_bp\tlatitude\tlongitude\n")
        for p in picked:
            fh.write(
                f"{p['genetic_id']}\t{p['individual_id']}\t{p['region']}\t{p['label']}\t"
                f"{p['group']}\t{p['country']}\t{p['locality']}\t{p['data_type']}\t"
                f"{p['date_bp']:.0f}\t{p['lat']}\t{p['lon']}\n"
            )


# ---------------------------------------------------------------------- main


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--anno", required=True, help="AADR .anno file")
    ap.add_argument("--ind", required=True, help="AADR .ind file")
    ap.add_argument("--snp", required=True, help="AADR .snp file")
    ap.add_argument("--geno", required=True,
                    help="AADR .geno file: a local path, or an https URL to fetch "
                         "the selected individuals from with byte ranges")
    ap.add_argument("--region-file", required=True, help="region definition TSV")
    ap.add_argument("--chain", required=True, help="hg19ToHg38 chain file")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--max-date-bp", type=float, default=0.0,
                    help="keep individuals at most this old (default 0: present-day only)")
    ap.add_argument("--min-per-population", type=int, default=4,
                    help="drop populations with fewer individuals (default 4)")
    ap.add_argument("--max-per-population", type=int, default=40,
                    help="keep at most this many individuals per population, "
                         "best-covered first (default 40; 0 for no cap)")
    ap.add_argument("--keep-flagged", action="store_true",
                    help="keep groups the AADR curators flagged as outliers")
    ap.add_argument("--drop-ambiguous", action="store_true",
                    help="also drop A/T and C/G SNPs")
    ap.add_argument("--keep-minus-strand", action="store_true",
                    help="keep variants whose liftover is on the minus strand, "
                         "complementing their alleles (dropped by default)")
    ap.add_argument("--keep-sex-chrom", action="store_true",
                    help="keep X and Y as well as the autosomes")
    ap.add_argument("--dry-run", action="store_true",
                    help="report the selection and stop before reading genotypes")
    a = ap.parse_args()

    rules = read_region_file(a.region_file)
    log(f"{len(rules)} rules from {a.region_file}")

    anno_rows = read_anno(a.anno)
    ind_ids = read_ind(a.ind)
    picked, counts = select_individuals(
        anno_rows, ind_ids, rules, a.max_date_bp, a.keep_flagged
    )
    log(f"{len(anno_rows)} AADR rows -> {len(picked)} individuals selected")
    log("  skipped: " + ", ".join(f"{k}={v}" for k, v in counts.items()))

    if a.min_per_population > 1:
        tally = {}
        for p in picked:
            tally[p["label"]] = tally.get(p["label"], 0) + 1
        small = {k for k, v in tally.items() if v < a.min_per_population}
        if small:
            picked = [p for p in picked if p["label"] not in small]
            log(f"  dropped {len(small)} populations with < {a.min_per_population} "
                f"individuals: {', '.join(sorted(small))}")
    if a.max_per_population:
        by_label = {}
        for p in picked:
            by_label.setdefault(p["label"], []).append(p)
        capped, trimmed = [], 0
        for label, members in by_label.items():
            if len(members) > a.max_per_population:
                members = sorted(members, key=lambda d: -d["coverage"])[:a.max_per_population]
                trimmed += 1
            capped.extend(members)
        if trimmed:
            picked = sorted(capped, key=lambda d: d["row_index"])
            log(f"  capped {trimmed} populations at {a.max_per_population} individuals")

    if not picked:
        die("no individuals selected: check the region file against the .anno groups")

    by_region = {}
    for p in picked:
        by_region.setdefault(p["region"], set()).add(p["label"])
    log("selection by region:")
    for region in sorted(by_region):
        n = sum(1 for p in picked if p["region"] == region)
        log(f"  {region:22s} {n:5d} individuals, {len(by_region[region]):3d} populations")

    os.makedirs(a.out, exist_ok=True)
    write_labels(a.out, picked)
    if a.dry_run:
        log("dry run: selection written, stopping before genotypes")
        return

    log(f"loading chain file {a.chain}")
    lifter = LiftOver(a.chain)
    log(f"  {len(lifter)} aligned blocks")

    keep_idx, bim_rows, stats = prepare_snps(
        a.snp, lifter, autosomes_only=not a.keep_sex_chrom,
        drop_ambiguous=a.drop_ambiguous, keep_minus_strand=a.keep_minus_strand,
    )
    log(f"SNPs: {stats['total']} in file -> {len(keep_idx)} kept")
    log("  " + ", ".join(f"{k}={v}" for k, v in stats.items() if k != "total"))
    if not keep_idx:
        die("no SNPs survived liftover: is the chain file the right direction?")

    src = GenoSource(a.geno)
    log(f"geno: {src.n_ind} individuals x {src.n_snp} SNPs, "
        f"{src.record_len} bytes per individual")
    if src.n_ind != len(ind_ids):
        die(f".geno has {src.n_ind} individuals but .ind has {len(ind_ids)}")
    if src.n_snp != stats["total"]:
        die(f".geno has {src.n_snp} SNPs but .snp has {stats['total']}")

    want_mb = len(picked) * src.record_len / 1e6
    log(f"reading {len(picked)} individual records (~{want_mb:.0f} MB)")
    records = src.fetch_records([p["row_index"] for p in picked])

    log(f"writing panel to {a.out}")
    write_panel(a.out, picked, bim_rows, keep_idx, records, src.n_snp)

    with open(os.path.join(a.out, "panel_info.tsv"), "w", encoding="utf-8") as fh:
        fh.write("key\tvalue\n")
        fh.write("source\tAADR Human Origins (present-day individuals)\n")
        fh.write(f"region_file\t{os.path.basename(a.region_file)}\n")
        fh.write(f"individuals\t{len(picked)}\n")
        fh.write(f"populations\t{len({p['label'] for p in picked})}\n")
        fh.write(f"regions\t{len(by_region)}\n")
        fh.write(f"variants_before_qc\t{len(keep_idx)}\n")
        fh.write("build\tGRCh38 (lifted from hg19)\n")
        fh.write(f"strand_flipped_variants\t{stats['flipped']}\n")
    log("done")


if __name__ == "__main__":
    main()
