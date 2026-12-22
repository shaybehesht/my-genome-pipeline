# Publishing prebuilt panels

The expensive part of this pipeline is building reference panels that are
**identical for every user**. There is no reason for each person to rebuild
them, and publishing them once is the single change that most widens who can
run this.

| | Build it yourself | Download prebuilt |
|---|---|---|
| Step 2, the global panel | 16 GB tarball, 14 GB extracted, 1–2 h | 82 MB |
| Step 10, the phased panel | ~10 h of phasing | 1.1 GB |
| **Total before you analyse anything** | **29 GB and ~13 h** | **~1.2 GB, minutes** |

The 29 GB is almost entirely transient: step 2 downloads a 16 GB archive,
extracts 14 GB, and keeps a 179 MB prepared panel. Step 10 then spends ten
hours turning part of that into 1.1 GB of phased BCFs. Both outputs are the
same for everyone, so both can be served as static files.

## Are you allowed to redistribute them?

Yes, with one condition that travels with the data.

The genotypes are HGDP + 1000 Genomes as harmonised and released by gnomAD.
[gnomAD's terms](https://gnomad.broadinstitute.org/policies) put the primary
data under the **Creative Commons Zero Public Domain Dedication**: "you can use
it for any purpose without legally having to give attribution." HGDP and 1000
Genomes are themselves open-access, with no access committee and no data use
agreement.

Two things still apply:

1. **"All users of gnomAD data agree to not attempt to reidentify
   participants."** This is a condition of use, not a licence term you can
   waive by relicensing. These archives hold individual-level genotypes of real
   people who consented to population-genetics research — not allele
   frequencies — so the condition applies to every copy you make and every copy
   your users make. `fetch_prebuilt.sh` prints it before it downloads anything.
2. **Attribution is requested even though CC0 does not require it.** Cite gnomAD
   (Koenig et al. 2024) and the original HGDP and 1000 Genomes papers.

What you must *not* publish is anything derived from your own genome: results,
reports, or the calls files under `results/`. Those are yours. The panels are
public data.

## Doing it

```bash
bash scripts/package_panels.sh
```

Writes `dist/`: one `.tar.zst` per chromosome, the prepared global panel, a
shared `sample_map.tsv`, a `MANIFEST.sha256`, and a `PANELS.md` carrying the
provenance and terms. Per-chromosome archives mean an interrupted download
resumes cheaply and no single file is awkwardly large — the biggest phased
chromosome is 94 MB.

Then upload `dist/` and tell people the URL:

```bash
bash scripts/fetch_prebuilt.sh -u https://where/you/put/it
```

That verifies every archive against the manifest before unpacking it. An
archive whose checksum does not match is reported and left uninstalled rather
than silently used — which matters, because a corrupted phased panel would not
crash, it would produce confidently wrong ancestry.

## The published panels

Panels built from this repository are attached to the
[`panels-v1`](https://github.com/shaybehesht/my-genome-pipeline/releases/tag/panels-v1)
release:

```bash
bash scripts/fetch_prebuilt.sh -u https://github.com/shaybehesht/my-genome-pipeline/releases/download/panels-v1
```

**Release assets follow the repository's visibility.** While the repository is
private, anonymous `curl` gets a 404 and `fetch_prebuilt.sh` fails for everyone
but you — the assets are uploaded and correct, but unreachable. They become
publicly downloadable the moment the repository is public, with no change to
the release or the URL. Nothing needs re-uploading.

If you would rather keep the repository private and still publish the panels,
put them on Zenodo instead: it is independent of the repository's visibility.

## Where to put it

| Host | Limit | DOI | Cost | Notes |
|---|---|---|---|---|
| **Zenodo** | 50 GB per record | yes | free | Run by CERN, intended to be permanent, versioned. Best fit: the DOI makes the panel citable, which matters if anyone publishes using it. |
| **Hugging Face Hub** | effectively none for datasets | no | free | Fast CDN, git-lfs, good if downloads get heavy. |
| **GitHub Releases** | 2 GB per file | no | free | Simplest — attach `dist/` to a release on this repo. Every archive is well under the limit. No DOI, and GitHub may throttle sustained heavy traffic. |
| S3 / Cloudflare R2 | none | no | egress | Only worth it at scale. R2 has no egress fee, S3 does. |

**Recommendation: Zenodo**, with GitHub Releases as the zero-effort fallback.
Zenodo gives a DOI and a stable landing page, and 1.2 GB is well inside a free
record.

## Keeping it honest

Whatever you publish, `PANELS.md` records which panel build it came from — the
`panel_info.tsv` provenance block names the source URL, the genome build, the
filters, and the plink2 version. Anyone can rebuild the same panel from
`scripts/02_prepare_reference.sh` and `scripts/10_prepare_local_ref.sh` and
compare. That is the point of publishing the manifest alongside the archives:
a prebuilt panel should be a convenience, never something a user has to take on
trust.

If you rebuild the panels with different filters, publish them as a new version
rather than overwriting — results from two differently-filtered panels are not
comparable, and someone will have cited the old one.
