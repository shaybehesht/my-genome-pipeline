![Genome ancestry analysis. No need for your data to leave your device.](docs/banner.svg)

# my-genome-pipeline

[![tests](https://github.com/shaybehesht/my-genome-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/shaybehesht/my-genome-pipeline/actions/workflows/tests.yml)

Explore your own whole-genome VCF and estimate your genetic ancestry, entirely
on your own computer. Your genome is never uploaded anywhere; the only network
traffic is downloading public reference panels and software.

> [!IMPORTANT]
> **For research and education only.** This is not a medical or diagnostic tool,
> has not been peer reviewed, and must not be used for health, legal or
> identity decisions. Ancestry percentages are statistical similarity to the
> people in a reference panel. If your population is missing from the panel,
> your ancestry is reported under its neighbours' names. Read
> [what has and has not been validated](docs/VALIDATION.md) before trusting a
> number.

![The report's global ancestry page for a made-up genome: a map of West Eurasia with estimated shares, beside a list reading Middle East 45.0%, Europe 33.6%, Central and South Asia 21.2%](docs/demo_report.jpg)

*A report for a made-up person, built by `tests/make_demo_genome.py` to be 50%
Middle Eastern, 30% European and 20% South Asian. No real person's results are
shown.*

## Install

On an Apple Silicon Mac or Linux (WSL on Windows), with
[conda](https://conda-forge.org/download/):

```bash
git clone https://github.com/shaybehesht/my-genome-pipeline.git
cd my-genome-pipeline
conda env create -f environment.yml && conda activate genome-pipeline
bash scripts/08_qpadm.sh -I        # one R package, about a minute
bash scripts/fetch_prebuilt.sh -u https://github.com/shaybehesht/my-genome-pipeline/releases/download/panels-v1
```

Then run it on your genome:

```bash
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name"
```

`bash tests/run_tests.sh` checks the setup on made-up data first, and adding
`-d` to `run_all.sh` shows the plan without running it. Exact pinned versions
are in [envs/](envs/README.md); Intel Macs, updating and leaving steps out are
in [docs/INSTALL.md](docs/INSTALL.md).

## How it works

![The twelve steps, in three layers: global, local and ancient ancestry, all ending in one HTML report](docs/pipeline.svg)

### Where to find things

This README is long because it documents every step. You do not need to read
it in order — most people need only the first two rows.

| If you want to | Go to |
|---|---|
| **Just run it** | [Install](#install), then [One command](#one-command) |
| **Know how long it takes** | [How long it takes](#how-long-it-takes) |
| **Skip the slow build** | [Skipping the slow part](#skipping-the-slow-part) |
| **Know which dataset does what** | [docs/DATASETS.md](docs/DATASETS.md) — a table per step |
| **See where a population came from** | [docs/POPULATIONS.md](docs/POPULATIONS.md) — every population, count and source paper |
| **Understand one step in depth** | the per-step sections below, Step 1 onward |
| **Know how far to trust it** | [docs/VALIDATION.md](docs/VALIDATION.md) — what was measured, and what was not |
| **Know what it cannot tell you** | [What none of this can tell you](docs/DATASETS.md#what-none-of-this-can-tell-you) |
| **Host your own panels** | [docs/HOSTING.md](docs/HOSTING.md) |
| **Check the sources** | [Methods and references](#methods-and-references) |

## One command

[Install](#install) first, then this is the whole thing:

```bash
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name"
```

That writes one standalone HTML file. Open it in any browser; it needs no
server and makes no network requests.

On its own it runs the **global** profile, which gives you global ancestry
with PCA and a world map, country and population fits, local ancestry painted
along all 22 chromosomes, your Neanderthal share, and the maps — steps 1, 2,
3, 7, 9, 10, 11 and 12.

It does **not** give you the regional zoom, the ancient source populations or
qpAdm. Those are steps 4, 5 and 8, and they need a profile, because which
ancient populations are worth fitting depends on where you are from:

```bash
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" -p iran
```

It picks up where it left off, so you can stop it and run it again. The first
run is long — see [How long it takes](#how-long-it-takes).

**It reuses only what is provably yours.** Each finished step records the
SHA-256 of your VCF, the sample ID, the profile and the reference panel. If any
of them differs, that step runs again, and the plan says why. A results folder
that belongs to another genome is refused: give the second person their own
with `-n NAME`.

| Option | What it does |
|---|---|
| `-n NAME` | Folder under `results/`, one per person (default: the VCF's file name) |
| `-s ID` | Which sample, if the VCF holds several |
| `-x "10 11"` | Leave steps out, of the run and of the report |
| `-F` | Start again: deletes this person's results and intermediate files first |
| `-R` | Rebuild the shared reference panels too (hours) |

Reports are named `reports/Your_Name_PROFILE_ID.html`. An earlier report is set
aside with its date, never overwritten.

### Choose a profile

Everyone gets global and local ancestry, plus Neanderthal. A profile adds the
regional zoom (step 4), the ancient source populations (step 5) and qpAdm
(step 8) — the three places where the wrong region is worse than none, which
is why there is no default for them.

```bash
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name"             # global, the default
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" -p iran     # all 12 steps
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" -p europe   # all 12 steps
```

With a profile, steps 3 and 7 run twice: once against the global panel and
once against the regional one, listed in the plan as 4b and 7b.

| Profile | Steps it runs | Adds |
|---|---|---|
| `global` | 1, 2, 3, 7, 9, 10, 11, 12 | nothing region-specific |
| `iran` | **all twelve** | West Asian regional panel + West Asian ancient models |
| `europe` | **all twelve** | European regional panel + European ancient models |

#### What each profile can compare you against

These are the groups your genome is fitted to in step 4, and the labels your
regional percentages come back with. Both panels keep a thin global layer so
ancestry from outside the region still shows up rather than being forced into
the nearest local group.

**`-p iran`** — 153 populations, 2,945 individuals:

| Region | Populations | Individuals | For example |
|---|---|---|---|
| South_Asia | 52 | 980 | ITU, STU, BEB |
| Europe | 6 | 344 | Russian, French, Italian_North |
| Levant | 12 | 306 | Druze, Palestinian, BedouinA |
| Caucasus | 24 | 267 | Adygei, Georgian, Ossetian |
| East_Asia | 2 | 213 | Han, Japanese |
| Central_Asia | 12 | 209 | Kazakh, Uzbek, Tajik |
| North_Africa | 12 | 135 | Mozabite, Egyptian, Moroccan |
| Arabia | 9 | 122 | Yemeni_Highlands, Yemeni_Northwest, Yemeni_Desert |
| Iran | 8 | 96 | Iranian_Zoroastrian, Iranian_Non_Zoroastrian, Iranian_Lorestan |
| Africa | 3 | 82 | Yoruba, Mbuti, Somali |
| Anatolia | 7 | 79 | Turkish, Turkish_Trabzon, Jew_Turkish |
| Oceania | 1 | 46 | Papuan |
| Americas | 1 | 27 | Karitiana |
| Mesopotamia | 2 | 23 | Assyrian, Jew_Iraqi |
| Kurdish_Yazidi | 2 | 16 | Ezid, Kurd |

**`-p europe`** — 51 populations, 1,465 individuals:

| Region | Populations | Individuals | For example |
|---|---|---|---|
| Iberia | 3 | 292 | Spanish, Basque, Spanish_North |
| Eastern_Europe | 9 | 191 | Russian, Mordovian, Chuvash |
| Italy | 6 | 176 | Italian_North, Sardinian, Italian_South |
| Levant | 3 | 174 | Druze, Palestinian, Lebanese |
| North_Africa | 5 | 93 | Mozabite, Egyptian, Moroccan |
| Western_Europe | 1 | 91 | French |
| Arabia | 2 | 90 | BedouinA, BedouinB |
| Caucasus | 3 | 87 | Adygei, Georgian, Armenian |
| Balkans | 6 | 62 | Greek, Bulgarian, Romanian |
| British_Isles | 3 | 59 | Orcadian, English, Scottish |
| Anatolia | 1 | 48 | Turkish |
| Baltic_Finnic | 3 | 39 | Finnish, Estonian, Lithuanian |
| Central_Europe | 3 | 34 | Hungarian, Czech, Polish |
| Scandinavia | 3 | 29 | Icelandic, Norwegian, Saami |

The two tables count everyone the AADR has. The panel you build is smaller: it
keeps one copy of each person, at most 40 people per population and at least
4, which leaves 1,866 people in 124 populations for `iran` and 859 in 49 for
`europe`.

**Which source each population comes from** — every one of these, with how
many individuals carry it and the paper that first published the data — is in
[docs/POPULATIONS.md](docs/POPULATIONS.md).

There is no **present-day** Irish group in the AADR, so in the regional zoom
Irish ancestry lands in British_Isles as Orcadian (30 individuals), English
(22) or Scottish (7). It does have 104 ancient individuals from Ireland, and
`-p europe` uses the 77 best of them as qpAdm sources: Neolithic farmers (40),
Bronze Age (3) and early medieval (34). A fit there means north-west European,
not Irish: British genomes fit too. See [Irish ancestry, present-day vs ancient](docs/POPULATIONS.md#irish-ancestry-present-day-vs-ancient).

#### The ancient sources qpAdm tests (step 8)

| Profile | Sources it can mix | Outgroups |
|---|---|---|
| `iran` | Iran_N, Anatolia_N, Steppe, Levant_N, CHG, EHG, East_Asian | Mbuti, Papuan, Han, Atayal, Karitiana, Chukchi, Kostenki_UP, Loschbour |
| `europe` | WHG, Anatolia_N, Steppe, EHG, CHG, Levant_N, Ireland_Neolithic, Ireland_BA, Ireland_Medieval | Mbuti, Papuan, Han, Atayal, Karitiana, Chukchi, Kostenki_UP, Iran_N |

qpAdm is the one step that can say *no*: a model with p < 0.05 is rejected
rather than reported as your ancestry.

#### If neither profile fits you

There are only these two, so someone from East Asia, sub-Saharan Africa, South
Asia or the Americas gets the global profile and no regional zoom. The global
layer still covers you — the panel has 74 populations worldwide — but there is
no fine-grained local set.

Writing one is a tab-separated file and a three-line config; copy
`resources/regions/iran_focus.tsv` and `resources/profiles/iran.conf` and
change the population lists. The format is documented under
[Region files](#region-files), and `docs/DATASETS.md` lists every AADR
population you can draw on. Pull requests adding a region are welcome.

Two people from different parts of the world can share one checkout: the heavy
reference panels are built once and reused, so the second person finishes in
about an hour.

Add `-d` to see the plan without running anything. `docs/DATASETS.md` lists
every database used and exactly how its populations are grouped — worth reading
before you trust a percentage.

### Skipping the slow part

Steps 2 and 10 build reference panels that are **identical for every user** —
a 29 GB download and about ten hours of phasing, for 1.2 GB of output. Prebuilt
ones are published as a release:

```bash
bash scripts/fetch_prebuilt.sh -u https://github.com/shaybehesht/my-genome-pipeline/releases/download/panels-v1
```

That is ~1.2 GB instead of 29 GB and minutes instead of thirteen hours. Every
archive is checksum-verified before use.

**Exactly two panels are prebuilt:**

| Archive | Size | Replaces | Used by |
|---|---|---|---|
| `hgdp1kgp_prepared` | 52 MB | step 2's 29 GB download | steps 3, 7 |
| `local_ancestry_chr1-22` + `common` | 1.07 GB | step 10's ~10 h phasing | step 11 |

Take one or the other with `-w global` or `-w local`; the default is both.

**Everything AADR-derived is still built locally**, because which populations
you need depends on your profile: the regional panel (step 4), the ancient
source panels (step 5), the qpAdm panel (step 8) and the archaic panel
(step 9). Each fetches its own AADR data — around 50 MB of shared metadata
plus its own extract, so even `-p global` downloads roughly 130 MB for the
Neanderthal step. That is included in the timings above.

To publish your own panels, see [docs/HOSTING.md](docs/HOSTING.md) —
redistribution is allowed, because gnomAD releases the genotypes under CC0,
with the condition that users do not attempt to reidentify participants.

### How long it takes

Measured on a 2026 MacBook Pro (Apple Silicon, 24 GB), not estimated.

**With prebuilt panels — the normal route:**

| | Time |
|---|---|
| Install the conda environments | ~10 min |
| `fetch_prebuilt.sh` (1.2 GB) | 5–30 min, depending on your connection |
| Steps 1, 3, 7 — explore, global ancestry, countries | ~10 min |
| Step 9 — Neanderthal | ~15 min |
| Step 11 — local ancestry, all 22 chromosomes | **~1 h** |
| Step 12 and the report | seconds |
| **Total, `-p global`** | **under 2 hours** |

Add `-p iran` or `-p europe` and the regional panel (step 4, a ~400 MB
download) plus steps 5 and 8 bring it to roughly **3 hours**. The regional
panels are not prebuilt, because which one you need depends on your profile.

**Building the panels yourself** instead adds a 29 GB download and about ten
hours of phasing, once. If you go that way, run it overnight, plugged in, and
stop the machine sleeping:

```bash
caffeinate -s nohup bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" &
```

Every panel is reused afterwards, so a second person on the same machine
finishes in about an hour either way.

## The steps, if you want them one at a time

`run_all.sh` just calls these in order, so you only need this table if you
want to run one on its own or understand what a step costs. For which dataset
each step reads and what you lose by skipping it, see
[docs/DATASETS.md](docs/DATASETS.md#step-by-step-what-each-step-uses-and-what-it-gives-you).

| Step | Script | What it does | Time |
|------|--------|--------------|------|
| 1 | `scripts/01_explore_vcf.sh` | Checks the file and summarises your variants (build, caller, counts, Ts/Tv, het/hom, depth, allele balance, chromosomal sex check) | ~1 min |
| 2 | `scripts/02_prepare_reference.sh` | One-time download and preparation of the reference panel (HGDP + 1000 Genomes, ~4,100 genomes) | 1-2 h, mostly download |
| 3 | `scripts/03_ancestry.sh` | PCA, most similar reference group, nearest populations, zoomed PCA, ancestry proportions with confidence intervals, figures and an HTML report | ~5 min |
| 4 | `scripts/04_prepare_regional.sh` | Optional: builds a panel focused on one region, with populations named at country and province level | ~20 min, ~400 MB download |
| 5 | `scripts/05_deep_ancestry.sh` | Optional: models your genome as a mixture of ancient populations (Neolithic farmers, steppe herders and so on) | ~20 min |
| 6 | `scripts/06_report.sh` | Puts steps 3, 4 and 5 on one page: percentage bars, a map of the reference populations, and every PCA figure | seconds |
| 7 | `scripts/07_countries.sh` | Optional: the same panel grouped by country, and by single population, instead of by continent | under a minute |
| 8 | `scripts/08_qpadm.sh` | Optional: qpAdm — tests whether an ancient model *fits*, and rejects the ones that do not | 10–20 min |
| 9 | `scripts/09_archaic.sh` | Optional: Neanderthal ancestry by f4 ratio, next to published anchors | 10–20 min |
| 10 | `scripts/10_prepare_local_ref.sh` | Optional: builds and phases the reference local ancestry needs. Touches none of your data | 10–15 min per chromosome |
| 11 | `scripts/11_local_ancestry.sh` | Optional: RFMix — which ancestry each stretch of each chromosome came from, and how long the blocks are | ~1 h for all 22 |
| — | `scripts/fetch_prebuilt.sh` | Downloads prebuilt panels instead of building them: ~1.2 GB in place of steps 2 and 10 | minutes |
| — | `scripts/package_panels.sh` | Packages your built panels for hosting, with checksums and provenance | ~10 min |
| 12 | `scripts/12_maps.sh` | Draws the three layers on maps: ancient ancestry as shared-ancestry links, global and local as positions | seconds |
| — | `scripts/build_ancestry_report.py` | Reads whatever steps 1–11 wrote and builds the single standalone HTML report. An analysis that was not run says "Analysis pending"; nothing is ever filled in | seconds |

Contents: [Input](#what-input-it-accepts) · [Install](#install) ·
[Step 1](#step-1-explore-your-vcf) ·
[Step 2](#step-2-prepare-the-reference-panel-once) ·
[Step 3](#step-3-ancestry) · [Testing](#testing) ·
[Troubleshooting](#troubleshooting) · [Methods and references](#methods-and-references) ·
[Privacy](#privacy) · [License](#license)

## What input it accepts

- **A single-sample VCF from short-read whole-genome sequencing** (for example
  a 30x genome from a consumer sequencing service), as `.vcf.gz`, `.vcf` or
  `.bcf`. Plain gzip is fine; step 1 makes a bgzipped copy if needed.
- **Genome build GRCh38 (hg38).** Step 1 works on any build and tells you which
  one you have. Steps 2-3 need GRCh38; convert a GRCh37 VCF first (see
  [Troubleshooting](#troubleshooting)).
- `chr1` or `1` chromosome names both work.
- A multi-sample VCF works: pick the sample with `-s`.
- **Not supported for ancestry: genotyping-array data** (23andMe, AncestryDNA
  and similar). Step 3 assumes that a reference site missing from your VCF
  means "same as the reference genome", which is true for WGS but not for
  arrays, where a missing site was simply not measured.
- **gVCFs** work, but their reference blocks are not used: they are treated
  like a regular VCF.

## Step 1: explore your VCF

```bash
bash scripts/01_explore_vcf.sh -i /path/to/my_genome.vcf.gz
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-i FILE` | Your VCF (`.vcf`, `.vcf.gz` or `.bcf`) | required |
| `-n NAME` | Name for the output folder | file name without `.vcf.gz` |
| `-s ID` | Sample to use if the file has several | the first sample |
| `-o DIR` | Output folder | `results/NAME/01_explore` |
| `-t N` | Threads | 4 |

Your VCF is only read. If it has no index, an index (`.tbi`) is written next
to it, because step 3 benefits from it.

### How to read the report

Rough expectations for a 30x short-read genome on GRCh38. Values outside them
are not necessarily wrong, but are worth understanding.

| Metric | Typical | What it tells you |
|--------|---------|-------------------|
| Genome build | GRCh38 | Read from the chr1 length in the header. Steps 2-3 need GRCh38. |
| gVCF | no | A gVCF also lists reference stretches. |
| SNVs | 3.5-5.5 million | Higher with African ancestry. Far fewer suggests a filtered or exome-only file. |
| Indels | 0.5-1.1 million | Depends a lot on the caller. |
| Ts/Tv (PASS autosomal SNVs) | 1.9-2.1 | Transitions vs transversions. Much lower (< 1.8) suggests many false calls. Exomes are ~2.8-3.3. |
| Het/hom-alt ratio | 1.4-2.1 | Higher with African ancestry. Lower values occur when parents are related (long runs of homozygosity). |
| Median depth | close to the sequencing depth | From `FORMAT/DP` at PASS SNVs. |
| Sites with depth < 10, GQ < 20 | a few % | Low-confidence calls. |
| Median alt-read fraction at hets | ~0.50 | From `FORMAT/AD`. A broad excess of hets near 0.1-0.3 can mean sample contamination or mosaicism. |
| chrX non-PAR het fraction | XY: < 0.2; XX: > 0.4 | A consistency check on the file, not a statement about anyone's identity. |
| chrY calls | — | Split into het / hom-alt. Heterozygous chrY calls cannot come from a single Y chromosome; in a genome with two X chromosomes they usually come from X reads mapping to near-identical Y sequence. |

### Output files

| File | Contents |
|------|----------|
| `summary.txt` | The printed report |
| `summary.tsv` | The same numbers as `key<TAB>value` |
| `per_chromosome.tsv` | Records and non-reference genotypes per chromosome |
| `filters.tsv` | Count of each FILTER value |
| `genotypes_raw.tsv` | Count of each GT string (`0/1`, `1/1`, `0\|1`, ...) |
| `depth_hist.tsv`, `gq_hist.tsv` | Depth and GQ histograms (PASS autosomal SNVs) |
| `allele_balance_hist.tsv` | Alt-read fraction at heterozygous SNVs |
| `header.txt`, `caller_lines.txt` | Full header; lines naming the caller and reference |
| `bcftools_stats.txt` | Full `bcftools stats` report |

## Step 2: prepare the reference panel (once)

```bash
bash scripts/02_prepare_reference.sh
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-p PANEL` | `hgdp1kgp` (~4,100 genomes, ~80 populations, 15 GB) or `1kgp` (1000 Genomes only, 26 populations, 6.9 GB) | `hgdp1kgp` |
| `-d DIR` | Where to keep the reference | `reference/` in the repo |
| `-a FILE` | Use an archive you already downloaded | download it |
| `-t N` | plink2 threads | 4 |
| `-m MB` | plink2 memory limit | plink2 decides |
| `-f MAF` | Minimum minor-allele frequency | 0.05 |
| `-g COL`, `-c COL` | Group / population column names in the panel's `.psam` | detected |

**Which panel?** Use `hgdp1kgp` unless disk space or bandwidth is tight. It is
the harmonized HGDP + 1000 Genomes callset from gnomAD v3.1 (Koenig et al.
2024), as packaged by the PGS Catalog Calculator. It covers Africa, Europe,
East Asia, Central/South Asia, the Middle East, Oceania and the Americas.
1000 Genomes alone has no Middle Eastern, Central Asian or Oceanian
populations and no unadmixed Native American samples, so people with those
ancestries are poorly described by it.

**What it does:**
1. Downloads the archive and checks its MD5. If the download stops, run the
   same command again: it resumes.
2. Extracts only the GRCh38 files.
3. Keeps **unrelated** samples (the panel's KING relatedness list) and
   **autosomal biallelic SNVs** with MAF ≥ 5% and < 10% missing calls. It also
   **removes long-range LD regions** (MHC, chr8 inversion, etc.; see
   `resources/`) and **LD-prunes** to r² < 0.05 (`--indep-pairwise 1000 50 0.05`).
   These follow the PGS Catalog Calculator's defaults. No Hardy-Weinberg
   filter is applied: across a structured panel it would remove exactly the
   SNPs that differ most between populations.
4. Writes `reference/PANEL/prepared/`: `ref.bed/.bim/.fam`, `labels.tsv`
   (sample, group, population) and `panel_info.tsv`.

**Disk:** about 2.5x the download while preparing. Afterwards only
`prepared/` (a few hundred MB) is needed. The script prints which folders you
can delete.

## Step 3: ancestry

```bash
bash scripts/03_ancestry.sh -i /path/to/my_genome.vcf.gz
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-i FILE` | Your GRCh38 VCF | required |
| `-n NAME` | Name for the output folder | file name without `.vcf.gz` |
| `-s ID` | Sample, if the VCF has several | the first sample |
| `-r DIR` | Prepared reference from step 2 | `reference/hgdp1kgp/prepared`, else `reference/1kgp/prepared` |
| `-o DIR` | Output folder | `results/NAME/03_ancestry` |
| `-b N` | Bootstrap replicates for the proportion intervals | 100 |
| `-x POPS` | Comma-separated populations to leave out of the proportion source groups | `ASW,ACB,MXL,PUR,CLM,PEL,Hazara,Uygur,Uyghur` |

### What it does

1. **Genotype matching.** Reads your genotypes at the panel's SNPs. A site
   absent from your VCF is taken as homozygous reference. A site that is
   present but not PASS (the site's `FILTER` or your own genotype's `FT`), not
   called, has a different REF base, or carries an
   allele the panel does not have is treated as missing. All records at a site
   are read together, so their order does not matter. `site_matching.tsv` shows
   the counts. **If under 10% of sites are found, a whole chromosome is missing,
   or you carry far fewer or more variants than anyone in the panel, it stops
   with an error and reports no percentages.**
2. **Global PCA** of the reference plus your genome. Your genome is part of
   the decomposition rather than projected onto it afterwards, which avoids
   the known shrinkage of projected samples towards the centre.
3. **Most similar reference group**: a random forest trained on the reference
   PCs (as gnomAD does) gives a probability for each group. A group is
   assigned only at probability ≥ 0.75.
4. **Nearest reference populations** and the 25 nearest reference individuals
   in PC space.
5. **Ancestry proportions**: the ADMIXTURE model with each reference group's
   allele frequencies held fixed (as in ADMIXTURE's projection mode and
   fastNGSadmix), solved by accelerated EM. 95% intervals come from a block
   bootstrap over 5 Mb windows. Recently admixed reference populations
   (African American, Caribbean and admixed American 1000 Genomes samples;
   Hazara and Uygur) stay in the PCA but are left out of the source groups.
6. **Zoomed PCA** using only the group(s) contributing ≥ 15% of your ancestry,
   to show finer structure.

### Output files

| File | Contents |
|------|----------|
| `report.html` | Everything below in one page, with figures |
| `summary.txt` | Plain-text summary (also printed) |
| `fig_proportions.png` | Ancestry proportions with intervals |
| `fig_pca_global.png` | PC1-PC6 with group labels; you are the orange star |
| `fig_pca_groups.png` | One small panel per reference group |
| `fig_pca_zoom.png` | Zoomed PCA, nearest three populations in blue |
| `ancestry_proportions.tsv`, `proportion_sources.tsv` | Proportions; which groups and populations were used as sources |
| `group_probabilities.tsv` | Random-forest probabilities |
| `nearest_populations.tsv`, `zoom_nearest_populations.tsv`, `nearest_individuals.tsv` | Distances in PC space |
| `pca_global.tsv`, `pca_zoom.tsv`, `*_variance.tsv` | PC coordinates for every sample and you; variance explained |
| `site_matching.tsv`, `results.json` | Matching counts; all key numbers |

### How to read the results

- These are measures of **genetic similarity to reference groups**, not
  identity, ethnicity or nationality. This is the framing the US National
  Academies recommend (2023).
- **Proportions depend on the panel.** A population that is not in the panel
  shows up as a mix of its nearest groups. Closely related groups (for example
  Europe, the Middle East and Central/South Asia) share much of their history,
  so the split between them is less certain. A component whose 95% interval
  reaches 0% may be noise.
- **Group probabilities** are most informative for unadmixed genomes. With
  mixed ancestry no group may pass 0.75; the proportions are then the better
  summary.
- **The zoomed PCA and nearest populations** show finer structure, but only
  among the populations sampled in the panel.

## Step 4: a finer regional panel (optional)

Step 2's panel covers the world at roughly continental resolution: about 80
populations, none of them from large parts of West and Central Asia. Step 4
builds a second, regional panel from the
[Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) (AADR), which
carries present-day people from hundreds of named populations genotyped on the
Human Origins array. Run step 3 against it for a fine-scale view, and keep
step 2's panel for the global one. They answer different questions and neither
replaces the other.

```bash
bash scripts/04_prepare_regional.sh -r iran_focus -d reference/aadr_iran
bash scripts/03_ancestry.sh -i /path/to/my_genome.vcf.gz \
  -r reference/aadr_iran/prepared -o results/my_genome/04_regional
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-r REGION` | A file in `resources/regions/` (without `.tsv`), or a path to your own | `iran_focus` |
| `-d DIR` | Where to build the panel | `reference/aadr_REGION` |
| `-G FILE` | Use an AADR `.geno` file you already downloaded | fetch what is needed over HTTP |
| `-f MAF` | Minimum minor-allele frequency | 0.01 |
| `-p R2` | LD pruning r² threshold | 0.1 |
| `-N N` | Drop populations with fewer than N individuals | 4 |
| `-M N` | Keep at most N individuals per population (0 = all) | 40 |
| `-k` | Keep related individuals | removed (KING ≥ 0.0884) |
| `-t N`, `-m MB` | plink2 threads and memory | 4, 8000 |

### Why it only downloads a few hundred MB

The AADR genotype file is 4 GB because it holds about 27,600 individuals, most
of them ancient. The v66-style "patch" file stores one individual per record
(its magic string is `TGENO`), so step 4 reads only the records of the people
your region file selects, using HTTP range requests. A regional panel of about
1,900 people costs roughly 400 MB instead of 4 GB. Pass `-G` if you would
rather download the whole file once and reuse it.

### Region files

A region file decides who is in the panel and how they are labelled. It is a
tab-separated file, one rule per line, first match wins:

```
# match      value       region     label               locality
locality     Iranian     Iran       Iranian_Mazandaran  Mazandaran
group        Iranian_Bandari  Iran  -                   -
country      Turkey      Anatolia   -                   -
```

- `match` is `group` (AADR's "Group ID"), `country` (its "Political Entity")
  or `locality` (a group whose "Locality" field contains a given substring).
- `region` is the bucket used for the ancestry proportions.
- `label` is the population name to report, or `-` to keep the AADR group name.
- Anyone matching no rule is left out, so the panel stays regional.

`resources/regions/iran_focus.tsv` ships with the repo: Iran at province level
where AADR records it, then the Caucasus, Anatolia, Mesopotamia, the Levant,
Arabia, North Africa, Central Asia and South Asia, plus a few distant anchors.
Copy it and edit for another region; `--dry-run` on `scripts/lib/aadr_build.py`
reports the selection without downloading any genotypes.

### What step 4 does to the data

1. Downloads the AADR Human Origins `.anno`, `.ind` and `.snp` files (about
   53 MB) and checks them against the release's own MD5 list.
2. Keeps present-day individuals only (`Date mean in BP` of 0) that pass the
   AADR curators' quality assessment.
3. Drops the groups those curators flagged as outliers or rejects (names ending
   in `-o`, `-oPCA`, `-QCremove`, `_1-1` and similar, or starting with
   `Ignore_`), and the chimp, gorilla and reference-sequence rows.
4. Collapses people who appear twice, once per platform, keeping the Human
   Origins record.
5. Applies the region file, then the `-N` floor and `-M` cap. Capping keeps the
   best-covered individuals, so one large population cannot dominate the PCA.
6. Lifts every SNP from hg19 to GRCh38 with the UCSC chain file, complementing
   the alleles of the few that align to the minus strand, and drops the rest.
7. Writes PLINK files, then runs the same QC as step 2: biallelic SNPs only,
   duplicates and high-LD regions removed, MAF, missingness, a KING relatedness
   filter and LD pruning.

The result is `reference/aadr_REGION/prepared/`, holding `ref.bed/bim/fam`,
`labels.tsv`, `panel_info.tsv` and `selection.tsv` (who was chosen and why).
It has the same shape as step 2's output, so step 3 takes it with `-r`.

### Reading a regional result

**Trust the nearest populations over the percentages.** Neighbouring regions of
Europe are so alike that the percentages spread across them. A British person
from the 1000 Genomes project, run with `-p europe`, came out as 19%
British_Isles, 18% Iberia, 17% Eastern_Europe and 15% Western_Europe, while
the nearest populations were Orcadian, Scottish, Icelandic and English.

- **Proportions over regional buckets** are not continental ancestry. A
  genome from one region usually loads mostly onto that region, and the rest
  tells you which neighbours it leans toward.
- **Nearby populations overlap.** Within a region, groups are often genetically
  very close, so expect a nearest-population list rather than one answer, and
  wide intervals when proportions split between neighbours.
- **A missing population shows up as its neighbours.** AADR covers hundreds of
  populations but not every one, and sample sizes are often 10-40 people. If
  your own population is absent, the result is right at the regional level and
  approximate in its names.
- **`selection.tsv` is the honest record** of which groups, countries and
  localities went into the panel. Read it before trusting a label.

### Bringing your own panel

Some of the best regional datasets are available only on application to a data
access committee. Step 3 takes any folder containing `ref.bed/bim/fam` on
GRCh38 plus a `labels.tsv` with `IID`, `group` and `population` columns, so a
panel you have been granted can be used without going through step 4. Keep such
data outside this repository; `results/` and `reference/` are both ignored by
git, but data you are licensed to use is best stored somewhere of your own
choosing.

## Step 5: deep (ancient) ancestry (optional)

Steps 3 and 4 compare you to people alive today. Step 5 compares you to people
who are not: Neolithic farmers from the Zagros mountains and from Anatolia,
Bronze Age herders from the steppe, hunter-gatherers from the Caucasus, and
later populations from Iran and Central Asia. It needs a panel from step 4,
because it reuses that panel's variants and PCA.

```bash
bash scripts/05_deep_ancestry.sh -i /path/to/my_genome.vcf.gz \
  -r reference/aadr_iran/prepared
```

| Option | Meaning | Default |
|--------|---------|---------|
| `-i FILE` | Your GRCh38 VCF | required |
| `-n NAME` | Name for the output folder | file name without `.vcf.gz` |
| `-s ID` | Sample, if the VCF has several | the first sample |
| `-r DIR` | Present-day panel from step 4 | the only `reference/aadr_*/prepared` found |
| `-S NAME` | Source list: `west_eurasia_full`, `west_eurasia_core`, `europe`, or a path to your own. `run_all.sh -p europe` uses `europe` | `west_eurasia_full` |
| `-d DIR` | Where to build the ancient panel | `reference/aadr_sources_NAME` |
| `-o DIR` | Output folder | `results/NAME/05_deep_ancestry` |
| `-b N` | Bootstrap replicates | 100 |
| `-A N` | Minimum observed alleles per source at a site | 6 |
| `-F` | Rebuild the ancient panel even if one exists | reuse |

### What it does

1. Builds a second panel from the same AADR release, this time of ancient
   individuals, restricted to the variants your step-4 panel already has.
2. Estimates each source population's allele frequencies. Ancient DNA is
   pseudo-haploid: one allele is read per site and most sites are missing, so a
   site is used only when every source has at least `-A` observed alleles. This
   is why the site count drops to roughly a third of the panel.
3. Fits your genotypes as a mixture of those frequencies, with a 5 Mb block
   bootstrap for the intervals.
4. Projects the ancient populations and you onto the present-day PCA.

### Reading the result, and its limits

This is **not qpAdm**. It is a mixture model with no goodness-of-fit test: it
always returns proportions, for any source list, including a nonsensical one.
Two things make the numbers mean less than they look:

- **The sources overlap.** Yamnaya is itself roughly half Caucasus
  hunter-gatherer and half eastern European hunter-gatherer; the farmer groups
  share ancestry with each other. Where sources overlap, the split between them
  is weakly determined and the intervals understate the real uncertainty.
- **The answer moves when the source list moves.** On a genome simulated from
  present-day northern Iranians, `west_eurasia_core` (distal sources only) gave
  Steppe 41%, Iran_Neolithic 19% and East Asian 9.7%; `west_eurasia_full`, which
  adds later Iranian and Central Asian sources, gave Steppe 17.5%,
  Iran_IronAge 15.9% and East Asian 1.8%. Same genome, same code.

The summary and the report therefore print a **model-fit line**: the share
taken by the outgroups. The outgroups are there to soak up ancestry the real
sources cannot explain, so unless you expect East Asian or African ancestry, a
large outgroup share means the sources that matter for you are missing and the
other percentages are distorted to compensate. Under 5% is what a usable fit
looks like.

To try a different model, edit a copy of `resources/sources/*.tsv` and pass it
with `-S`, or re-run just the analysis against an existing panel with a subset
of its sources:

```bash
python3 scripts/lib/deep_ancestry.py \
  --ref reference/aadr_iran/prepared \
  --sources reference/aadr_sources_west_eurasia_full/prepared \
  --calls results/my_genome/05_deep_ancestry/work/calls.tsv \
  --out /tmp/try_another_model \
  --use-sources Iran_Neolithic,Anatolia_Neolithic,Steppe_Yamnaya,East_Asia_Han
```

### Output files

| File | Contents |
|------|----------|
| `report.html` | Figures and the proportions in one page |
| `summary.txt` | The proportions, the model-fit line, and how to read them |
| `deep_proportions.tsv` | source, category, proportion, 95% interval, se, sites |
| `nearest_sources.tsv` | Ancient sources ranked by distance from you in PC space |
| `pca_deep.tsv`, `pca_deep_variance.tsv` | Coordinates and variance explained |
| `site_matching.tsv` | How many sites were called, absent or missing |
| `results.json` | Everything above, machine-readable |

## Step 6: one page with everything

```bash
bash scripts/06_report.sh -n my_genome
```

It reads whichever of the three result folders exist and writes
`results/NAME/ancestry_report.html`: the closest reference population with its
town and country, a percentage bar for every group in every layer, the nearest
populations by distance, a map of the reference populations, and every PCA
figure from steps 3 to 5, all inlined so the page is one self-contained file.

| Option | Meaning | Default |
|--------|---------|---------|
| `-n NAME` | Look under `results/NAME/` and write the page there | — |
| `-g DIR` | Global results from step 3 | `results/NAME/03_ancestry` |
| `-r DIR` | Regional results from step 4 | `results/NAME/04_regional` |
| `-d DIR` | Deep results from step 5 | `results/NAME/05_deep_ancestry` |
| `-p DIR` | Panel folder with `selection.tsv`, for the map (repeatable) | every `reference/aadr_*/prepared` |
| `-s ID` | Sample name to show on the page | `NAME` |
| `-o FILE` | Output file | `results/NAME/ancestry_report.html` |

Any folder that is missing is simply left out, so the page works after step 3
alone.

**About the map.** Pins sit where the reference people were sampled or
excavated — they are not where your ancestors lived, and the page says so. A
pin's size is the share estimated for that population's whole region, so every
population in a region is sized alike; orange marks your closest individual
matches. Town and country come from the AADR record, so a population whose
record has no locality is labelled by country alone. Nothing is invented. The
map only appears if at least one panel folder has a `selection.tsv`, which
step 4 writes; the global HGDP+1000 Genomes panel from step 2 carries no
coordinates.

## Step 7: by country, and by population (optional)

Step 3 answers at continental resolution: AFR, AMR, CSA, EAS, EUR, MID. That is
a true answer and a frustrating one if you already know roughly where you are
from. Step 7 asks the same question of the same panel with the reference people
grouped two other ways: by the country they were sampled in, and one population
at a time.

```bash
bash scripts/07_countries.sh -n my_genome
```

It reuses the genotypes step 3 or 4 already read, so it does not touch your VCF
and finishes in well under a minute. Pass `-i YOUR.vcf.gz` if no earlier step
has run yet.

| Option | Meaning | Default |
|--------|---------|---------|
| `-n NAME` | Results folder under `results/` | — |
| `-r DIR` | Prepared panel | `reference/hgdp1kgp/prepared` |
| `-c FILE` | Calls file from step 3 or 4 | found under `results/NAME/` |
| `-i FILE` | Your VCF, if no calls file exists yet | — |
| `-C FILE` | population to country map | picked from `resources/countries/` |
| `-o DIR` | Output folder | `results/NAME/07_countries` |
| `-b N` | Bootstrap replicates | 100 |
| `-M N` | Minimum reference samples per source | 8 |

Run it against the regional panel too, where the countries are the ones that
matter for a West Asian genome:

```bash
bash scripts/07_countries.sh -n my_genome -r reference/aadr_iran/prepared \
  -c results/my_genome/04_regional/work/calls_at_reference_sites.tsv \
  -o results/my_genome/07_countries_regional
```

### Where the countries come from

For the global panel, `resources/countries/hgdp1kgp.tsv` maps each of the 73
populations to the country its samples were collected in. It is a plain TSV you
can edit, and the file records why each row is what it is. Three decisions in it
are worth knowing about:

- **Recently admixed populations are excluded as sources** (ACB, ASW, MXL, CLM,
  PEL, PUR, Hazara, Uygur). They are themselves mixtures, so using them as
  sources double-counts ancestry.
- **Two countries are split.** "Russia" would otherwise merge Adygei from the
  northwest Caucasus with Yakut from Siberia, and "China" would merge Han with
  Uyghur. Those pairs are nothing like each other, and a single percentage
  covering both would mean nothing. They appear as `Russia (Caucasus)`,
  `Russia (Siberia)` and `China (Xinjiang)`.
- **CEU has no country.** It is Utah residents of northern and western European
  descent, so it is labelled `Northwest Europe` by the ancestry it represents.

An AADR panel from step 4 needs no mapping file: its `selection.tsv` already
records a country per individual, and step 7 uses that automatically.

To add a panel of your own, write `resources/countries/<panel>.tsv` in the same
four-column format, or pass any file with `-C`.

### Reading the result

`report.html` shows both levels. The country list is the steadier of the two.
The population list is where the detail is, and also where the model is least
sure: neighbouring populations can be nearly identical, and the split between
them moves between runs while their total stays put. A striped bar marks an
estimate whose interval is wide relative to the estimate itself.

**A percentage here is not a percentage of your ancestors.** It is the share of
your genotypes best explained by that group. Where your own population is
missing from the panel, the model rebuilds you out of whichever references are
nearest, and those references take the percentages.

### A note on how it fits

Most source countries sit at exactly zero for any one genome, and EM converges
very slowly when components are pinned to the boundary of the simplex: on the
global panel the fit ran its full 2,000 iterations without settling. Step 7
therefore drops any source under 0.5% and refits, repeating until nothing more
falls out, which makes the problem well posed and the run about twenty times
faster. The dropped sources are listed in the log. The bootstrap runs all
replicates together as one matrix operation rather than one at a time, and
retires each replicate as it converges; this was checked against the
one-at-a-time version and agrees to 8e-10 per proportion.

On a genome simulated entirely from HGDP Druze allele frequencies, step 7
returns Druze 100.0% by population, and Israel 94.7% by country with the rest on
Northwest Europe. The country figure is the less exact of the two there, because
merging Druze, Palestinian and Bedouin into one "Israel" source blurs what was
an exact population match.

## Step 8: qpAdm, which can say no (optional)

Steps 5 and 7 always return an answer. Give them any set of sources and they
will hand back percentages that add to 100, because such percentages exist for
every set of sources, including a wrong one. Neither step can tell you that the
model itself is wrong. Step 5's outgroup share is a rough proxy for that, but
it is a rule of thumb, not a test.

qpAdm tests the model. It compares f4 statistics relating you to a set of
outgroups and returns a p-value for the hypothesis that the sources can produce
your genome. A model with p < 0.05 is **rejected**: no weighting of those
sources reproduces you, and the percentages for that model should not be
quoted. This is the step to reach for when step 5's fit looks marginal.

It needs [ADMIXTOOLS2](https://uqrmaie1.github.io/admixtools/), an R package.
Install it once, into `.rlib/` inside the repo rather than system-wide:

```bash
bash scripts/08_qpadm.sh -I
```

Then:

```bash
bash scripts/08_qpadm.sh -i "/path/to/your.vcf.gz"
```

| Option | Meaning |
|---|---|
| `-I` | Install ADMIXTOOLS2 into `.rlib/` and exit |
| `-i FILE` | Your VCF on GRCh38 |
| `-n NAME` | Output folder name (default: the file name) |
| `-m FILE` | Setup file (default: `resources/qpadm/west_asia.tsv`) |
| `-r DIR` | Panel to reuse or build |
| `-o DIR` | Output directory |
| `-s NAME` | Sample name in the VCF |
| `-M N` | Cap individuals per population (default 40) |
| `-x F` | `maxmiss`: most missingness tolerated per population, 0–1 (default 0) |
| `-b F` | Jackknife block size in Morgans (default 0.05) |
| `-F` | Rebuild the panel |

### Two things this step does differently

**It does not LD-prune.** f-statistics are averages over sites; thinning them
gains nothing and costs the jackknife the data it needs for standard errors. So
step 8 reads the unpruned `raw/` panel — about 579,000 variants, against the
69,584 the other steps use.

**It builds its own panel,** because it needs the outgroups and the sources in
one dataset, and no earlier step has both. Only the few hundred individuals
named in the setup file are fetched from the AADR, not the whole 4 GB file.

### Reading the result

`report.html` is the page to open: models ranked by verdict, then each one's
source weights as bars with 95% intervals. Four bar styles carry the whole
story, and they are worth knowing before you read it:

| Bar | Meaning |
|---|---|
| solid blue | a positive contribution, measured tightly |
| striped blue | positive, but imprecise |
| grey, "could be zero" | the interval covers zero: this source may contribute nothing |
| orange hatched / empty hatched | above 100% or below zero — **the model has come apart** |

That last row is the one that matters most. A weight of 155% or −242% is not a
strong source, it is a broken fit, and without the distinction it would draw
the eye as the biggest bar on the page.

Source names carry their description from the setup file, so `Iran_N` reads as
"Zagros Neolithic farmer" rather than sending you back to the TSV.

`models.tsv` holds the same thing as data, sorted best-fitting first:

| Column | Meaning |
|---|---|
| `p_value` | above 0.05, the model survives; below, it is rejected |
| `verdict` | the same thing in words |
| `weights_in_range` | `FALSE` if a source's weight falls outside 0–1 by more than two standard errors, or by more than 0.15 whatever the error |

Three cautions, in the order people trip over them:

1. **Surviving is not being right.** p > 0.05 means these sources *could* have
   produced you, not that they did. Several incompatible models often survive
   together; the informative finding is usually which ones are rejected.
2. **A weight outside 0–1 means the model is wrong**, whatever its p-value, so
   `weights_in_range` is worth reading before the percentages. The tolerance is
   two standard errors but never more than 0.15: a source contributing nothing
   lands slightly below zero and should not be called broken, while a weight of
   220% is broken however wide its error bars — in fact huge error bars on
   absurd weights are the signature of sources so collinear the fit has come
   apart.
3. **A weak outgroup set makes everything look fine.** The fewer and thinner
   the outgroups, the less power the test has to reject anything. Passing with
   three outgroups says much less than passing with eight.

### Choosing the outgroups

`resources/qpadm/west_asia.tsv` holds the setup, with the reasoning in
comments. The governing rule is that a right population must be *differently*
related to the sources and must **not be descended from any of them**. Breaking
the second half does not produce an error — it produces a p-value that means
nothing. So two obvious candidates are deliberately left out: EHG and CHG are
both ancestral to Yamnaya, which is a source, and are offered as sources
instead.

The same constraint is why the East Asian source is Ami rather than Han. PLINK
stores one population per individual, so a group cannot be an outgroup and a
source at once; using two different East Asian populations avoids the clash,
and the model that uses Ami drops Han and Atayal from its outgroups because
they are cladal with it.

Two options in a model's fourth column change the outgroups for that model
only. `drop_right:A,B` leaves some out, as above. `add_right:A,B` also uses
some of the sources as outgroups, which is allowed when that model does not
use them as sources; a one-source model needs it, because the standard
outgroups are too distant to tell neighbouring populations apart.

### How it was checked

On a genome simulated as 50% Iran_N, 20% Anatolia_N, 30% Steppe:

| Model | p-value | Verdict |
|---|---|---|
| `3way_classic` (the true one) | 0.28 | not rejected |
| `2way_iran_steppe` | 2×10⁻⁶ | rejected |
| `2way_iran_anatolia` | 8×10⁻²⁰ | rejected |

with weights of 0.456 ± 0.030, 0.229 ± 0.042 and 0.315 ± 0.030 — each within
about 1.5 standard errors of the truth. The four-source model that adds East
Asian ancestry gave it −0.029 ± 0.024, correctly finding none.

The test suite round-trips the PLINK writer against the reader the rest of the
pipeline uses, since a bit-order error there would corrupt every number
downstream without raising anything.

### If the install fails on macOS

Two failures are common, and neither is ADMIXTOOLS2's fault. `-I` works around
both for the duration of the build, without touching anything system-wide:

- **`fatal error: 'cmath' file not found`** — the Command Line Tools are
  missing their own libc++ headers. clang searches
  `CommandLineTools/usr/include/c++/v1`; when that directory does not exist but
  the SDK has the headers, every C++ compile fails. The fix points the build at
  the SDK's copy.
- **`ld: library 'emutls_w' not found`** — no gfortran. R's default link flags
  point at `/opt/gfortran`, a separate download. ADMIXTOOLS2 has no Fortran
  sources and takes LAPACK and BLAS from R itself, so those flags are dropped.

## Step 9: Neanderthal ancestry (optional)

Estimated the way the published figures are, as a ratio of two f4 statistics:

```
alpha = f4(Altai, Chimp; you, Mbuti) / f4(Altai, Chimp; Vindija, Mbuti)
```

The numerator is how much more allele sharing a Neanderthal has with you than
with an African who has essentially none. The denominator is that same
quantity for a genome that *is* Neanderthal. The ratio is your fraction.

Needs ADMIXTOOLS2, so run `bash scripts/08_qpadm.sh -I` once first. Then:

```bash
bash scripts/09_archaic.sh -i "/path/to/your.vcf.gz"
```

Options match step 8 (`-n -m -r -o -s -M -x -b -F`).

### Your number is computed next to fourteen others

This is the part worth understanding before reading the output. The Human
Origins array was designed by looking at present-day human variation, so it
systematically under-samples the sites where archaic ancestry is visible.
**Absolute percentages off it are biased, probably low.** A single number from
this step, quoted alone, would be misleading.

So the step estimates French, Han, Yoruba, Papuan and ten more from the *same
statistic over the same SNPs*, and prints them in one ranked list with yours in
place. Published anchors landing where they should is the only practical check
that the setup is sound, and your value only means anything beside them.

The report runs three of those checks explicitly and says PASS or FAIL:
Africans below Europeans, East Asians at or above Europeans, Europeans inside
the published 1–3% range. **A FAIL means the setup is broken and every number
in the file should be discarded,** yours included.

### Two things that look like errors but are not

**A negative percentage for an African population.** The statistic is measured
against Mbuti, so another African has nothing extra to show; noise can carry it
just below zero. Yoruba coming out at −0.3% is the statistic behaving.

**West Asians sitting below Europeans.** This is real and documented, not a
defect. Populations carrying Basal Eurasian ancestry — which split off before
the Neanderthal admixture happened — have their Neanderthal fraction diluted by
it. Iranian, Armenian and Druze landing a little under French is that effect.

### Why two Neanderthals, and why no Denisovan

Altai anchors the statistic and Vindija supplies the denominator. Using one
individual in both places would cancel that individual's private drift in a way
that inflates the answer, so the two positions need separate genomes. The step
also recomputes everything with Chagyrskaya as the denominator; the two should
land within a hundredth of a point of each other, which rules out the result
riding on one archaic genome's own history.

Denisovan ancestry is deliberately **not** estimated. The same ratio needs two
independent Denisovan genomes and this release has only the one Denisova Cave
individual. Putting it in both positions yields a number near 1 that means
nothing. The test suite enforces that no ratio reuses a genome this way.

### How it was checked

On a genome simulated from the panel's French population:

| Population | Estimate | Published expectation |
|---|---|---|
| Papuan | 2.79% | highest, as expected |
| Han | 1.97% | above Europeans |
| French | 1.86% | ~1.8–2.0% |
| Sardinian | 1.73% | European range |
| Iranian | 1.59% | below Europeans (Basal Eurasian) |
| Yoruba | −0.29% | ~zero |

All three sanity checks passed, and the Chagyrskaya cross-check differed by at
most 0.003 points across all fifteen populations.

## Step 10: build the reference for local ancestry (once, slow)

Every step so far answers *how much*. Steps 10 and 11 answer *where*: which
stretches of which chromosome came from which ancestry.

This step touches none of your data. It takes the HGDP+1kGP panel from step 2,
keeps the populations listed in `resources/rfmix/regional.tsv`, and **phases**
them -- works out which alleles sit together on the same inherited chromosome.
RFMix needs phased reference haplotypes and the public release is unphased.

```bash
bash scripts/10_prepare_local_ref.sh -c 22      # try one chromosome first
bash scripts/10_prepare_local_ref.sh            # then all 22
```

Roughly 10-15 minutes per chromosome on a laptop, so the full set is an
overnight job. Run it once and keep the output; nothing in it depends on your
genome.

**Why it thins the variants.** By default only one variant per 1 kb is kept.
Phasing cost grows steeply with variant count, and local ancestry cannot use
the density anyway: RFMix reasons over windows of a fraction of a centimorgan,
where a few dozen markers is plenty. On chr22 the full common-variant set is
~95,000 variants and takes over an hour to phase; at 1 kb spacing it is ~23,000
and takes 12 minutes, with no measurable loss. `-s 0` keeps everything.

### What the groups can and cannot be

Six groups, because those are the ones with enough reference haplotypes to
learn from:

| Group | n | Built from |
|---|---|---|
| EastAsia | 693 | CHB, JPT, CHS, Han, Dai and others |
| Europe | 656 | CEU, IBS, TSI, FIN, GBR, French, Sardinian, Basque, Adygei |
| Africa | 539 | YRI, ESN, GWD, Mandenka and others |
| SouthAsia | 508 | GIH, ITU, STU, BEB, PJL |
| Indus | 151 | Makrani, Brahui, Balochi, Pathan, Sindhi, Burusho, Kalash |
| MiddleEast | 131 | Bedouin, Palestinian, Druze |

**There is no Caucasus group and no Iranian group.** HGDP+1kGP contains no
Iranian samples at all, and its only Caucasus population, Adygei, has 15
people -- far too few to be a reference population, so it is folded into
Europe. For a West Asian genome that is a real loss, and it is the single
biggest limitation of this step. Segments that genuinely came from the Caucasus
or the Iranian plateau are forced into whichever group sits nearest.

## Step 11: local ancestry with RFMix (optional)

The only step here that reads your genome.

```bash
bash scripts/11_local_ancestry.sh -i /path/to/your.vcf.gz
```

It extracts your genotypes at the reference's sites, by the same rules as step
3 (calls that fail their FILTER are missing, never reference), phases you against the
phased panel, runs RFMix per chromosome, and writes `report.html` plus
`segments.tsv`.

### Why the answer is about block length, not percentages

Earlier steps estimate genome-wide proportions from more markers and with
better-behaved statistics. What local ancestry adds is the *shape* of the
ancestry, and specifically how long the blocks are.

Ancestry from a recent ancestor arrives in a few long blocks, because few
generations of recombination have had the chance to cut them up. Ancient gene
flow arrives as many short fragments. The genome-wide percentage is identical
in both cases. Only the block lengths distinguish a great-grandparent from a
migration a hundred generations ago, and the report leads with that.

### The reference is balanced, and that matters a lot

RFMix classifies with a random forest, and a forest trained on lopsided classes
can do well simply by guessing the big one. By default step 11 cuts every group
to the size of the smallest before calling. Measured on simulated genomes:

| | Unbalanced | Balanced |
|---|---|---|
| Overall per-haplotype | 68.3% | **80.4%** |
| Middle Eastern | 52.4% | **83.5%** |
| Indus | 27.9% | 43.2% |

`-B` turns balancing off, which is almost always the wrong choice.

### Adding reference groups the panel does not have (`-A`)

HGDP+1kGP contains no Iranian, Caucasus or Central Asian population at all, so
ancestry from any of them is forced into Europe, MiddleEast or Indus. Step 10
can merge a second panel to fill that gap:

```bash
bash scripts/10_prepare_local_ref.sh -c 22 -o reference/local_ancestry_plus \
     -g resources/rfmix/regional_plus.tsv -A resources/rfmix/augment_aadr.tsv
```

This takes 231 present-day individuals from the AADR Human Origins release and
adds `Iran` (62), `Caucasus` (105, including the HGDP Adygei moved out of
Europe) and `CentralAsia` (79). The site list becomes the intersection of the
two panels, which on chr22 is 5,591 markers rather than 23,446.

**It works, and it makes local ancestry worse.** Measured with the same harness
and an even mixture, so the runs compare:

| Panel | Markers | Groups | Per-haplotype |
|---|---|---|---|
| original | 23,446 | 6 | **84.7%** |
| intersected with the array | 5,591 | 6 | 80.6% |
| + Iran | 5,591 | 7 | 60.8% |
| + Iran, Caucasus, CentralAsia | 5,591 | 9 | 64.4% |

Thinning to the array costs 4.1 points, far less than expected — the Human
Origins sites are ascertained for population discrimination, so they carry more
information per marker than near-random common variants. Adding the groups
costs 16 to 20. Iran itself reaches only 52.4% recall, Caucasus 24.7%,
CentralAsia 21.1%: all three sit in the middle of the same cline that already
breaks Indus, and the middle of a cline has no boundary to learn. See
`resources/rfmix/accuracy_plus.tsv` for the full result and what would change
it.

### Measured accuracy, not claimed

`resources/rfmix/accuracy.tsv` is not a guess. It comes from building synthetic
admixed genomes out of held-out reference haplotypes, with the true ancestry of
every block recorded in advance, then calling them and comparing site by site:

```bash
python3 -I tests/simulate_admixed_haplotypes.py --phased reference/local_ancestry/chr22.phased.bcf \
  --sample-map reference/local_ancestry/sample_map.tsv --map reference/local_ancestry/chr22.gmap \
  --mix "MiddleEast:0.4,Indus:0.3,Europe:0.2,EastAsia:0.1" --out /tmp/sim --sample SIM
python3 -I tests/score_local_ancestry.py --msp out.msp.tsv --truth /tmp/sim.truth.tsv
```

Donors are held out of the reference, so RFMix cannot match a block to the
haplotype it was copied from. Over 10 simulated genomes, 234,460
haplotype-sites:

| Ancestry | Recall | Mistaken for |
|---|---|---|
| African | 99% | - |
| East Asian | 97% | European |
| European | 89% | Middle Eastern |
| Middle Eastern | 84% | European |
| South Asian | 81% | European |
| **Indus / Baloch** | **43%** | South Asian, European |

Read the last row as a warning, not a number. Indus calls are not reliable
enough to report, and the report marks them. The groups that are well separated
-- African, East Asian, European -- are reliable enough that their block
lengths can be taken seriously.

One consequence worth stating plainly: a single individual on a single
chromosome carries only a handful of blocks, so a per-ancestry rate measured
that way is mostly noise. The figures above pool ten genomes for that reason.


## Testing

```bash
bash tests/run_tests.sh
```

Uses only made-up data and writes nothing into the repo. It runs:

1. Step 1 on `tests/data/test_genome.vcf.gz`, a synthetic VCF made by
   `tests/make_test_vcf.py`.
2. Step 3 on a simulated panel (`tests/simulate_reference.py`: 5 groups x 3
   populations, plus one admixed population) and a simulated genome that is
   70% GroupA and 30% GroupB. It checks that the estimate recovers that.
3. If plink2 and zstd are installed: step 2 on a small fake panel archive,
   then step 3 on its output. This checks the whole chain before the 15 GB
   download.
4. Step 4's AADR reader on a made-up AADR release (`tests/simulate_aadr.py`),
   checking the selection rules, the hg19 to GRCh38 liftover including a
   minus-strand chain, the allele columns and every decoded genotype
   (`tests/check_aadr_panel.py`). The region files that ship with the repo
   are parsed too.
5. The safety tests (`tests/test_safety.py`), and `run_all.sh` itself for two
   made-up people whose files share a name and a sample ID, checking that
   neither can get the other's results.

GitHub runs all of this on Linux and macOS for every change, plus the install
above from nothing.

Run it after installing, and again after changing any script.

### Checking a real panel end to end

Once a panel is prepared, you can check the whole chain against a genome whose
ancestry is known, because you made it up:

```bash
python3 tests/simulate_genome_from_panel.py \
  --panel reference/aadr_iran/prepared \
  --mix Iranian_Fars:0.7,Georgian:0.3 --out /tmp/sim.vcf.gz
bash scripts/03_ancestry.sh -i /tmp/sim.vcf.gz \
  -r reference/aadr_iran/prepared -o /tmp/anc
```

It draws a genome from the panel's own allele frequencies, so no real person's
data is involved. On the `iran_focus` panel this recovers a single source
population almost exactly (a genome drawn from one population comes back as
92% that region, with that population top of the nearest list), and a 70/30
mixture of two neighbouring regions as roughly 61/25, the remainder going to
the regions in between. That gap is the honest limit of a regional panel:
neighbouring regions can substitute for each other, so regional proportions
carry an error of several percentage points beyond the quoted interval, while
the nearest-population ranking stays reliable.

## Troubleshooting

| Problem | Fix |
|---------|-----|
| `bcftools not found`, `plink2 not found` | `conda activate genome-pipeline` (create it first: see [Install](#install)). After an update: `conda env update -n genome-pipeline -f environment.yml`. |
| `file not found` with a path containing spaces | Put the path in quotes. |
| `this VCF is on GRCh37` | Lift it over to GRCh38, for example with the bcftools `+liftover` plugin (Genovese et al. 2024) or CrossMap, then rerun. |
| Download stopped | Run step 2 again; it resumes. |
| `MD5 mismatch` | Run step 2 again to resume. If it persists, delete the `.tar.zst` in `reference/PANEL/` and rerun. |
| `no GRCh38 .psam found` | The archive layout may have changed. List it with `zstd -dc FILE.tar.zst \| tar -tf - \| head` and open an issue with the output. |
| `could not find a group column` | Name the columns: `-g SuperPop -c Population` (use the names printed in the error). |
| `not enough of your genome matches the reference panel` | The VCF is probably an exome, array data, one chromosome, or not on GRCh38, or `-s` names the wrong sample. Nothing is estimated on purpose. |
| `these genotypes do not look like a person's` | The file has genotypes but almost no variants (or far too many). It may be a list of reference calls, a partial file, or a mixture of samples. |
| `results/NAME belongs to a different genome` | Someone else's results are in that folder. Use `-n` to choose another, or `-F` to delete them. |
| `the phased reference ... is incomplete` | Run `fetch_prebuilt.sh` or step 10 again; finished chromosomes are kept. |
| plink2 runs out of memory | Give it a limit: `-m 8000` (MB). |
| `matplotlib not installed: skipped figures` | `conda activate genome-pipeline`; the tables and `summary.txt` are still written. |
| `Harvard Dataverse ... is down` | The site that hosts the AADR has outages; [its status page](https://support.dataverse.harvard.edu/status) says when it is back. Run the same command again then, and finished steps are skipped. If you already have the whole 4 GB `v66.p1_HO.aadr.patch.PUB.geno`, put it in `reference/aadr_common/` and every step reads it instead. Its MD5 should be `9f9f0629f803835985bc38856e989995`. |
| Step 4: `HTTP Error 403` | Harvard Dataverse refuses some clients. The scripts send their own user agent; if a proxy strips it, download the `.geno` file by hand and put it in `reference/aadr_common/`. |
| Step 4: `no region file` | Use a name from `resources/regions/` without the `.tsv`, or give a path to your own file. |
| Step 4: `this is a SNP-major (GENO) file` | Use the `v*_HO.aadr.patch.PUB.geno` file; the non-patch releases store SNPs per record and cannot be read individual by individual. |
| Step 4: `LD pruning kept no variants` | Loosen the filters: `-p 0.2 -f 0.005`. |
| A step fails partway | Read the last lines it printed, fix the cause, rerun the same command. Steps 2 and 3 can safely be rerun. |

## Methods and references

**Reference data**
- Koenig Z, Yohannes MT, Nkambule LL, et al. A harmonized public resource of
  deeply sequenced diverse human genomes. *Genome Research* 34:796-809 (2024).
- Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded
  1000 Genomes Project cohort including 602 trios. *Cell* 185:3426-3440 (2022).
- Bergström A, et al. Insights into human genetic variation and population
  history from 929 diverse genomes. *Science* 367:eaay5012 (2020).
- The 1000 Genomes Project Consortium. A global reference for human genetic
  variation. *Nature* 526:68-74 (2015).
- Reference archives: PGS Catalog Calculator. Lambert SA, Wingfield B, et al.
  Enhancing the Polygenic Score Catalog with tools for score calculation and
  ancestry normalization. *Nature Genetics* (2024), doi:10.1038/s41588-024-01937-x.
- Regional panel (step 4): Mallick S, Micco A, Mah M, Ringbauer H, Lazaridis I,
  Olalde I, Patterson N, Reich D. The Allen Ancient DNA Resource (AADR): a
  curated compendium of ancient human genomes. *Scientific Data* 11:182 (2024).
  Data: doi:10.7910/DVN/FFIDCW (CC0). Cite the version you used; the `.anno`
  file names the original study behind each population, which should be cited
  as well.
- Present-day Human Origins genotypes in the AADR come from many studies,
  among them Lazaridis I, et al. *Nature* 536:419-424 (2016); Lazaridis I, et al.
  *Nature* 513:409-413 (2014); Broushaki F, et al. *Science* 353:499-503 (2016);
  López S, et al. *American Journal of Human Genetics* 101:353-368 (2017);
  Mallick S, et al. (SGDP) *Nature* 538:201-206 (2016).
- Genetic map (steps 10, 11): the PLINK-format GRCh38 map distributed with
  Beagle, at `bochet.gcc.biostat.washington.edu/beagle/genetic_maps/`. Per its
  own README it was made by Xiaowen Tian (University of Washington) by lifting
  Adam Auton's GRCh37 map to GRCh38 with the UCSC liftover tool, then dropping
  SNPs whose order was inconsistent between builds. There is no accompanying
  paper; cite the resource and its README.
- Archaic genomes (step 9): Prüfer K, et al. The complete genome sequence of a
  Neanderthal from the Altai Mountains. *Nature* 505:43-49 (2014),
  doi:10.1038/nature12886. Prüfer K, et al. A high-coverage Neandertal genome
  from Vindija Cave in Croatia. *Science* 358:655-658 (2017). Mafessoni F, et al.
  A high-coverage Neandertal genome from Chagyrskaya Cave. *PNAS*
  117:15132-15136 (2020), doi:10.1073/pnas.2004944117. The first draft, and the
  f4-ratio approach to Neanderthal ancestry: Green RE, et al. A draft sequence
  of the Neandertal genome. *Science* 328:710-722 (2010).
- Maps and relief (step 12, report): Natural Earth, public domain
  (`naturalearthdata.com`). NOAA ETOPO1 ice-surface relief,
  doi:10.7289/V5C8276M, via the NOAA ERDDAP `etopo180` dataset.

**Methods**
- PCA practice (LD pruning, long-range LD removal, projection bias): Privé F,
  et al. *Bioinformatics* 36:4449-4457 (2020); Zhang D, Dey R, Lee S.
  *Bioinformatics* 36:3439-3446 (2020); Anderson CA, et al. *Nature Protocols*
  5:1564-1573 (2010).
- Random-forest ancestry assignment on PCs: Karczewski KJ, et al. (gnomAD).
  *Nature* 581:434-443 (2020).
- Admixture model: Alexander DH, Novembre J, Lange K. *Genome Research*
  19:1655-1664 (2009). Single-sample estimation with fixed reference
  frequencies: Jørsboe E, Hanghøj K, Albrechtsen A. *Bioinformatics*
  33:3148-3150 (2017). EM acceleration: Varadhan R, Roland C. *Scandinavian
  Journal of Statistics* 35:335-353 (2008).
- Relatedness: Manichaikul A, et al. (KING). *Bioinformatics* 26:2867-2873 (2010).
- Liftover: the UCSC `hg19ToHg38.over.chain.gz` chain file. Kent WJ, et al. The
  human genome browser at UCSC. *Genome Research* 12:996-1006 (2002).
- Describing results: National Academies of Sciences, Engineering, and
  Medicine. *Using Population Descriptors in Genetics and Genomics Research*
  (2023).
- Local ancestry (step 11): Maples BK, Gravel S, Kenny EE, Bustamante CD.
  RFMix: a discriminative modeling approach for rapid and robust local-ancestry
  inference. *American Journal of Human Genetics* 93:278-288 (2013),
  doi:10.1016/j.ajhg.2013.06.020.
- Phasing (step 10): Hofmeister RJ, Ribeiro DM, Rubinacci S, Delaneau O.
  Accurate rare variant phasing of whole-genome and whole-exome sequencing data
  in the UK Biobank. *Nature Genetics* 55:1243-1249 (2023),
  doi:10.1038/s41588-023-01415-w.
- f-statistics, and the f4 ratio used for Neanderthal ancestry (step 9):
  Patterson N, Moorjani P, Loh PR, et al. Ancient admixture in human
  history. *Genetics* 192:1065-1093 (2012), doi:10.1534/genetics.112.145037.
- qpAdm (step 8): Harney É, Patterson N, Reich D, Wakeley J. Assessing the
  performance of qpAdm: a statistical tool for studying population admixture.
  *Genetics* 217:iyaa045 (2021), doi:10.1093/genetics/iyaa045. The steppe model
  the West Asian and European source sets are built around: Haak W, et al.
  Massive migration from the steppe was a source for Indo-European languages in
  Europe. *Nature* 522:207-211 (2015), doi:10.1038/nature14317.
- ADMIXTOOLS 2, which steps 8 and 9 run: Maier R, Flegontov P, Flegontova O,
  Işıldak U, Changmai P, Reich D. On the limits of fitting complex models of
  population history to f-statistics. *eLife* 12:e85492 (2023),
  doi:10.7554/eLife.85492. Worth reading before trusting any single model: it
  is the paper arguing that many admixture graphs fit equally well.
- Tools: Danecek P, et al. Twelve years of SAMtools and BCFtools.
  *GigaScience* 10:giab008 (2021); Chang CC, et al. Second-generation PLINK.
  *GigaScience* 4:7 (2015); Genovese G, et al. BCFtools/liftover.
  *Bioinformatics* 40:btae038 (2024).

**What to cite, by step**

If you publish anything based on this, cite the data and the tools, not this
repository — it is only the wiring between other people's work.

| Step | Cite |
|---|---|
| 2, 3, 7 | Koenig 2024; Byrska-Bishop 2022; Bergström 2020; 1000 Genomes 2015; plink2 (Chang 2015) |
| 4, 5 | AADR (Mallick 2024) with its version and DOI, plus the per-population source studies named in the `.anno` file |
| 8 | AADR as above; qpAdm (Harney 2021); ADMIXTOOLS 2 (Maier 2023); Patterson 2012 for the f-statistics |
| 9 | Patterson 2012 (f4 ratio); the archaic genomes you used (Prüfer 2014, Prüfer 2017, Mafessoni 2020); Green 2010 |
| 10 | SHAPEIT5 (Hofmeister 2023); the Beagle GRCh38 map and its README |
| 11 | RFMix (Maples 2013); the same genetic map |
| 12, report | Natural Earth; NOAA ETOPO1 (doi:10.7289/V5C8276M) |
| any step | bcftools (Danecek 2021); plink2 (Chang 2015); BCFtools/liftover (Genovese 2024) where a GRCh37 input was lifted |

## Repository layout

```
scripts/
  01_explore_vcf.sh          step 1
  02_prepare_reference.sh    step 2: global panel
  03_ancestry.sh             step 3: the analysis, for any prepared panel
  04_prepare_regional.sh     step 4: regional panel from the AADR
  05_deep_ancestry.sh        step 5: ancient ancestry
  06_report.sh               step 6: one combined page
  07_countries.sh            step 7: by country and by population
  08_qpadm.sh                step 8: qpAdm model testing (ADMIXTOOLS2)
  09_archaic.sh              step 9: Neanderthal ancestry
  10_prepare_local_ref.sh    step 10: phase the reference for local ancestry
  11_local_ancestry.sh       step 11: local ancestry with RFMix
  lib/                       helpers: explore_vcf.awk, make_labels.py,
                             ancestry.py (analysis), ancestry_report.py (figures, HTML),
                             aadr_build.py (AADR reader), liftover.py (chain files),
                             deep_ancestry.py (ancient mixture), deep_report.py,
                             local_ancestry_report.py (step 11 figures, HTML),
                             combined_report.py (the combined page and its map),
                             country_ancestry.py (by country, by population),
                             qpadm_prep.py + qpadm_run.R (step 8),
                             archaic_run.R (step 9),
                             provenance.py (whose results are these?)
resources/
  high-LD-regions-*.txt      long-range LD regions (GRCh38) and their source
  regions/                   region definitions for step 4
  sources/                   ancient source models for step 5
  countries/                 population -> country maps for step 7
  qpadm/                     qpAdm source/outgroup setups for step 8
  archaic/                   Neanderthal f4-ratio setup for step 9
  world_land.json            coastlines for the map (Natural Earth, public domain)
tests/                       self-test, synthetic data generators, checkers
  data/test_genome.vcf.gz    synthetic test VCF (no real person's data)
docs/                        datasets, populations, validation, install details
environment.yml              conda environment; envs/ has exact pinned versions
CITATION.cff                 how to cite this
results/                     your outputs (git-ignored)
reference/                   downloaded panels (git-ignored)
```

## Privacy

- Everything runs locally. The scripts never upload anything.
- `.gitignore` blocks genome data files (FASTQ, BAM/CRAM, VCF/BCF, FASTA) and
  the `data/`, `results/` and `reference/` folders. The only VCF in the repo
  is the synthetic test file.
- Keep your genome outside the repo folder or in `data/`.
- Step 4 sends nothing but byte-range requests for public reference data. No
  part of your genome leaves the machine at any step.
- Results such as `summary.txt` are derived from your genome: share them only
  if you mean to.

## Acknowledgments

Built with help from Claude (Anthropic) for coding. I chose the methods and
reference panels and checked the results.

## License

The code in this repository is MIT licensed — see [LICENSE](LICENSE). Use it,
change it, redistribute it, build something commercial on it; just keep the
copyright notice.

**The licence covers the code, not the data it downloads.** The reference
panels have their own terms, and they are not all the same:

| Data | Terms |
|---|---|
| AADR (steps 4, 5, 8, 9) | CC0, but cite the version and the original study behind each population — the `.anno` file names them |
| HGDP + 1000 Genomes (steps 2, 3, 7, 10, 11) | open access; cite Koenig et al. and the original HGDP and 1000 Genomes papers |
| Beagle genetic maps (steps 10, 11) | see the Beagle distribution |

[Methods and references](#methods-and-references) lists what to cite for each
step. If you publish anything based on this, cite the underlying data and
methods papers — rfmix, ADMIXTOOLS2, plink2, SHAPEIT5 and bcftools are other
people's work, and this repository is only the wiring between them.

To cite this pipeline itself, use [CITATION.cff](CITATION.cff) or the "Cite
this repository" button.

Nothing here is a medical or clinical tool. It estimates ancestry, which is a
statistical statement about reference populations, not a fact about you or your
family.
