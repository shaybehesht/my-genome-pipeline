# Databases, and what each population is treated as

![The twelve steps, in three layers](pipeline.svg)

Every reference dataset this pipeline uses, what it is used for, and exactly
how its populations are sorted into the groups you see in the report. Nothing
here is derived from your genome; it is all public reference data.

If a number in your report surprises you, this is the file that explains it.
The grouping choices below are the ones that decide what your percentages are
called, and several of them are judgement calls with real consequences.

---

## The datasets

| Dataset | Used by | What it is |
|---|---|---|
| **HGDP + 1000 Genomes** | steps 2, 3, 7, 10, 11 | 3,330 present-day people from 74 populations, whole-genome sequenced, harmonised onto GRCh38. The backbone: global ancestry, PCA, country fits and the local-ancestry reference all come from here. |
| **AADR v66.p1 Human Origins** | steps 4, 5, 8, 9 | The Allen Ancient DNA Resource. Ancient genomes plus present-day people on the ~584,000-SNP Human Origins array. Everything about deep time comes from here. |
| **Beagle GRCh38 genetic maps** | steps 10, 11 | Recombination distances. Needed to phase, and to convert segment lengths into centimorgans, which is what dates admixture. |
| **Natural Earth ne_110m_land** | step 12 | Coastlines for the maps. Public domain. |
| **NOAA ETOPO1** | report | Relief shading behind the report's maps. |

### Sources and versions

- HGDP+1kGP: `https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/pgsc_HGDP+1kGP_v1.tar.zst`,
  prepared to GRCh38, 99,071 SNPs after QC (autosomal biallelic SNVs, MAF ≥ 0.05,
  missingness < 0.1, unrelated individuals, long-range LD regions removed,
  `--indep-pairwise 1000 50 0.1`).
- AADR v66.p1 Human Origins: DOI [10.7910/DVN/FFIDCW](https://doi.org/10.7910/DVN/FFIDCW).
  Lifted hg19 → GRCh38 with UCSC chains; 198 variants strand-flipped.
- Beagle maps: `https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip`.

All of it is cached under `reference/` and reused by later runs. With the
prebuilt panels a normal run downloads about 1.2 GB; building the HGDP+1kGP
panel yourself instead costs 29 GB. Either way it is public data: nothing
about your genome is sent anywhere.

---

## Step by step: what each step uses, and what it gives you

Read this table if you want to know why a step needs a download, or what you
lose by skipping it. Steps 1, 3 and 7 plus 10 and 11 cover most people;
everything in the ancient layer is optional.

| Step | Reads | Gives you | Skippable? |
|---|---|---|---|
| **1** explore | your VCF only | build, chromosome names, call counts, a QC summary | no — everything else assumes it passed |
| **2** panel | HGDP+1kGP | the prepared global reference, 99,071 SNPs | **prebuilt**, 52 MB |
| **3** ancestry | step 2's panel + your VCF | PCA position and continental proportions | no — the backbone of the report |
| **4** regional | AADR (your region) | a finer panel for one part of the world | yes, if you only want the global view |
| **5** deep | AADR (ancient sources) | your fit against ancient source populations | yes |
| **6** report | every result present | the one HTML page | no — this is the output |
| **7** countries | step 2's panel + your VCF | percentages by country and population | yes, but this is the "23andMe-style" answer |
| **8** qpAdm | AADR (West Eurasia) | admixture models that can be **rejected**, with p-values | yes |
| **9** archaic | AADR + archaic genomes | your Neanderthal share next to 14 others | yes |
| **10** phase | HGDP+1kGP + Beagle maps | the phased reference RFMix needs | **prebuilt**, 1.07 GB |
| **11** RFMix | step 10's panel + your VCF | painted chromosomes, segment lengths, admixture dates | yes |
| **12** maps | steps 3, 11 and 8 | the migration map drawing all three layers | yes |

**Why the AADR steps are not prebuilt.** Steps 4, 5, 8 and 9 each pull the
populations they need out of the AADR, and which ones you need depends on
where you are from — the European set for one person, the West Asian set for
another. There is no single panel that would serve everyone, so these build
locally. They share one copy of the AADR metadata (about 51 MB) in
`reference/aadr_common/`; `scripts/tidy_aadr_cache.sh` clears out duplicates
left by older runs.

---

## Global ancestry (steps 3 and 7) — HGDP + 1000 Genomes

The six continental groups, as the panel defines them:

| Group | People | Meaning |
|---|---|---|
| EAS | 735 | East Asia |
| AFR | 684 | Africa |
| CSA | 678 | Central and South Asia |
| EUR | 667 | Europe |
| AMR | 409 | Americas |
| MID | 157 | Middle East |

Two things worth knowing:

**MID is the smallest group by a wide margin** — 157 people against 735 for East
Asia. Small reference groups are estimated less precisely, which is part of why
the Middle Eastern interval in your report is wider than the East Asian one.

**Admixed populations are excluded as proportion sources, not from the panel.**
Hazara (CSA), Uygur (EAS), and the 1000 Genomes diaspora cohorts (ACB, ASW for
Africa; CLM, MXL, PEL, PUR for the Americas) are left out when computing your
percentages, because a reference that is itself a mixture makes every share
that uses it ambiguous. They still appear in the PCA. `resources/countries/hgdp1kgp.tsv`
marks each one and says why.

Country-level fits (step 7) use the same panel through a population → country
map with 74 rows. A country with no sampled population in HGDP+1kGP cannot
appear in your results, however much ancestry you have from it. Iran is one
such country. So are Ireland, Egypt, Turkey and most of the world.

---

## Local ancestry (steps 10 and 11) — HGDP + 1000 Genomes

`resources/rfmix/regional.tsv` sorts 57 populations into six groups for
chromosome painting:

| Group | People | Populations |
|---|---|---|
| EastAsia | 693 | 20 |
| Europe | 656 | 13, including Adygei |
| Africa | 539 | 9 |
| SouthAsia | 508 | 5 |
| Indus | 151 | 7 — Makrani, Brahui, Balochi, Pathan, Sindhi, Burusho, Kalash |
| MiddleEast | 131 | 3 — Bedouin, Palestinian, Druze |

**Adygei sit in Europe, and this misleads people.** They are a Northwest
Caucasian population, and 15 individuals is far too few to carry a group of
their own, so they are folded into Europe. If your nearest reference population
is Adygei — which it will be for much of West Asia — then a large part of your
"European" percentage is Caucasus, not western Europe. The report says so; this
file says why.

**There is no Iranian population anywhere in HGDP+1kGP.** None. Ancestry from
the Iranian plateau is forced into whichever of Europe, MiddleEast or Indus sits
nearest. The same is true of the Caucasus and Central Asia.

### Measured accuracy, per label

From `resources/rfmix/accuracy.tsv`, measured on simulated genomes with known
answers, not claimed:

| Group | Recall | Confused with |
|---|---|---|
| Africa | 99.2% | — |
| EastAsia | 96.8% | Europe |
| Europe | 88.7% | MiddleEast |
| MiddleEast | 83.5% | Europe |
| SouthAsia | 81.4% | Europe |
| **Indus** | **43.2%** | SouthAsia, Europe |

Anything below 70% is marked unreliable in the report and should be read as
"somewhere in this part of the world", not as the name printed on it. Indus
fails because it is the middle of a cline rather than a population: 21% of
genuine Indus ancestry leaks into Europe and 23% into South Asia.

### The Iranian / Caucasus / Central Asian groups that were tried and rejected

`resources/rfmix/augment_aadr.tsv` adds those three groups from AADR, and
`scripts/10_prepare_local_ref.sh -A` will build it. It was measured and it makes
things worse — overall accuracy falls from 84.7% to 60–64% and none of the new
labels reaches 53% recall. `resources/rfmix/accuracy_plus.tsv` has the full
result. It is kept because the negative result is worth having and because the
machinery will be worth rerunning the day a few hundred Iranian whole genomes
exist. It is off by default.

---

## Regional and ancient ancestry (steps 4, 5, 8, 9) — AADR

These are the only region-specific parts of the pipeline, which is why they sit
behind a profile. A regional panel centred on the wrong part of the world is
worse than no regional panel at all.

| Profile | Regional panel | qpAdm models |
|---|---|---|
| `global` | none | none |
| `iran` | `resources/regions/iran_focus.tsv` | `resources/qpadm/west_asia.tsv` |
| `europe` | `resources/regions/europe_focus.tsv` | `resources/qpadm/europe.tsv` |

Each region file sorts AADR group IDs into buckets. The Iran file splits the
AADR "Iranian" group by province — Mazandaran, Lorestan, Fars — because it
carries province-level localities and the provinces differ. The Europe file
notes that AADR has **no present-day Irish group**; Orcadian, English, Scottish and
Icelandic are the nearest sampled populations, so an Irish genome reads as
Atlantic north-west Europe rather than as any single label.

### qpAdm source populations

| Name | AADR groups | Age |
|---|---|---|
| Iran_N | Iran_GanjDareh_N, Iran_TepeAbdulHosein_N | ~9,900 BP |
| Anatolia_N | Turkey_N | ~8,272 BP |
| Steppe | Russia_Samara_EBA_Yamnaya | ~4,915 BP |
| CHG | Georgia_KotiasKlde_Mesolithic | ~9,677 BP |
| EHG | Russia_Karelia_Mesolithic | ~8,125 BP |
| WHG | Luxembourg_Loschbour_Mesolithic, Hungary_EN_HG_Koros | ~8,000 BP |
| Levant_N | Israel_PPNB_LN, Jordan_PPNB_LN | ~9,000 BP — only 2 individuals, read with care |
| East_Asian | Ami | present-day stand-in |

The outgroup ("right") set follows the rule that an outgroup must be differently
related to the sources and must not descend from any of them. That is why
Loschbour is an outgroup in the West Asian file and a source in the European
one — the same population cannot be both.

**Ami is a statistical stand-in, not a place.** When a model uses East_Asian,
it fixes the shape of that ancestry, not where it came from. The report's maps
draw that line dashed and say the source is unlocated.

---

## What none of this can tell you

- **Sampling places are not origins.** A point on a map is where a reference
  population was sampled in the twentieth century, not where anyone's ancestors
  lived.
- **Resembling a population is not descent from it.** PCA measures similarity.
- **qpAdm fixes how much ancestry you share with a source, never who moved.**
  The maps draw arrowheads at both ends for that reason.
- **A missing population does not produce a missing percentage.** It produces a
  wrong label. Your genome is always painted completely, using whatever labels
  exist — so the absence of Iran, or Ireland, or anywhere else shows up as
  confident-looking percentages under other names.
