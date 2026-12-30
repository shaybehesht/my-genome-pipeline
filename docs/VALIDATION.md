# Scientific validation

What has been measured, how, and what has not. Every test below uses a genome
whose ancestry was written down first, because nobody knows the true ancestry
of a real one. This is software validation by its author, not peer review.

**In one line:** broad ancestry is recovered well, neighbouring regions blur
into each other, and anyone whose population is missing from the panels gets a
confident-looking answer under somebody else's name.

## Is there enough data to answer at all?

A site that is absent from a whole-genome VCF is read as "same as the reference
genome". So a file with nothing in common with the panel does not look empty.
It looks like a complete genome without variants, and until December 2026 the
pipeline returned ancestry percentages for one. It now stops before estimating
anything when any of these is true:

| Check | Limit | Why there |
|---|---|---|
| Panel sites with a usable genotype in your VCF | at least 10% | Across all 3,330 people in the HGDP + 1000 Genomes panel the share is 45.0% to 51.4% (median 50.0%), so the limit is far below any real genome |
| Sites where the VCF's REF base disagrees with the panel | at most 10% | A disagreement means another genome build |
| Sites where you carry a non-reference allele | within a quarter of the range the panel's own people show | A file of nothing but 0/0 calls has a genotype everywhere and describes nobody. Read off each panel separately; for HGDP + 1000 Genomes the people span 45.4% to 52.0% of their called sites, so 34% to 65% is accepted |
| The same, for any one chromosome | at least half the lowest person in the panel | Catches one chromosome filled with reference calls |
| Any one chromosome with 100 or more panel sites | at least 2% usable | The lowest for any person and chromosome in the panel is 35% |

None of the 3,330 people in the panel is refused by these limits, including
when everyone from their own continent is removed from it first.

These limits catch files that cannot support an answer. Passing them does not
make an answer accurate.

The 45% to 51% range was measured on the global panel. The AADR panels include
rarer variants, so a real genome will match somewhat fewer of their sites.

## Global and regional proportions (steps 3, 4 and 7)

| Test | Truth | Result |
|---|---|---|
| Simulated 5-group panel (run by every test) | 70% A, 30% B | must land within 8 points of both |
| One population, `iran_focus` panel | 100% | 92% that region, correct population ranked first |
| Two neighbouring regions, `iran_focus` | 70 / 30 | about 61 / 25, the rest in regions between them |
| Mosaic of public genomes, global panel (the README's demo) | 50% Middle East, 30% Europe, 20% South Asia | 45.0%, 33.6%, 21.2% |
| HGDP Druze frequencies, by population | 100% Druze | 100.0% |
| The same genome, by country | 100% Israel | 94.7% |

The third row is the honest limit. (The demo's truth is the target mixture, and
the people it was copied from are in the panel, so it is an illustration.) Neighbouring regions substitute for each
other, so **regional percentages can be off by several points more than their
confidence interval says**. The interval covers which stretches of the genome
were sampled. It does not cover a missing population or a model that is wrong.
Trust the nearest-population ranking over the percentages.

## Local ancestry (step 11)

Ten simulated genomes built from people held out of the reference, chromosome
22, 234,460 haplotype-sites:

| Ancestry | Recall | Mistaken for |
|---|---|---|
| African | 99.2% | |
| East Asian | 96.8% | European |
| European | 88.7% | Middle Eastern |
| Middle Eastern | 83.5% | European |
| South Asian | 81.4% | European |
| **Indus / Baloch** | **43.2%** | South Asian, European |

Anything under 70% is marked unreliable in the report. Accuracy was measured on
chromosome 22 only, and is assumed rather than shown to hold for the others.

**A negative result.** Adding Iranian, Caucasus and Central Asian reference
people from the AADR lowered overall accuracy from 84.7% to between 60% and
64%, and none of the new groups reached 53% recall. They are off by default.
See `resources/rfmix/accuracy_plus.tsv`.

## Ancient ancestry (steps 5 and 8)

| Test | Result |
|---|---|
| qpAdm, 50% Iran_N, 20% Anatolia_N, 30% Steppe | true model kept (p = 0.28) with weights 0.456, 0.229 and 0.315; both wrong two-source models rejected |
| Mixture model, simulated 70 / 30 | 72 / 28, with both decoy sources at zero |
| Mixture model, same genome, two source lists | Steppe 41% with one list and 17.5% with the other |

The last row is why step 5 is not proof of anything alone: its answer depends
on which sources you offer it. qpAdm can reject a model, but a model it does
not reject is possible, not proven.

## Neanderthal ancestry (step 9)

On a genome simulated from the panel's French population: 1.86%, against about
1.8 to 2.0% published. The report repeats three sanity checks on every run.

## Whose results are these?

A result is reused only when all of these match what is recorded with it: the
SHA-256 of the whole VCF, the sample ID, the profile, the reference panel's own
SHA-256 (genetic maps included), and the SHA-256 of the result files. `tests/test_safety.py` and Test 14
in `tests/run_tests.sh` check that:

- a second person whose file has the same name, sample ID and first name is
  stopped, and the first person's results are unchanged
- switching between `iran` and `europe` redoes the regional and ancient steps
- `-F` removes intermediate files, not only final ones
- a local reference missing any of the 22 chromosomes is reported as unfinished
- calls that fail their quality FILTER, or their own genotype-level `FT`, are never used in any ancestry step, and local
  ancestry refuses a file where most of them do
- a chromosome result that was swapped or edited is redone, and one that names
  another sample is never reported
- a genome of only reference calls gets an error instead of percentages
- a new genetic map redoes local ancestry
- a step left out with `-x` is left out of the report, even if it finished before
- a genotype split over several VCF lines gives one answer in any order

## What has not been validated

- **Real people with documented ancestry.** Every accuracy figure here is from
  simulation, where the model is closer to true than it is in life.
- **Populations missing from the panels.** There are no Iranians in HGDP + 1000
  Genomes, and 96 present-day people from Iranian groups in the AADR, none of
  them listed as being from the northeast.
- **Low-coverage, long-read or array data**, and genomes lifted over from
  GRCh37.
- **Any medical use.** Nothing here has been tested for one.

## Reproduce it

```bash
bash tests/run_tests.sh                        # a few minutes, made-up data only
python3 tests/simulate_genome_from_panel.py -h # genomes with known proportions
python3 tests/simulate_admixed_haplotypes.py -h && python3 tests/score_local_ancestry.py -h
```

[README.md](../README.md) gives the full commands beside each step.
