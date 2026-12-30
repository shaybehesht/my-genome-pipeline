# Installing, in more detail

The four commands in the [README](../README.md#install) are all most people
need. This page covers what they do and the exceptions.

## What you need first

- macOS on Apple Silicon, or Linux. On Windows use WSL.
- [conda](https://conda-forge.org/download/) (Miniforge recommended).
- About 4 GB for the tools and prebuilt panels, plus room for your results.
  Building the panels yourself downloads 29 GB and needs about 2.5 times that
  while it works.

## What each command installs

| Command | What | Used by |
|---|---|---|
| `conda env create -f environment.yml` | bcftools, plink2, RFMix, SHAPEIT5, Python, R and their libraries | every step |
| `bash scripts/08_qpadm.sh -I` | ADMIXTOOLS2, an R package that is not on conda, at a fixed commit, into `.rlib/` in this folder, apart for each version of R | steps 8 and 9 |
| `bash scripts/fetch_prebuilt.sh -u ...` | the public reference panels (1.2 GB) | in place of steps 2 and 10 |

Run `conda activate genome-pipeline` in every new terminal.

`run_all.sh` checks for every tool before it starts. To go without some, leave
their steps out, and the report will say what is missing:

```bash
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" -x "9"       # no Neanderthal step, so no R package needed
bash scripts/run_all.sh -i YOUR.vcf.gz -o "Your Name" -x "10 11"   # no local ancestry
```

## Exact versions

`environment.yml` takes the newest compatible versions. To install the exact
ones the tests run with, use the lock files: see [envs/README.md](../envs/README.md).

## Updating an older copy

Earlier versions used a second environment called `rfmix`. It is no longer
needed.

```bash
git pull
conda env update -n genome-pipeline -f environment.yml
bash scripts/08_qpadm.sh -I
```

Run the `-I` line even if you installed ADMIXTOOLS2 before: this environment has
its own R, and packages built for another one cannot be used.

Results made before this version carry no record of which genome they came
from, so the first run redoes them. Your reference panels are kept.

## Intel Macs

RFMix and SHAPEIT5 cannot share an environment with the rest there. Delete the
`rfmix` and `shapeit5` lines from `environment.yml`, create it as usual, then:

```bash
conda create -n rfmix -c conda-forge -c bioconda rfmix shapeit5 bcftools plink2
conda activate genome-pipeline
export PATH="$PATH:$(conda info --base)/envs/rfmix/bin"
```

This combination resolves but has not been run.
