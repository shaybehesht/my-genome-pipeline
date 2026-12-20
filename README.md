# my-genome-pipeline

Pipeline for processing and analyzing my personal genome.

## Layout

```
my-genome-pipeline/
├── scripts/     # pipeline steps
├── config/      # reference paths, sample config
└── data/        # local only, never committed (see .gitignore)
```

## Data

Raw and processed genomic data (FASTQ, BAM/CRAM, VCF, etc.) stays local and is
excluded by `.gitignore`. Only code and configuration go in this repo.
