# filter_clustered_matrices.py

Removes low-mutation samples from SigProfiler mutation matrices before de novo
signature extraction (SigProfilerExtractor).

## Why

Samples with very few clustered mutations have noisy spectra and add nothing to
the extraction. Cutoffs used for the OSCC cohorts (TW, TCGA, Mutographs):

| Matrix   | Cutoff          | Samples kept | Mutations kept |
|----------|-----------------|--------------|----------------|
| Kataegis | >= 20 mutations | 194 of 280   | 96.4%          |
| Omikli   | >= 50 mutations | 317 of 339   | 99.5%          |

## Requirements

Python 3 with pandas.

## Usage

Run in the folder that contains the matrices.

```bash
# default: Kateagis.SBS96.all (>= 20) and Omikli.SBS96.all (>= 50)
python filter_clustered_matrices.py

# other files or cutoffs: any number of FILE:THRESHOLD pairs
python filter_clustered_matrices.py Kateagis.SBS288.all:20 Omikli.SBS288.all:50
```

## Input

Any SigProfiler matrix (`SBS96`, `SBS288`, ...): tab-separated, mutation types
in the first column, one column per sample.

## Output

Written next to each input file:

- `<name>.min<threshold>.all` - filtered matrix, same format as the input.
- `<name>.min<threshold>.samples.tsv` - every sample with its cohort, mutation
  count and whether it was kept (`kept` = 1 or 0).

A summary is printed: samples and mutations kept, overall and per cohort.

## Notes

- A sample is kept when its total mutation count is at or above the cutoff.
- Input files are never modified.
- The cohort label comes from the sample-name prefix (`HNC` = TW, `TCGA`,
  `PD` = Mutographs) and is used only for the summary.
- The kataegis cutoff removes about half of the TW samples (41 of 81 kept).
