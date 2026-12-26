# Reproduction notes

The six comparisons use gap masks derived from 1gdoA and gal4. The reference input comes first. The original files were matched by identifier after case folding, with a separate ungapped sequence equality check before masking. Cumulative nongap counts define residue positions. The independent script recomputes pair overlaps and checks the 18 saved metrics. In benchmarks.csv panel numbers run from left to right in each published table. In timings.csv the five columns correspond to 100, 200, 300, 400 and 500 sequences in Table 11, then 100, 200, 300, 500 and 1,000 in Table 12. Table 13 columns are 1, 5, 10, 15 and 20 processors. See journal.csv for the original table labels. The archive comparison pairs only matching names, tasks and options. The draft’s differently configured FSA rows for RNA are omitted.

[All 13 tables](../data/journal.csv) · [Two examples](scores.csv) · [Runtimes](speed.csv) · [Draft comparison](versions.csv)

## Commands

Run from the repository root. The check needs only Python 3.9 or later. Redrawing the figure requires Matplotlib 3.9 or later.

```sh
python3 reproduction/check.py
python3 reproduction/plot.py
```

[Software tests and dependencies](../software/README.md) · [Coverage and limitations](../review/README.md)
