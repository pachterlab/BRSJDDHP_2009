# Reproducing the results

Run `make reproduce` from the repository root. This builds [both versions](../software/) from the included sources, tests three synthetic inputs and reproduces the score and table checks below. The tests use the Python 3.9+ standard library and run offline.

## Rerun the three distributed examples

After `make reproduce`, download the [Debian source archive](https://deb.debian.org/debian/pool/main/f/fsa/fsa_1.15.9+dfsg.orig.tar.xz) with the original example sequences. From the repository root run

```sh
curl -L --fail https://deb.debian.org/debian/pool/main/f/fsa/fsa_1.15.9+dfsg.orig.tar.xz -o build/fsa-examples.tar.xz
python3 reproduction/examples.py build/fsa-examples.tar.xz
```

The [script](examples.py) verifies the archive's SHA-256 digest and reads the FASTA files in memory. The three inputs and six saved alignments occur in both releases. The script runs both aligners with `--noindel2 --refinement 0`, the settings documented in the 1.15.9 examples. It checks the identities and ungapped sequences, compares aligned rows by identifier ignoring case and line wrapping, and scores each output against the reference.

| Example | Archived accuracy | FSA 1.05 | FSA 1.15.9 |
|---|---:|---:|---:|
| RV12.BBS12030 | 0.939732 | 0.939732 | 0.939732 |
| tRNA.aln1 | 0.863897 | 0.863897 | 0.863897 |
| U5.aln1 | 0.822099 | 0.822099 | 0.822952 |

An exact match requires every aligned row to agree. For U5, FSA 1.15.9 places one U on the opposite side of a gap run in the fifth row. This changes 8 of 2,344 directed residue comparisons. U5 contains an ambiguous nucleotide and results may depend on the platform. The [saved results](examples.csv) record the observed comparison on Apple silicon. Figure 5 in the paper illustrates BBS12030. The archived example does not identify the exact build used for the figure.

## Two additional archived examples

The [1gdoA and gal4 masks](../data/masks/) preserve the gap pattern of every row. We verified the ungapped sequences and matched identifiers before masking the residues. For each example we compared the FSA, refined FSA and MUSCLE alignments with the reference.

The [Python calculation](check.py) and the historical C++ scorer agree on all [18 scores](scores.csv). Each aligned pair recovered contributes two correct residue decisions. Each correct gap decision contributes one. Sensitivity and precision divide the number of recovered pairs by the number of reference and predicted pairs, respectively.

A separate [alignment rerun](blocks.csv) used unmasked files from the author archive. Starting with the row order and ungapped sequences in each saved FSA alignment, we ran version 1.05 with `--refinement 0` and `--refinement -1`. Both 1gdoA alignments and the refined gal4 alignment matched exactly. Before refinement the gal4 rerun differed in 241 of 7,232 decisions. The historical command lines were unavailable. These settings are a reconstruction.

Only the masks are included here. With the original files identified in [sources.csv](../provenance/sources.csv), run `python3 reproduction/replay_blocks.py /path/to/files`. The four required files are `1gdoA.fsa`, `1gdoA.fsa.refined`, `gal4.fsa` and `gal4.fsa.refined`. The [script](replay_blocks.py) checks each file against its recorded digest.

## Published tables and mathematical checks

[Journal tables](../data/journal.csv) · [Draft comparison](versions.csv) · [Timing ratios](speed.csv) · [Scores and rankings](results.txt) · [Checks of corrections](corrections.txt)

The tables come from the journal XML. In [benchmarks.csv](../data/benchmarks.csv), panels count from left to right. In [timings.csv](../data/timings.csv) the five sizes are 100, 200, 300, 400 and 500 sequences for Table 11, then 100, 200, 300, 500 and 1,000 for Table 12. Table 13 uses 1, 5, 10, 15 and 20 processors. The draft comparison matches the same programs, tasks and options, excluding the draft's differently configured RNA runs.

[Notes](notes.md) give the five matched learning comparisons and the examples for Theorems 7.1 and 7.2. [The check](corrections.py) runs the original 1.15.9 gap-ordering routine and independently enumerates all legal column orders in the six-column example.

To redraw the [comparison figure](comparison.pdf), run `python3 reproduction/plot.py` with Matplotlib 3.9 or later. The plot uses reported runtimes. We did not rerun the cluster experiments or all of the benchmarks.
