# FSA

Robert K. Bradley, Adam Roberts, Michael Smoot, Sudeep Juvekar, Jaeyoung Do, Colin Dewey, Ian Holmes and Lior Pachter, [**Fast Statistical Alignment**](https://doi.org/10.1371/journal.pcbi.1000392), *PLOS Computational Biology 5, e1000392 (2009)*.

[Journal PDF](https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.1000392&type=printable) · [PLOS supporting text](https://doi.org/10.1371/journal.pcbi.1000392.s001) · [Manuscript](manuscript/) · [Data](data/) · [Software](software/) · [Provenance](provenance/)

FSA uses pairwise probabilities to decide which positions to align and which to leave unaligned. The paper evaluates both sensitivity and the fraction of aligned residue pairs that agree with the reference.

[Proposed corrections](correction/README.md) · [Full review](review/README.md) · [Illustrated PDF](review/FSA.pdf)

## What the archive shows

The 2008 scoring program and an independent calculation agree on all 18 scores from two archived examples. Table 3 overstates one competing method’s sensitivity. The paper also gives two sets of scores for an apparently identical mammalian benchmark.

[![Accuracy on archived examples and reported running times on the cluster.](reproduction/comparison.png)](reproduction/comparison.pdf)

[All 13 tables](data/journal.csv) · [Two examples](reproduction/scores.csv) · [Runtimes](reproduction/speed.csv) · [Draft comparison](reproduction/versions.csv)

## Reproduce the checks

Run `python3 reproduction/check.py` from a clean checkout. This uses Python 3.9 or later and the standard library. To redraw the figure, use `python3 reproduction/plot.py` with Matplotlib 3.9 or later. See the [reproduction notes](reproduction/) and [tested output](reproduction/results.txt).

No complete set of the original benchmark inputs, parameter files, random draws, run logs or hardware is established here. The 2008 version predates the article. No full rerun of Tables 1–13 or reproduction of the original cluster timings is claimed.

This private reconstruction was assembled in December 2026. Publication dates, recovered source versions and the dates of the new analyses refer to different events.
