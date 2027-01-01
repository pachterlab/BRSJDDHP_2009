# FSA · Fast Statistical Alignment

Robert K. Bradley, Adam Roberts, Michael Smoot, Sudeep Juvekar, Jaeyoung Do, Colin Dewey, Ian Holmes and Lior Pachter, [**Fast Statistical Alignment**](https://doi.org/10.1371/journal.pcbi.1000392), *PLOS Computational Biology* **5**(5), e1000392 (2009).

[**Software**](software/) · [**Reproducing the results**](reproduction/) · [**Corrections**](correction/) · [Journal PDF](https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.1000392&type=printable) · [Text S1](https://doi.org/10.1371/journal.pcbi.1000392.s001)

FSA aligns DNA, RNA and protein sequences. It estimates the probabilities of pairwise matches and gaps, then combines the pairwise estimates into a multiple sequence alignment.

## Build and run FSA

The default build produces the **FSA 1.15.9** command-line aligner. From the root of this repository, with GNU Make and a C++11 compiler, run

```sh
make -j2
./build/fsa reproduction/toy.fa > alignment.fa
```

The input is a FASTA file. The alignment is written to standard output. Use `./build/fsa --help` for options and `make check` for three small tests. [Installation, optional anchoring and version history](software/)

## What we reproduced

**FSA 1.05 regenerated all three example alignments distributed with the software.** We started with the unaligned sequences and compared every aligned row with the archived output. The same example files accompanied version 1.15.9.

| Example | Sequences | FSA 1.05 | FSA 1.15.9 |
|---|---:|---:|---:|
| BAliBASE BBS12030, the family in Figure 5 | 6 | Exact | Exact |
| BRaliBase tRNA | 5 | Exact | Exact |
| BRaliBase U5 | 5 | Exact | 8 of 2,344 decisions differ |

Each residue is either aligned to a residue or to a gap in each of the other sequences. These are the decisions counted in the table. For U5 the difference changes alignment metric accuracy from 0.8221 to 0.8230. [Commands and results](reproduction/#rerun-the-three-distributed-examples)

On two other archived examples, **1gdoA and gal4**, the original scorer and an independent calculation agree on all 18 scores. We also recovered three of the four archived FSA alignments from ungapped inputs, including both refined alignments. [Details](reproduction/#two-additional-archived-examples)

[![Accuracy of two example alignments and reported running times on the cluster.](reproduction/comparison.png)](reproduction/comparison.pdf)

### Run the checks

```sh
make reproduce
```

This builds the historical aligner and scorer, checks the saved scores and published comparisons, and runs the [gap-ordering example](reproduction/notes.md#gap-openings). It requires Python 3.9 or later and standard Unix build tools. The [three distributed examples](reproduction/#rerun-the-three-distributed-examples) require a separate download.

The [13 tables](data/journal.csv) are transcribed from the journal. The full benchmark inputs, run settings and cluster logs were unavailable. The example reruns cover a small part of the work in the paper.

[2008 manuscript](manuscript/) · [Review of the archived materials](review/) · [Illustrated report](review/FSA.pdf) · [Source records](provenance/) · [Software licenses](software/#licenses)
