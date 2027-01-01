# Corrections to Fast Statistical Alignment

[Bradley et al. (2009)](https://doi.org/10.1371/journal.pcbi.1000392) · [Text S1](https://doi.org/10.1371/journal.pcbi.1000392.s001) · [Checks](../reproduction/corrections.py)

**Tables 2, 7 and 8.** FSA led both RNA benchmarks in precision. At the usual gap weight, turning on learning improved precision in four of five comparisons and accuracy in one. [Scores](../reproduction/notes.md#learning)

**Table 3 caption.** Pecan had the highest sensitivity on two datasets. On DAWG, DIALIGN-TX scored 0.51 and Pecan 0.48.

**Figure 3 and Text S1, Theorem 7.1.** The depth-first traversal can leave more gap openings than necessary. In [this example](../reproduction/notes.md#gap-openings), reordering the columns reduces six openings to three without changing any residue matches.

**Text S1, Theorem 7.2.** A merged edge can have greater weight than one of its precursors. The [bound](../reproduction/notes.md#edge-weights) is the larger of the two weights.

**Two typos.** The protein model has $20^2-1=399$ free parameters (p. 6). The logarithmic branch of the certainty scale applies from 1 to 5 (Text S1, p. 6).

## Unresolved comparison

[Tables 3 and 9](../data/journal.csv) give different accuracy, sensitivity and precision for FSA with `--exonerate` on the same mammalian benchmark. The two rows are 0.86/0.82/0.93 and 0.83/0.77/0.94. The sensitivity comparison with TBA (0.81) changes direction. The original run records are needed to resolve the difference.
