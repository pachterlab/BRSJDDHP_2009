# Notes on the published comparisons

[Corrections](../correction/README.md) · [Published tables](../data/journal.csv) · [Calculation](corrections.py) · [Output](corrections.txt)

## Learning

Table 2 compares **programs**. The FSA row has the highest precision on both RNA datasets, 0.94 on BRAliBase and 0.92 on mix80. For accuracy, the same row trails ProbConsRNA on BRAliBase (0.90 vs. 0.91) and ties MAFFT on mix80 (0.77). The `--maxsn` row scores 0.91 and 0.78, respectively.

Tables 7 and 8 compare **settings within FSA**. Each entry below is the difference in percentage points between running FSA with learning and running it with `--nolearn`. We used the usual gap weight throughout and kept `--fast` on for both mix80 runs. The differences are calculated from the rounded values in the paper.

| Dataset | Accuracy | Sensitivity | Precision |
|---|---:|---:|---:|
| BAliBASE 3 | −1 | −3 | +4 |
| BAliBASE 3 with an unrelated sequence | 0 | −3 | +5 |
| SABmark 1.65 | +3 | −6 | +8 |
| BRAliBase 2.1 | −1 | −1 | +1 |
| Consan mix80 | 0 | 0 | −1 |

## Gap openings

A letter identifies a column. The rows occupy columns LACR, LBCR and LBDR, respectively. FSA 1.15.9's `gapcleaner` leaves the [input](gaps.fa) on the left unchanged. The ordering on the right puts each row's two gaps together.

```text
Order     LABCDR     LBDACR
Row 1     LA-C-R     L--ACR
Row 2     L-BC-R     LB--CR
Row 3     L-B-DR     LBD--R
Openings     6          3
```

Both orders preserve every match and the sequence of letters in every row. Each row needs at least one gap opening, so three is optimal. The [check](corrections.py) runs the program and evaluates all five legal orders. The score for aligned residue pairs is unchanged. Counting indel events from the displayed gaps can give different answers.

In the proof of Theorem 7.1, C and R each have two incoming edges in the transitive reduction. Their indegrees sum to four. Yet the second order is the concatenation of just two chains, LBD and ACR. The proposed lower bound therefore fails as well.

## Edge weights

With positive denominators, the ratio of two sums is a weighted average of the individual ratios, weighted by their denominators. The proof of Theorem 7.2 correctly bounds this average by the largest ratio. It may exceed the smaller ratio.

For example, suppose A, B and C all match with probability 0.60, only A and B match with probability 0.25, and only B and C match with probability 0.15. A pair with match probability $p$ has weight $p/(1-p)$. The three weights are $17/3$ for AB, $3/2$ for AC and $3$ for BC. After merging A and B the weight to C is $(0.60+0.75)/(0.40+0.25)=27/13$, between $3/2$ and $3$.

## Runtime and scoring

The threshold $\log(1000)/1000$ in the text illustrates a sampling probability. Text S1 specifies five times the threshold for pair selection in fast mode. A reduction in pair count alone does not give a measured speedup. The random edge insertion analysis in [Ajwani and Friedrich](https://arxiv.org/abs/0802.1059) also assumes a different edge order from FSA's weighted merges. The reported ten-processor run for 500 sequences took 2,511 seconds versus 12,249 in serial fast mode, a [4.88-fold speedup](speed.csv).

The Discussion groups ClustalW and MUSCLE together as maximum-likelihood methods. More precisely, [ClustalW](https://doi.org/10.1093/nar/22.22.4673) scores progressive alignment steps with substitution scores and gap costs. [MUSCLE](https://doi.org/10.1186/1471-2105-5-113) uses a sum-of-pairs score in refinement. These distinctions leave the reported scores unchanged.
