# FSA · post-publication review

[Published article](https://doi.org/10.1371/journal.pcbi.1000392) · [PDF report](FSA.pdf) · [Corrections](../correction/README.md) · [Calculations](../reproduction/README.md)

This review covers the December 2026 reconstruction. The [additional tests](../reproduction/) and [mathematical examples](../reproduction/notes.md) were added in January 2027.

The 2008 scoring program and an independent calculation agree on all 18 scores from two archived examples. Table 3 overstates one competing method’s sensitivity. The paper also gives two sets of scores for an apparently identical mammalian benchmark.

![Accuracy on archived examples and reported running times on the cluster.](../reproduction/comparison.png)

## Findings

### Table 3. Which program had the highest sensitivity?

Pecan has the highest sensitivity on Blanchette and simgenome. On DAWG, DIALIGN-TX scores 0.51 and Pecan 0.48. The claim of consistent leadership in the caption is too broad. FSA with exonerate still has the best reported accuracy on both simulated fly datasets.

### Tables 3 and 9. Two mammalian comparisons

For Blanchette et al., FSA with exonerate has accuracy, sensitivity and positive predictive value of 0.86, 0.82 and 0.93 in Table 3. Table 9 names the same data and option but gives 0.83, 0.77 and 0.94. Both sets appear in the article PDF and XML. Rounding cannot explain the gap. A change of run, settings or data selection could. The lower accuracy would tie TBA at 0.83. Pecan remains ahead at 0.92.

### Tables 11–13. Distinguish the timing experiments

For 500 sequences Table 12 gives 2,511 seconds on ten processors and 12,249 in serial fast mode, or 20.5% of the time. Table 13 repeats the two smaller serial baselines but its ten-processor observations are 214 and 506 seconds, compared with 201 and 513. These differences are compatible with separate timing runs. Table 11 explicitly describes the MAFFT mode change at 500 sequences.

## Checks and interpretation

### Rescoring two archived examples

We matched identifiers case-insensitively and checked every ungapped sequence before projecting each alignment onto all sequence pairs. Masked copies retain every gap and coordinate. Each matched residue pair contributes two correct residues to AMA, each shared singleton contributes one. The two alternative denominators for residue pairs give sensitivity and positive predictive value.

### Code and numerical checks

The 1.05 build patch fixes a pointer access and a stream flag type and supplies the missing headers for assertions and numeric limits. The synthetic alignment agrees with the saved output. The independent calculations agree with cmpalign.cc lines 45–70 within one part in a million. The score code requires Stockholm input. Nonempty denominators are needed for ordinary ratios.

### Benchmarks and manuscript

The journal XML supplied all 13 tables. We checked the protein, RNA and simulated genomic rankings, the random-sequence controls, yeast concordance and timing ratios. The original TeX retains 68 metric summaries. Of 117 comparable entries from the older protein and RNA tables, 110 match the article. Versions differ in switches and methods included. These are comparisons between drafts.

### What the two examples show

Refinement raises AMA from 0.783 to 0.796 on 1gdoA and from 0.414 to 0.422 on gal4. MUSCLE scores 0.731 and 0.528. The order changes between examples. Neither example estimates the average over the benchmark collection.

### Data and image screening

The numeric screens used the extracted benchmark score table. Figures include the HMM, diagrammatic examples and a GUI view. No independent experimental images are implied by the graphical examples. The program intentionally uses simulations and random tests.

### Limits

No complete set of the original benchmark inputs, parameter files, random draws, run logs or hardware is established here. The 2008 version predates the article. No full rerun of Tables 1–13 or reproduction of the original cluster timings is claimed.

### Disclosures and independence

The authors declared no competing interests and disclosed funding. They describe overlap between the FSA and simgenome authors and the chronology of the simulator. This matters to the independence of benchmarking. It does not establish an undisclosed financial relationship.

The reconstruction was prepared with assistance from Codex. The authors’ archived materials and the journal can share a common source. Agreement between those files establishes consistency, not external replication. The disclosure check was limited to the article, acknowledgments and associated materials. The [record and coverage notes](../provenance/README.md) identify the boundaries of the review.

## Rebuild the illustrated report

From the repository root, run

```sh
mkdir -p build/report
pdflatex -no-shell-escape -halt-on-error -output-directory=build/report review/FSA.tex
```
