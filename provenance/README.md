# Sources and coverage

[Article](https://doi.org/10.1371/journal.pcbi.1000392) · [PubMed 19478997](https://pubmed.ncbi.nlm.nih.gov/19478997/) · [Source hashes](sources.csv) · [Repository file hashes](manifest.csv)

Records accessed on 26 December 2026. No linked correction changing the audited items was found in the bibliographic records and targeted title searches checked. This was a bounded search. The [correction note](../correction/) records the changes and one open comparison.

## Software sources

The two trees contain the command-line sources used here. The upstream files included in each were compared byte for byte with the archives listed in [sources.csv](sources.csv). The version directories preserve their own notices. The new build files and tests sit outside those directories.

- **1.05** comes from the August 2008 author archive. The [patch](../software/compat.patch) is applied only to a build copy.
- **1.15.9** comes from [Debian’s repackaged upstream archive](https://deb.debian.org/debian/pool/main/f/fsa/fsa_1.15.9+dfsg.orig.tar.xz), checked against the [source package checksum](https://deb.debian.org/debian/pool/main/f/fsa/fsa_1.15.9+dfsg-6.dsc). The selected C++ files, version record and license documents were copied before applying any Debian patches. See the [upstream release history](https://sourceforge.net/projects/fsa/files/) for changes after version 1.05.
- The three example inputs, their reference alignments and the archived FSA alignments were byte-identical in the two distributions. The [replay](../reproduction/examples.py) reads the nine files directly from the checksum-verified public archive. No external programs are downloaded or run from it.

The 1 January 2027 update adds the build for 1.15.9, example reruns, and [checks of the corrections](../reproduction/corrections.py). The [PDF](../review/FSA.pdf) summarizes the December and January checks. Run `python3 provenance/verify.py` to verify the files against the manifest, which excludes itself and generated build products.

## Original materials

- [paper.pdf](https://journals.plos.org/ploscompbiol/article/file?id=10.1371/journal.pcbi.1000392&type=printable)
- [supp.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC2684580.1/pcbi.1000392.s001.pdf)
- [journal.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC2684580.1/PMC2684580.1.xml)

The October 2008 draft has a different byline, benchmark coverage and figure numbering. The article citation in the main README follows the journal. The earlier byline and contents are intact. Run sh manuscript/build.sh from the root to rebuild this 32-page draft. The historical file has unresolved citations. Its preliminary tables and commented summaries are evidence of work in progress.

The source manifest identifies files consulted, including originals retained outside the repository. Archived timestamps are file dates, not evidence of the date of an experiment. The new calculations, audit figures and review are retrospective. No new license is asserted over archived materials. Software notices remain with the respective files.

## What was examined

| Material | Coverage |
|---|---|
| Figs. 1–5 and Tables 1–13 | PDF and XML compared. Figures show the algorithm and interface. Journal table rows, caption checks and timing analysis supplied. |
| Text S1 and HMM diagram | Retrieved pcbi.1000392.s001.pdf. Compared gap and pair scoring, modes and evaluation definitions. |
| 2008 manuscript and FSA 1.05 | Old source compiled. Three citation keys and an empty citation remain unresolved in the draft. No claim that the printed paper has those omissions. |
| Examples and datasets | Two archived blocks rescored. The complete historical benchmark run and cluster logs were not recovered. |

## Review procedure

The PPPR checklist at revision `193a2fd0eb7f68f9ef55bece7af02fa235c8d139` guided the review. Checks included record and attachment inventory, figure and table references, repeated passages, image comparisons, reported statistics, mathematical definitions, available code and source versions. Embedded images were screened by decoded hashes and visual feature matching with reflection. Small raster elements and vector artwork can evade this screen.

The numerical screen used eight-value windows, shifts and several transformations, with a separate check for common random seeds 0, 1, 42, 123, 1234 and 12345. Short, rounded, categorical and derived data limit interpretation. These are candidate screens. The direct calculations carry more weight.

The numeric screens used the extracted benchmark score table. Figures include the HMM, diagrammatic examples and a GUI view. No independent experimental images are implied by the graphical examples. The program intentionally uses simulations and random tests.
