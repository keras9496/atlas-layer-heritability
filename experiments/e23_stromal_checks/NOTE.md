# e23_stromal_checks

Checks of the shift of the stromal annotation toward accessibility. The enriched GWAS–tissue-group pairs of the panel (e20) are
fitted again with other annotations in place of the predicted-effect annotations, and the CAGE–DNase balance is estimated with the
weighted model of e22 (w09, w10).

| Construction | Model | Annotations added to baselineLD v2.2 | Tissue groups |
|---|---|---|---|
| E | `T3all_<g>` | predicted effects on CAGE, DNase, H3K27ac (fits of e20) | 12 |
| A | `BM_<g>` | measured CAGE, DNase, H3K27ac peaks with windows (e04) | 5 |
| Ap | `BMp_<g>` | measured peaks without windows (e04) | 5 |
| B | `A5_<g>` | top 5% of predicted activity (e11) | 5 |
| C | `H34_<g>` | predicted effects on H3K4me3 and H3K4me1 (e03) | 12 |
| C3 | `H34K_<g>` | C and predicted effects on H3K27ac | 12 |

No annotation or LD score is made here. Inputs: the enriched pairs of e20 (`u02_lineage.csv`), the annotations and LD scores of
e03, e04 and e11, the aligned blocks of e09, and the existing fits and tables of e11, e20 and e22 that the checks reproduce.
Data folder: `$AGA_DATA/exp3x`. Run with `bash run_e23.sh` from the repository root (the stage is not listed in `run_all.sh`).

| Script | What it does |
|---|---|
| `xlib.py` | Shared functions, the same as in e22 (`w01_fit.py`, `wlib_panel.py`, `w07_central.py`, `w09_weighted.py`, `w10_constructions.py`); the existing scripts are not imported |
| `x01_inventory.py` | Checks the inputs; table of annotation sizes; list of fits |
| `x02_fit.py` | `check` refits three existing models and compares coefficients and delete values; `prep` makes the negative control; `fit` runs the S-LDSC fits in pieces |
| `x03_balance.py` | τ\*, balance and delete values of every pair and construction; the 14 benchmark traits; the negative control |
| `x04_tests.py` | `check` reproduces the all-track values of e22; `main` gives group means, stromal − mean of the other four, the difference within GWAS and the difference from the predicted-effect construction |
| `x05_summary.py` | Classifies constructions A, B and C from the values of `x04` by fixed thresholds (one-sided *P*, upper limit of the 95% interval, difference within GWAS); no new computation |
