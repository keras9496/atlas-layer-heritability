# e24_activity_panel

What predicted effects carry beyond predicted activity, estimated in the enriched GWAS–tissue-group pairs of the 106-GWAS panel
(five groups: CNS tissue, liver, lymphoid, myeloid, stromal). The 14-trait analysis of e22 (`w06_actbin`, `w04_activity`) is the
discovery set; its GWAS (status `discovery` in the e20 trait table) are left out of the main analysis.

Models: `EAb_<g>` = three effect annotations + activity in four bins × three layers; `HL10_<g>` = activity-matched halves within the
top 10% of activity; `T3all_<g>` = effects only (existing fits of e20). Representative layer: DNase for stromal, CAGE for the others.

No annotation or LD score is made here. Inputs: the enriched pairs and the trait table of e20, the effect annotations of e03, the
activity-bin annotations of e22 (`w03_actbin.py`), the activity-matched halves of e16, the aligned blocks of e09, and the existing
fits and tables of e16, e20 and e22 that the checks reproduce. Data folder: `$AGA_DATA/exp3y`. Run with `bash run_e24.sh` from the
repository root (fits ≈ 25 min in 8 pieces on 24 cores; the stage is not listed in `run_all.sh`). No existing file of the
repository is changed by this stage.

| Script | What it does |
|---|---|
| `ylib.py` | Paths, pairs, the S-LDSC runner (ldsc `main()` with the aligned jackknife blocks of e09), τ\*, the weighted mixed model of e22 w09/w10 with a scale constant |
| `y01_inventory.py` | Inputs present, exclusion list, pair counts, job list |
| `y02_fit.py` | `check` (reproduces two existing fits), `prep` (negative-control summary statistics), `fit` (236 fits: `EAb_<g>`, `HL10_<g>` per pair, two negative controls) |
| `y03_values.py` | Per-pair values with 200 delete values; negative-control check |
| `y04_tests.py` | `check` (reproduces e22 tables and the w10 model values), `main` (group means, retention, Wald test, contrasts, second control, supplementary analyses) |
| `y05_summary.py` | Classifies the groups and contrasts from the values of `y04` by fixed thresholds; no new computation |
| `y06_posthoc.py` | Post hoc analysis, not a planned test: the same quantities with the same layer in every group (group means, retention, Wald test, contrasts, second control); not run by `run_e24.sh`; its table is read by e25 (`z02_inventory.py`, `z05_tests.py check`) |
