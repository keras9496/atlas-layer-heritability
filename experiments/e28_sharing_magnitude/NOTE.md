# e28_sharing_magnitude

Are the contrasts between the specific, intermediate and shared classes of the DNase effect annotation (e26) accounted for by the
size of the predicted effect? Each class is split into two halves of the annotation by the effect percentile R_e of its own group
(lo: 0.95 ≤ R_e < 0.975; hi: R_e ≥ 0.975), and the contrasts of e26 are estimated again within each half. The analysis is
exploratory.

Model (annotations added to baselineLD v2.2): `SPx_<g>` = effects on CAGE and H3K27ac + the six cells class × half (`SX6_<g>`) +
activity in four bins × three layers (`AB_<g>`). `SPb_<g>` is the existing fit of e26.

Inputs: the Atlas effect scores (see `data_layout.md`), the class annotations, fits and tables of e26, the effect annotations of
e03, the activity annotations of e22 and e25, the aligned blocks of e09, the enriched pairs and the trait table of e20, and the
summary statistics of the 14 traits and of the panel. Data folder: `$AGA_DATA/exp4c`. Run with `bash run_e28.sh` from the
repository root (the stage is not listed in `run_all.sh`).

| Script | What it does |
|---|---|
| `clib.py` | Shared code, the same as e26 `alib.py` except for the data folder and the model `SPx_<g>` |
| `c01_effect_by_class.py` | `score` recomputes the effect percentile R_e of the DNase tracks of the twelve groups and checks that R_e ≥ 0.95 equals the sum of the three classes; `table` describes the effect size by class, the class composition by effect bin, the relation between the sharing count and R_e, and R_e of the specific class in the other groups |
| `c02_annot.py` | `check` makes the table of the six cells and checks it (the two halves add up to the class; no overlap; 2.5% of the SNPs each); `main` computes the LD scores (72 annotations) |
| `c03_fit.py` | `check` (reproduces two `SPb_<g>` fits of e26), `fit` (862 fits of `SPx_<g>`: 14 traits × five groups and 66 GWAS × twelve groups) |
| `c04_values.py` | `gmat` (cross-products of the annotations per chromosome); `main` (reproduces the `SPb_<g>` values of e26; per-pair values of the six cells with 200 delete values: τ\*, per-SNP share, heritability share and enrichment; the classes recombined from their two halves) |
| `c05_tests.py` | Recombined classes against the `SPb_<g>` values of e26; own group against the other four groups for the 14 traits, for each cell, with the class contrast within each half and the contrast between halves within each class; concordant against other groups for the panel GWAS with a trait category; mean over all groups; share of heritability carried by each cell |
