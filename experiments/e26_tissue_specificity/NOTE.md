# e26_tissue_specificity

Characterises the map of 12 tissue groups × three layers: the DNase effect annotation of each group is split by the number of
tissue groups that share a SNP, and the control for predicted activity is extended to lower activity. The sharing count c of a
SNP is the number of the twelve annotations `L5_<g>_DNASE` that contain it; within the annotation of group g the classes are
specific (Sp, c ≤ 3), intermediate (Md, c = 4–7) and shared (Sh, c ≥ 8).

Models (annotations added to baselineLD v2.2): `SPb_<g>` = effects on CAGE and H3K27ac + the three classes of the DNase effect
annotation (`SP3_<g>`) + activity in four bins × three layers (`AB_<g>`); `EAbL_<g>` = three effect annotations + `AB_<g>` + three
bins of DNase activity between the 20th and 80th percentiles (`ABlo_<g>`). `EAb_<g>`, `HL10_<g>` and `T3all_<g>` are existing fits.

Inputs: the enriched pairs and the trait table of e20, the effect annotations of e03, the activity annotations of e16, e22 and
e25, the activity percentiles of e25, the TSS distances of e10, the aligned blocks of e09, the summary statistics of the 14 traits
and of the panel, and the existing fits of e09, e16, e17, e20, e22, e24 and e25. Data folder: `$AGA_DATA/exp4a`. Run with
`bash run_e26.sh` from the repository root (the stage is not listed in `run_all.sh`).

| Script | What it does |
|---|---|
| `alib.py` | Shared code, the same as e25 `zzlib.py` except for the data folder, the models `SPb_<g>` and `EAbL_<g>`, the paths of the summary statistics of the 14 traits and one optional fixed-effect column in the weighted model |
| `a01_annot.py` | `check` makes the table of the classes and of the three lower activity bins and checks it (the classes add up to `L5_<g>_DNASE`; sizes of the bins; no overlap); `main` computes the LD scores (72 annotations); `props` tabulates genomic properties of the classes and of the activity-matched halves (activity percentiles, TSS distance, overlap with baselineLD annotations, MAF) |
| `a02_inventory.py` | List of pairs and paths of the existing fits |
| `a03_fit.py` | `check` (reproduces one fit of e24 and one of e25), `prep` (negative control), `fit` (1,131 fits: `EAbL_<g>` for the 253 enriched pairs and the own group of the 14 traits; `SPb_<g>` for 14 traits × five groups and for 66 GWAS × twelve groups; two negative controls) |
| `a04_values.py` | `gmat` (cross-products of the annotations per chromosome); `main` (reproduces the heritability share and enrichment of an existing ldsc output; per-pair values with 200 delete values: τ\*, per-SNP share, heritability share and enrichment of each class, τ\* of the `EAbL` model, values of the existing fits; negative-control check) |
| `a05_characterize.py` | `check` (reproduces the twelve-group pooled values of e25 and `w06_actbin.csv` of e22); `main` (the classes in the grid of 66 GWAS × twelve groups, enriched against non-enriched pairs; own group against the other four groups for the 14 traits; existing fits of the 14 traits in three layers and enrichment of the activity-matched halves; pooled values of the `EAbL` model and τ\* of the activity bins) |
