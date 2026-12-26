# e25_layer_generality

Does what survives the control for predicted activity depend on the layer? The values of e24 are computed for every layer (CAGE,
DNase, H3K27ac) in the enriched GWAS–tissue-group pairs of the seven tissue groups that e24 did not use (GI, adipose,
cardiovascular, epithelial barrier, neural cells, reproductive/endocrine, skeletal muscle). Every group is read in the same layer;
no representative layer is used.

This is a generalization test, not an independent replication: 34 of the 38 GWAS are also in the e24 analysis, and the effect
annotations of the seven groups share a quarter to three fifths of their SNPs with those of the five groups.

Models as in e24: `EAb_<g>` = three effect annotations + activity in four bins × three layers; `HL10_<g>` = activity-matched halves
within the top 10% of activity; `T3all_<g>` = effects only (existing fits of e20). The activity-bin and activity-matched-half
annotations of the seven groups and their LD scores are made here (`z01_annot.py`).

Inputs: the enriched pairs and the trait table of e20, the Atlas effect and activity scores (see `data_layout.md`), the effect
annotations of e03, the annotation tables of e16 and e22 (reproduced by `z01_annot.py check`), the aligned blocks of e09, and the
fits and the per-layer table of e24 (`y06_posthoc.csv`) that the checks reproduce. Data folder: `$AGA_DATA/exp3z`. Run with
`bash run_e25.sh` from the repository root (the stage is not listed in `run_all.sh`). No existing file of the repository is
changed by this stage.

| Script | What it does |
|---|---|
| `zzlib.py` | Shared code, the same as e24 `ylib.py` except for the twelve groups and the values per layer |
| `z01_annot.py` | Activity-bin (`AB_<g>`) and activity-matched-half (`HL10_<g>`) annotations for twelve groups with the definitions of e22 `w03_actbin.py` and e16 `q01_annot_ldscores.py`; checks that the five existing groups are reproduced cell by cell; LD scores for the seven groups |
| `z02_inventory.py` | Inputs present, pair counts, job list |
| `z03_fit.py` | `check` (reproduces two e24 fits), `prep` (negative control), `fit` (344 fits) |
| `z04_values.py` | Per-pair, per-layer values with 200 delete values; negative-control check |
| `z05_tests.py` | `check` (reproduces the per-layer table of e24, `y06_posthoc.csv`), `main` (group means, pooled values, layer contrast, supplementary analyses) |
| `z06_summary.py` | Classifies the pooled values, the layer contrast and the groups from the values of `z05` by fixed thresholds; no new computation |
