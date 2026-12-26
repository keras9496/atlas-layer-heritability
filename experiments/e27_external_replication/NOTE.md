# e27_external_replication

Evaluates four propositions about the map (R1, R2, R3a, R3b) in external GWAS that are not part of the panel. The tissue-group,
layer and class models of e20, e24 and e26 are fitted to 16 GWAS × twelve tissue groups, and each proposition is tested one-sided
against a fixed criterion.

| Proposition | Quantity | Criterion (one-sided) |
|---|---|---|
| R1 | M_DNase = mean τ\* of the DNase effect annotation in `EAb_<g>`, and Δ_DNase = mean difference between the halves of `HL10_<g>` (H10 − Lo10), over all enriched pairs | both > 0, *P* < 0.01 each |
| R2 | R_DNase − R_CAGE, where R = M / N and N is the mean τ\* in `T3all_<g>`, and Δ_DNase − Δ_CAGE | > 0 with *P* < 0.01, and > 0 with *P* < 0.05 |
| R3a | d(Sp) = mean per-SNP share q of the specific class in the expected tissue groups − mean in the other groups; mean over the 15 GWAS whose expected tissue group is not myeloid | > 0, *P* < 0.05 |
| R3b | mean q of the shared class over the twelve groups; mean over the 16 GWAS | > 0, *P* < 0.05 |

R1 and R2 use a weighted model with one mean over the enriched pairs (a pair is enriched if the tissue-group model `M1_<g>` of that
GWAS has τ\* > 0 with one-sided *P* < 0.05/12); they are not evaluated if fewer than ten GWAS have an enriched pair. Standard errors
are block-jackknife standard errors over 200 blocks. The expected tissue groups of each GWAS are listed in `external_gwas.tsv`.
`b02_fit_test.py fix` records the SHA-256 and the time of the document that states the propositions and criteria, and stops if
any fit of an external GWAS other than the baseline fit exists; `fit1`, `select`, `fit2` and `test` do not run without that record.

Inputs: `external_gwas.tsv` (21 candidate GWAS with source, genome build, sample size, expected tissue groups and URL; the 16 GWAS
of one source that meet the criteria of the QC table are used), the tissue-group annotations of e02, the effect annotations of e03,
the activity annotations of e16, e22 and e25, the class annotations and cross-products of e26, the aligned blocks of e09, and the
panel fits and tables of e20, e24 and e26 that the check reproduces. Data folder: `$AGA_DATA/exp4b`. The download, the processing
and the QC are run by hand (`b00_download.sh`, `b01_munge_qc.py`); then `bash run_e27.sh check`, `fix <document>`, `fit`, `test`
and `loo` from the repository root (the stage is not listed in `run_all.sh`).

| Script | What it does |
|---|---|
| `blib.py` | Shared code, the same as e26 `alib.py` except for the data folder, the models `BASE` (baselineLD v2.2 only) and `M1_<g>` (tissue-group model, as in e20 `u01_fit.py`), the table of external GWAS and the paths of their summary statistics |
| `b00_download.sh` | Downloads the summary statistics listed in `external_gwas.tsv`, one folder per GWAS |
| `b01_munge_qc.py` | `head` (first lines of the downloaded files), `munge` (HapMap3 SNVs outside the MHC, `munge_sumstats.py`), `ref` (LD scores for the genetic correlations), `h2` (fit with baselineLD v2.2 only), `rg` (cross-trait LDSC with the 106 GWAS of the panel), `table` (QC table: number of SNPs, *z* of the heritability, squared genetic correlation with the nearest panel trait, cross-trait intercept). No sequence-model annotation is used |
| `b01_rg_run.py` | Helper of `b01_munge_qc.py rg`: runs the `--rg` mode of ldsc |
| `b01_spec_extra.py` | Column mappings of three files with other formats; read by `b01_munge_qc.py` |
| `b02_fit_test.py` | `check` (reproduces five existing fits of one panel GWAS and the values of e20 and e26 with the code of this stage), `fix`, `fit1` (`M1_<g>` and `SPb_<g>` for 192 pairs), `select` (enriched pairs), `fit2` (`T3all_<g>`, `EAb_<g>`, `HL10_<g>` for the enriched pairs), `test` (values and R1–R3) |
| `b03_leave_one_out.py` | The pooled statistics of R3a (15 GWAS) and of the two DNase quantities of R1 (all enriched pairs) with one GWAS left out at a time, from the values that `test` stores; no new fit, and not part of the criteria |
