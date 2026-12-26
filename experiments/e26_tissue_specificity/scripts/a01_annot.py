"""e26 a01: DNase 효과 주석의 고유·중간·공유 갈래(SP3)와 DNase 중·저활성 구간(ABlo), 그 LD 점수, 갈래의 유전체 특성표.
 공유 수 c = 열두 묶음의 L5_<g>_DNASE 가운데 그 SNP가 든 주석의 수. Sp = c ≤ 3, Md = 4–7, Sh = c ≥ 8 (묶음 g의 L5_<g>_DNASE 안에서).
 ABlo1 = DNase 활성 백분위 R_a 0.60–0.80, ABlo2 = 0.40–0.60, ABlo3 = 0.20–0.40 (R_a는 exp3z/score/Ra_<g>.npy; e25 z01이 만든 것).
 단계 (python -I -X utf8 a01_annot.py check | main <k> <K> | props):
   check = 주석 표를 만들고 확인한다(어긋나면 멈춘다):
           (1) 열두 묶음에서 Sp + Md + Sh == L5_<g>_DNASE (다른 칸 0, 겹침 0), 갈래의 크기가 기준값(WANT)과 같다(±0.006).
           (6) ABlo1–3 각각 대상 공통 SNP의 20% ± 0.05%p, 서로와 AB1–AB4(DNase)에 겹치는 칸 0. R_a로 다시 만든 AB4(DNase)가 기존 주석 표와 같다(다른 칸 0).
   main  = 염색체 조각의 LD 점수(주석 72개). 염색체마다 bim 순서의 갈래 합이 기존 L5_<g>_DNASE 파일과 같은지 다시 본다.
   props = 갈래(Sp, Md, Sh)와 반분(H10, Lo10)의 유전체 특성: 세 층위의 R_a, TSS 거리, baselineLD 주석과의 겹침, MAF.
 출력: exp4a/annot/{SP3,ABlo}_<g>/..., exp4a/annot_table.parquet, exp4a/annot_sd_common.csv, results/a01_check.txt, a01_annot_props.csv
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import os, sys, subprocess
import numpy as np, pandas as pd
from pathlib import Path
STAGE = sys.argv[1]
EXP = Path(__file__).resolve().parents[1]; X = Path(f"{DATA}/exp3"); Y = Path(f"{DATA}/exp3d"); K3 = Path(f"{DATA}/exp3k")
W = Path(f"{DATA}/exp3w"); Q3 = Path(f"{DATA}/exp3q"); ZZ = Path(f"{DATA}/exp3z"); O = Path(f"{DATA}/exp4a"); AN = O/"annot"; AN.mkdir(parents=True, exist_ok=True); (EXP/"results").mkdir(exist_ok=True)
PF = X/"GRCh38"/"plink_files"; LDSC = Path(f"{DATA}/tools/ldsc/ldsc.py"); BLD = X/"GRCh38"/"baselineLD_v2.2"
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; SEVEN = ["GI", "adipose", "cardiovascular", "epithelial_barrier", "neural_cells", "reproductive_endocrine", "skeletal_muscle"]
LING = FIVE + SEVEN; MODS = ["CAGE", "DNASE", "H3K27ac"]; CLS = ["Sp", "Md", "Sh"]; CMAX = {"Sp": (1, 3), "Md": (4, 7), "Sh": (8, 12)}; LO = {"ABlo1": (.60, .80), "ABlo2": (.40, .60), "ABlo3": (.20, .40)}
WANT = {"CNS_tissue": (.28, .28, .44), "liver": (.29, .26, .46), "lymphoid": (.30, .28, .42), "myeloid": (.59, .19, .22), "stromal": (.19, .32, .49), "GI": (.22, .29, .50), "adipose": (.17, .31, .52),
        "cardiovascular": (.12, .32, .56), "epithelial_barrier": (.23, .27, .50), "neural_cells": (.16, .32, .52), "reproductive_endocrine": (.26, .29, .45), "skeletal_muscle": (.20, .31, .49)}   # 갈래 크기(Sp, Md, Sh)의 기준값
def sp_cols(g): return [f"{k}_{g}" for k in CLS]
def lo_cols(g): return [f"{b}_{g}" for b in LO]
NAMES = [c for g in LING for c in sp_cols(g)] + [c for g in LING for c in lo_cols(g)]
GROUPS = {**{f"SP3_{g}": sp_cols(g) for g in LING}, **{f"ABlo_{g}": lo_cols(g) for g in LING}}
TAB = O/"annot_table.parquet"
def bim_snps(c): return pd.read_csv(PF/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1], names=["SNP"]).SNP
def l5_bim(c): return pd.DataFrame({g: pd.read_csv(Y/"annot"/f"L5_{g}_DNASE"/f"L5_{g}_DNASE.{c}.annot.gz", sep="\t").iloc[:, 0].to_numpy().astype(np.int8) for g in LING})
def split(L):
    """bim 순서의 L5(열두 묶음) → 갈래 열 36개. c는 행의 합."""
    c = L.to_numpy().sum(1); out = {}
    for g in LING:
        a = L[g].to_numpy() == 1
        for k, (lo, hi) in CMAX.items(): out[f"{k}_{g}"] = (a & (c >= lo) & (c <= hi)).astype(np.int8)
    return pd.DataFrame(out), c

if STAGE == "check":
    T = pd.read_parquet(X/"targets.parquet")[["chr", "rsid", "atlas_variant"]]
    old7 = pd.read_parquet(ZZ/"annot_table.parquet", columns=[f"AB{j}_{g}_DNASE" for g in SEVEN for j in (1, 2, 3, 4)]); old5 = pd.read_parquet(W/"annot_table.parquet", columns=[f"AB{j}_{g}_DNASE" for g in FIVE for j in (1, 2, 3, 4)])
    idx = old7.index; assert idx.equals(old5.index) and idx.is_unique; P(f"대상 공통 SNP(주석 표의 행) {len(idx):,}")
    # ---------- 갈래: bim 순서에서 만들고 주석 표의 행으로 옮긴다 ----------
    S = []; tot = np.zeros(len(LING), np.int64); nb = 0; cnt = np.zeros(13, np.int64)
    for ch in range(1, 23):
        L = l5_bim(ch); b = bim_snps(ch); assert len(b) == len(L); sp, c = split(L); nb += len(b); tot += L.to_numpy().sum(0); cnt += np.bincount(c, minlength=13)
        for g in LING: assert (sp[sp_cols(g)].to_numpy().sum(1) == L[g].to_numpy()).all(), ("갈래의 합", g, ch)      # 다른 칸 0, 겹침 0
        keep = (c > 0); d = sp[keep.tolist()]; d.index = b[keep.tolist()].to_numpy(); S.append(d)
    S = pd.concat(S); assert S.index.is_unique; P(f"참조 SNP {nb:,}개, 어느 묶음에든 든 SNP {len(S):,}개; c의 분포(1–12): " + " ".join(str(int(x)) for x in cnt[1:]))
    St = S.reindex(idx).fillna(0).astype(np.int8); assert int(St.to_numpy().sum()) == int(S.to_numpy().sum()), "효과 주석의 SNP 가운데 주석 표에 없는 것이 있다"
    P("확인 (1) 통과: 열두 묶음 × 22염색체에서 Sp + Md + Sh == L5_<g>_DNASE. 갈래의 크기(주석 안의 비율):")
    for j, g in enumerate(LING):
        f = [float(S[f"{k}_{g}"].sum() / tot[j]) for k in CLS]; P(f"  {g:24s} n {int(tot[j]):7d} | Sp {f[0]:.3f} Md {f[1]:.3f} Sh {f[2]:.3f} | 기준값 {WANT[g]}")
        assert all(abs(a - w) <= .006 for a, w in zip(f, WANT[g])), ("갈래의 크기가 기준값과 다르다", g, f)
    # ---------- 중·저활성 구간 ----------
    ann = {"rsid": T.rsid.to_numpy()}
    for g in LING:
        ra = np.load(ZZ/"score"/f"Ra_{g}.npy"); assert ra.shape == (len(T), 3); ra = ra[:, MODS.index("DNASE")]
        for b_, (lo, hi) in LO.items(): ann[f"{b_}_{g}"] = ((ra >= lo) & (ra < hi)).astype(np.int8)
        ann[f"_AB4_{g}"] = ((ra >= .80) & (ra < .90)).astype(np.int8); ann[f"_top20_{g}"] = (ra >= .80).astype(np.int8)
    ann = pd.DataFrame(ann).drop_duplicates("rsid").set_index("rsid"); assert ann.index.equals(idx), "주석 표의 SNP 순서가 다르다"
    old = pd.concat([old5, old7], axis=1); bad = 0; P("확인 (6): 구간의 크기(대상 공통 SNP %)와 겹침")
    for g in LING:
        bad += int((ann[f"_AB4_{g}"].to_numpy() != old[f"AB4_{g}_DNASE"].to_numpy()).sum()); top = old[[f"AB{j}_{g}_DNASE" for j in (1, 2, 3, 4)]].to_numpy().sum(1); A = ann[lo_cols(g)].to_numpy()
        ov = int((A.sum(1) > 1).sum()) + int(((A.sum(1) > 0) & (top > 0)).sum()); sz = A.mean(0) * 100; P(f"  {g:24s} " + " ".join(f"{b_} {s:.3f}" for b_, s in zip(LO, sz)) + f" | 겹치는 칸 {ov}")
        assert ov == 0 and all(abs(s - 20) <= .05 for s in sz), ("ABlo", g)
    P(f"  R_a로 다시 만든 AB4(DNase) 열두 묶음 — 기존 주석 표와 다른 칸 {bad}개"); assert bad == 0, "R_a의 정렬이 기존 주석과 다르다 — 멈춘다"
    out = pd.concat([St, ann[[c for c in ann.columns if not c.startswith("_")]]], axis=1)[NAMES]; out.to_parquet(TAB, compression="zstd"); out.std(ddof=0).rename("sd_common").to_csv(O/"annot_sd_common.csv")
    P("기술: 갈래마다 DNase 활성 상위 20% 안에 있는 비율 / 중·저활성 세 구간 / 0.20 아래")
    for g in LING:
        t20 = ann[f"_top20_{g}"].to_numpy() == 1; lo3 = ann[lo_cols(g)].to_numpy().sum(1) == 1
        P(f"  {g:24s} " + " | ".join(f"{k} {t20[m].mean() * 100:4.1f}% / {lo3[m].mean() * 100:4.1f}% / {(~t20 & ~lo3)[m].mean() * 100:4.1f}%" for k in CLS for m in [St[f'{k}_{g}'].to_numpy() == 1]))
    P(f"\n주석 표 저장: {TAB} ({len(out):,} SNP × {out.shape[1]})"); P("통과"); (EXP/"results"/"a01_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)

if STAGE == "main":
    k, K = int(sys.argv[2]), int(sys.argv[3]); ann = pd.read_parquet(TAB); assert list(ann.columns) == NAMES, "주석 표 열이 다르다"
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MSYS_NO_PATHCONV="1")
    for c in list(range(1, 23))[k::K]:
        out_all = AN/"_all"/f"all.{c}"; (AN/"_all").mkdir(exist_ok=True)
        b = bim_snps(c); Ac = ann.reindex(b).fillna(0).astype(np.int8).reset_index(drop=True)
        sp, _ = split(l5_bim(c)); assert (sp.to_numpy() == Ac[sp.columns].to_numpy()).all(), f"chr{c}: 주석 표에서 옮긴 갈래가 bim 순서의 갈래와 다르다"
        if not Path(f"{out_all}.l2.ldscore.gz").exists():
            Ac.to_csv(f"{out_all}.annot.gz", sep="\t", index=False, compression="gzip")
            r = subprocess.run(["python", "-W", "ignore", str(LDSC), "--l2", "--bfile", str(PF/f"1000G.EUR.hg38.{c}"), "--ld-wind-cm", "1", "--annot", f"{out_all}.annot.gz", "--thin-annot",
                                "--out", str(out_all), "--print-snps", str(X/"hm3_no_MHC.list.txt")], cwd=LDSC.parent, env=env, capture_output=True, text=True)
            if not Path(f"{out_all}.l2.ldscore.gz").exists(): raise SystemExit(f"chr{c} l2 실패\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        Ld = pd.read_csv(f"{out_all}.l2.ldscore.gz", sep="\t"); M = open(f"{out_all}.l2.M").read().split(); M5 = open(f"{out_all}.l2.M_5_50").read().split(); assert len(M) == len(NAMES) == len(M5)
        for gname, cols in GROUPS.items():
            d = AN/gname; d.mkdir(exist_ok=True); ix = [NAMES.index(x) for x in cols]
            Ld[["CHR", "SNP", "BP"] + [f"{x}L2" for x in cols]].to_csv(d/f"{gname}.{c}.l2.ldscore.gz", sep="\t", index=False, compression="gzip")
            Ac[cols].to_csv(d/f"{gname}.{c}.annot.gz", sep="\t", index=False, compression="gzip")
            open(d/f"{gname}.{c}.l2.M", "w").write("\t".join(M[i] for i in ix)); open(d/f"{gname}.{c}.l2.M_5_50", "w").write("\t".join(M5[i] for i in ix))
        P(f"chr{c} 완료")
    (EXP/"results"/f"a01_main_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)

assert STAGE == "props"
# ---------- 갈래와 반분의 유전체 특성 (대상 공통 SNP에서) ----------
ann = pd.read_parquet(TAB); idx = ann.index; T = pd.read_parquet(X/"targets.parquet")[["rsid"]]
hl = pd.concat([pd.read_parquet(Q3/"annot_table.parquet", columns=[f"{h}_{g}_DNASE" for g in FIVE for h in ("H10", "Lo10")]), pd.read_parquet(ZZ/"annot_table.parquet", columns=[f"{h}_{g}_DNASE" for g in SEVEN for h in ("H10", "Lo10")])], axis=1); assert hl.index.equals(idx)
tss = pd.read_parquet(K3/"target_tss_dist.parquet").drop_duplicates("rsid").set_index("rsid").dist.reindex(idx).to_numpy().astype(float); P(f"TSS 거리 결측 {int(np.isnan(tss).sum())}")
BASE = ["Conserved_LindbladToh", "Promoter_UCSC", "Coding_UCSC", "SuperEnhancer_Hnisz", "Enhancer_Hoffman", "TFBS_ENCODE", "DHS_Trynka", "H3K27ac_Hnisz", "CTCF_Hoffman", "TSS_Hoffman"]
B = []; F = []
for ch in range(1, 23):
    h = pd.read_csv(BLD/f"baselineLD.{ch}.annot.gz", sep="\t", nrows=0).columns; use = ["SNP"] + [c for c in h if c in BASE or c.replace("L2", "") in BASE]
    d = pd.read_csv(BLD/f"baselineLD.{ch}.annot.gz", sep="\t", usecols=use).set_index("SNP"); B.append(d[~d.index.duplicated()])
    f = pd.read_csv(PF/f"1000G.EUR.hg38.{ch}.frq", sep=r"\s+", usecols=["SNP", "MAF"]).set_index("SNP").MAF; F.append(f[~f.index.duplicated()])
B = pd.concat(B); B = B[~B.index.duplicated()].reindex(idx); maf = pd.concat(F); maf = maf[~maf.index.duplicated()].reindex(idx).to_numpy(); P(f"baselineLD 열 {list(B.columns)}; 결측 행 {int(B.isna().any(axis=1).sum())}; MAF 결측 {int(np.isnan(maf).sum())}")
rows = []
for g in LING:
    ra = pd.DataFrame(np.load(ZZ/"score"/f"Ra_{g}.npy"), columns=MODS); ra["rsid"] = T.rsid.to_numpy(); ra = ra.drop_duplicates("rsid").set_index("rsid"); assert ra.index.equals(idx)
    sets = {k: ann[f"{k}_{g}"].to_numpy() == 1 for k in CLS}; sets["L5_DNASE"] = sets["Sp"] | sets["Md"] | sets["Sh"]; sets["H10"] = hl[f"H10_{g}_DNASE"].to_numpy() == 1; sets["Lo10"] = hl[f"Lo10_{g}_DNASE"].to_numpy() == 1; sets["all"] = np.ones(len(idx), bool)
    for k, m in sets.items():
        r = dict(group=g, set=k, n=int(m.sum()))
        for l in MODS: r[f"Ra_{l}_median"] = float(np.median(ra[l].to_numpy()[m])); r[f"Ra_{l}_top20"] = float((ra[l].to_numpy()[m] >= .80).mean())
        r["Ra_DNASE_020_080"] = float(((ra["DNASE"].to_numpy()[m] >= .20) & (ra["DNASE"].to_numpy()[m] < .80)).mean()); r["Ra_DNASE_below020"] = float((ra["DNASE"].to_numpy()[m] < .20).mean())
        t = tss[m]; r["tss_median_bp"] = float(np.nanmedian(t)); r["tss_within_2kb"] = float(np.nanmean(t < 2000)); r["tss_beyond_50kb"] = float(np.nanmean(t > 50000)); r["maf_mean"] = float(np.nanmean(maf[m]))
        for c in B.columns: r[c.replace("L2", "")] = float(np.nanmean(B[c].to_numpy()[m]))
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(EXP/"results"/"a01_annot_props.csv", index=False)
for k in ("Sp", "Md", "Sh", "H10", "Lo10", "all"):
    d = R[R.set == k]; P(f"{k:9s} (열두 묶음의 중앙값) R_a DNase {d.Ra_DNASE_median.median():.2f}, 상위 20% 안 {d.Ra_DNASE_top20.median():.2f}; TSS 중앙값 {d.tss_median_bp.median():,.0f} bp, 2 kb 안 {d.tss_within_2kb.median():.3f}; 보존 {d.Conserved_LindbladToh.median():.3f}, 프로모터 {d.Promoter_UCSC.median():.3f}, 코딩 {d.Coding_UCSC.median():.3f}, 슈퍼인핸서 {d.SuperEnhancer_Hnisz.median():.3f}, TFBS {d.TFBS_ENCODE.median():.3f}; MAF {d.maf_mean.median():.3f}")
(EXP/"results"/"a01_props.txt").write_text("\n".join(log), encoding="utf-8")
