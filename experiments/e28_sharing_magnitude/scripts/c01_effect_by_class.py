"""e28 c01: DNase 효과 주석의 공유 갈래(Sp, Md, Sh)가 예측 효과의 크기와 얼마나 겹치는지 — 기술 (탐색 분석; 미리 정한 평가가 아니다).
 효과 e = 묶음 g의 DNase 트랙 |ALT − REF| 최댓값, R_e = 대상 공통 SNP 5,828,323개에서의 백분위 (e25 z01_annot.py check 단계와 같은 계산).
 L5_<g>_DNASE = R_e ≥ 0.95. 공유 수 c = 열두 묶음 가운데 그 SNP가 L5에 든 묶음의 수. Sp = c ≤ 3, Md = 4–7, Sh = c ≥ 8 (e26 a01).
 단계 (python -I -X utf8 c01_effect_by_class.py score | table):
   score = R_e(열두 묶음 × DNase)를 다시 만든다. 확인(어긋나면 멈춘다): R_e ≥ 0.95가 exp4a 주석 표의 Sp + Md + Sh와 같다(다른 칸 0).
   table = 갈래별 효과 크기의 분포, 효과 구간별 갈래의 구성, c와 R_e의 관계, 고유 갈래가 다른 묶음에서 갖는 R_e.
 출력: exp4c/score/{E,Re}_DNASE.npy, results/c01_*.csv, c01_score.txt, c01_table.txt
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import sys
import numpy as np, pandas as pd
import pyarrow.parquet as pq
from pathlib import Path
STAGE = sys.argv[1]
EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results"; RES.mkdir(exist_ok=True)
X = Path(f"{DATA}/exp3"); C3 = Path(f"{DATA}/exp3c"); AA = Path(f"{DATA}/exp4a"); O = Path(f"{DATA}/exp4c"); SC = O/"score"; SC.mkdir(parents=True, exist_ok=True)
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; SEVEN = ["GI", "adipose", "cardiovascular", "epithelial_barrier", "neural_cells", "reproductive_endocrine", "skeletal_muscle"]
LING = FIVE + SEVEN; CLS = ["Sp", "Md", "Sh"]
BINS = {"B4 0.95-0.99": (.95, .99), "B3 0.99-0.995": (.99, .995), "B2 0.995-0.999": (.995, .999), "B1 >=0.999": (.999, 2.0)}   # e14 o01과 같은 구간
T = pd.read_parquet(X/"targets.parquet")[["chr", "rsid", "atlas_variant"]]

if STAGE == "score":
    TL = pd.read_csv(C3/"track_lineage.csv")
    EFF = {g: (TL.scorer + "::" + TL.key)[(TL.lineage == g) & (TL["mod"] == "DNASE")].tolist() for g in LING}
    P("묶음별 DNase 트랙 수: " + ", ".join(f"{g} {len(v)}" for g, v in EFF.items()))
    need = sorted(set(c for v in EFF.values() for c in v)); parts = sorted((C3/"atlas").glob("part_*.parquet")); P(f"효과: 트랙 열 {len(need)}개, 조각 {len(parts)}개")
    V = []
    for f in parts:
        have = set(pq.read_schema(f).names); cols = [c for c in need if c in have]
        D = pd.read_parquet(f, columns=["atlas_variant"] + cols).set_index("atlas_variant").astype(np.float32)
        V.append(pd.DataFrame({g: (D[[c for c in v if c in have]].max(1) if any(c in have for c in v) else np.nan) for g, v in EFF.items()}, index=D.index))
    V = pd.concat(V); V = V[~V.index.duplicated()]
    Ev = T[["atlas_variant"]].join(V, on="atlas_variant").drop(columns="atlas_variant").reset_index(drop=True); del V
    assert int(Ev.isna().sum().sum()) == 0, "효과 결측"; P(f"대상 {len(Ev):,}; 효과의 최솟값 {float(Ev.min().min()):.4g} (0 이상이어야 한다)"); assert float(Ev.min().min()) >= 0
    Re = Ev.rank(pct=True)
    ann = pd.read_parquet(AA/"annot_table.parquet", columns=[f"{k}_{g}" for g in LING for k in CLS]); assert ann.index.equals(pd.Index(T.rsid)), "주석 표의 SNP 순서가 targets와 다르다"
    bad = 0
    for g in LING:
        l5 = ann[[f"{k}_{g}" for k in CLS]].to_numpy().sum(1); new = (Re[g].to_numpy() >= .95).astype(np.int8); d = int((l5 != new).sum()); bad += d
        P(f"  {g:24s} L5 {int(l5.sum()):7d} | R_e ≥ 0.95 {int(new.sum()):7d} | 다른 칸 {d}")
    assert bad == 0, "다시 만든 R_e가 기존 L5_DNASE와 다르다 — 멈춘다"
    np.save(SC/"E_DNASE.npy", Ev[LING].to_numpy().astype(np.float32)); np.save(SC/"Re_DNASE.npy", Re[LING].to_numpy().astype(np.float64))
    P("확인 통과: 열두 묶음에서 R_e ≥ 0.95 == Sp + Md + Sh. 저장: " + str(SC)); (RES/"c01_score.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)

assert STAGE == "table"
Re = np.load(SC/"Re_DNASE.npy"); E = np.load(SC/"E_DNASE.npy"); n = len(T); assert Re.shape == (n, 12)
ann = pd.read_parquet(AA/"annot_table.parquet", columns=[f"{k}_{g}" for g in LING for k in CLS]); assert ann.index.equals(pd.Index(T.rsid))
L5 = Re >= .95; c = L5.sum(1); P(f"대상 {n:,}; 어느 묶음에든 L5인 SNP {int((c > 0).sum()):,}; c의 분포(1–12): " + " ".join(str(int(x)) for x in np.bincount(c, minlength=13)[1:]))
meanR = Re.mean(1); maxR = Re.max(1)
# ---------- (1) 갈래별 효과 크기 ----------
rows = []
for j, g in enumerate(LING):
    r = Re[:, j]; e = E[:, j]; oth = np.delete(Re, j, axis=1)
    for k in CLS + ["L5"]:
        m = L5[:, j] if k == "L5" else ann[f"{k}_{g}"].to_numpy() == 1; rr = r[m]
        d = dict(group=g, cls=k, n=int(m.sum()), Re_median=float(np.median(rr)), Re_mean=float(rr.mean()), e_median=float(np.median(e[m])), e_mean=float(e[m].mean()))
        for lab, (lo, hi) in BINS.items(): d[lab] = float(((rr >= lo) & (rr < hi)).mean())
        d["top2.5"] = float((rr >= .975).mean()); d["top1"] = float((rr >= .99).mean())
        o = oth[m]; d["other_Re_median"] = float(np.median(np.median(o, axis=1))); d["other_n_ge90"] = float(np.median((o >= .90).sum(1))); d["other_n_ge80"] = float(np.median((o >= .80).sum(1)))
        d["other_max_median"] = float(np.median(o.max(1))); d["mean12_Re_median"] = float(np.median(meanR[m]))
        rows.append(d)
R1 = pd.DataFrame(rows); R1.to_csv(RES/"c01_class_effect.csv", index=False)
P("\n(1) 갈래별 자기 묶음 R_e (L5 안, 0.95–1). 값 = 중앙값 | 상위 2.5% 안 | 상위 1% 안 | 상위 0.1% 안 | 효과 e의 중앙값")
for g in LING:
    d = R1[R1.group == g].set_index("cls"); P(f"  {g:24s} " + " | ".join(f"{k} {d.Re_median[k]:.4f} {d['top2.5'][k] * 100:4.1f}% {d.top1[k] * 100:4.1f}% {d['B1 >=0.999'][k] * 100:4.1f}% e {d.e_median[k]:.3g}" for k in CLS))
med = R1.groupby("cls")[["Re_median", "top2.5", "top1", "B1 >=0.999", "e_median", "other_Re_median", "other_n_ge90", "other_n_ge80", "other_max_median", "mean12_Re_median"]].median().reindex(CLS + ["L5"])
P("\n  열두 묶음의 중앙값\n" + med.round(4).to_string())
# ---------- (2) 효과 구간별 갈래의 구성 ----------
FINE = [(.95, .96), (.96, .97), (.97, .98), (.98, .99), (.99, .995), (.995, .999), (.999, 2.0)]; rows = []
for j, g in enumerate(LING):
    r = Re[:, j]
    for lo, hi in FINE:
        m = (r >= lo) & (r < hi); d = dict(group=g, lo=lo, hi=min(hi, 1.0), n=int(m.sum()), c_mean=float(c[m].mean()))
        for k in CLS: d[k] = float(ann[f"{k}_{g}"].to_numpy()[m].mean())
        rows.append(d)
R2 = pd.DataFrame(rows); R2.to_csv(RES/"c01_bin_composition.csv", index=False)
P("\n(2) 자기 묶음 효과 구간별 갈래의 구성 (열두 묶음의 중앙값): Sp / Md / Sh, 평균 c")
for (lo, hi), d in R2.groupby(["lo", "hi"]): P(f"  R_e {lo:.3f}–{hi:.3f}: Sp {d.Sp.median() * 100:5.1f}%  Md {d.Md.median() * 100:5.1f}%  Sh {d.Sh.median() * 100:5.1f}%  평균 c {d.c_mean.median():5.2f}  (Sh 범위 {d.Sh.min() * 100:.0f}–{d.Sh.max() * 100:.0f}%)")
# ---------- (3) c와 효과 크기 ----------
rows = []
for cc in range(1, 13):
    m = c == cc; own = np.where(L5[m], Re[m], np.nan)
    rows.append(dict(c=cc, n=int(m.sum()), own_Re_mean=float(np.nanmean(own)), own_top1=float(np.nansum(own >= .99) / np.isfinite(own).sum()), max12_Re_median=float(np.median(maxR[m])), mean12_Re_median=float(np.median(meanR[m])),
                     min12_Re_median=float(np.median(Re[m].min(1)))))
R3 = pd.DataFrame(rows); R3.to_csv(RES/"c01_by_c.csv", index=False)
P("\n(3) 공유 수 c별 (SNP 단위): L5인 묶음에서의 R_e 평균, 그 가운데 상위 1% 비율, 열두 묶음 R_e의 최댓값·평균·최솟값의 중앙값\n" + R3.round(4).to_string(index=False))
from scipy import stats
sp = []
for j, g in enumerate(LING):
    m = L5[:, j]; sp.append(float(stats.spearmanr(c[m], Re[m, j]).statistic))
P("\n  L5 안에서 c와 자기 묶음 R_e의 Spearman 상관: " + ", ".join(f"{g} {s:.3f}" for g, s in zip(LING, sp)) + f" | 중앙값 {np.median(sp):.3f}")
# ---------- (4) 효과 크기를 맞춘 뒤의 구성: 효과 구간 안에서의 Sp, Sh의 크기 ----------
P("\n(4) 갈래 × 효과 두 구간(L5 안 아래 절반 0.95–0.975, 위 절반 ≥ 0.975)의 크기(대상 공통 SNP %)")
rows = []
for j, g in enumerate(LING):
    r = Re[:, j]; hi = r >= .975; d = dict(group=g)
    for k in CLS:
        a = ann[f"{k}_{g}"].to_numpy() == 1; d[f"{k}_lo"] = float((a & ~hi).mean() * 100); d[f"{k}_hi"] = float((a & hi).mean() * 100)
    rows.append(d); P(f"  {g:24s} " + " ".join(f"{k} {d[k]:.3f}" for k in d if k != "group"))
pd.DataFrame(rows).to_csv(RES/"c01_cross_size.csv", index=False)
(RES/"c01_table.txt").write_text("\n".join(log), encoding="utf-8")
