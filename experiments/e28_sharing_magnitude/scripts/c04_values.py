"""e28 c04: SPx 적합에서 쌍마다 여섯 칸의 값과 delete 값 200개를 낸다 (탐색 분석). 식은 e26 a04_values.py와 같다.
 칸 x ∈ {Sp, Md, Sh} × {lo, hi}: τ*_x = 계수 × sd(공통 SNP) × M_5_50 / h²,  q_x = 계수 × M_5_50 / h²,
   ph_x = 그 칸의 SNP가 싣는 유전력의 비율 = Σ_j G[x, j] 계수_j / Σ_j M_j 계수_j,  en_x = ph_x / (M_x / M_전체).
 갈래를 다시 합친 값: q_k = 두 칸의 q를 칸의 크기로 가중한 평균 (SPb의 q_k와 견준다).
 단계 (python -I -X utf8 c04_values.py gmat <k> <K> | main):
   gmat = 염색체마다 묶음의 주석 24열(효과 세 층위, 갈래 셋, 여섯 칸, 활성 구간 12) × (baselineLD 97열 + 그 24열)의 교차곱.
   main = 확인(어긋나면 멈춘다): 교차곱의 M이 ldsc의 M_5_50과 같다; 기존 SPb 적합에서 다시 낸 값이 e26의 표(a04_spb.csv)와 같다(차이 < 1e-9). 그 뒤 값 추출.
 출력: exp4c/gmat/chr<c>.npz | results/c04_check.txt, c04_spx.csv, c04_sizes.csv, exp4c/c04_spx.npz
"""
import sys, re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from clib import *
STAGE = sys.argv[1]; GM = CC/"gmat"; GM.mkdir(parents=True, exist_ok=True); PF = BL/"plink_files"
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def gfiles(g):
    ab = (W if g in FIVE else ZZ)/"annot"/f"AB_{g}"/f"AB_{g}."
    return [Y/"annot"/f"L5_{g}_{m}"/f"L5_{g}_{m}." for m in LAY] + [AA/"annot"/f"SP3_{g}"/f"SP3_{g}.", CC/"annot"/f"SX6_{g}"/f"SX6_{g}.", ab]
if STAGE == "gmat":
    k, K = int(sys.argv[2]), int(sys.argv[3])
    for c in list(range(1, 23))[k::K]:
        if (GM/f"chr{c}.npz").exists(): continue
        bim = pd.read_csv(PF/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1], names=["SNP"]).SNP.to_numpy(); frq = pd.read_csv(PF/f"1000G.EUR.hg38.{c}.frq", sep=r"\s+", usecols=["SNP", "MAF"])
        assert (frq.SNP.to_numpy() == bim).all(); com = ((frq.MAF > .05) & (frq.MAF < .95)).to_numpy()
        b = pd.read_csv(BL/"baselineLD_v2.2"/f"baselineLD.{c}.annot.gz", sep="\t"); assert (b.SNP.to_numpy() == bim).all(); bn = [x for x in b.columns if x not in ("CHR", "BP", "SNP", "CM")]; Bm = b[bn].to_numpy(np.float64)[com]; del b
        out = dict(base_names=np.array(bn), base_M=Bm.sum(0), M_tot=np.array(int(com.sum())))
        for g in ALL12:
            A = pd.concat([pd.read_csv(f"{f}{c}.annot.gz", sep="\t") for f in gfiles(g)], axis=1); assert len(A) == len(bim) and A.shape[1] == 24, (g, A.shape); Am = A.to_numpy(np.float64)[com]
            out[f"{g}|names"] = np.array(list(A.columns)); out[f"{g}|G"] = Am.T @ np.hstack([Bm, Am]); out[f"{g}|M"] = Am.sum(0)
        np.savez(GM/f"chr{c}.npz", **out); print(f"chr{c} 완료", flush=True)
    sys.exit(0)
assert STAGE == "main"
Z = [np.load(GM/f"chr{c}.npz") for c in range(1, 23)]; BN = [str(x) for x in Z[0]["base_names"]]; assert all([str(x) for x in z["base_names"]] == BN for z in Z)
BM = sum(z["base_M"] for z in Z); MT = int(sum(int(z["M_tot"]) for z in Z)); GG = {}
for g in ALL12:
    nm = [str(x) for x in Z[0][f"{g}|names"]]; GG[g] = dict(names=nm, G=sum(z[f"{g}|G"] for z in Z), M=sum(z[f"{g}|M"] for z in Z))
P(f"공통 SNP {MT:,}개 (baselineLD의 M_5_50 {m_tot():,.0f}); baselineLD 열 {len(BN)}개"); assert MT == round(m_tot()) and abs(BM[0] - MT) < .5
def Mof(g, r): return float(GG[g]["M"][GG[g]["names"].index(r)])
for g in ALL12:                                                                  # 교차곱의 M이 ldsc가 쓴 M_5_50과 같다; 여섯 칸의 M의 합이 갈래의 M과 같다
    f = CC/"annot"/f"SX6_{g}"/f"SX6_{g}."; cols = [f"{x}_{g}" for x in CELLS]
    m = sum(np.array(open(f"{f}{c}.l2.M_5_50").read().split(), float) for c in range(1, 23)); mine = np.array([Mof(g, x) for x in cols]); assert np.abs(m - mine).max() < .5, (g, m, mine)
    for k in CLS: assert abs(Mof(g, f"{k}_lo_{g}") + Mof(g, f"{k}_hi_{g}") - Mof(g, f"{k}_{g}")) < .5, (g, k)
P("확인: 교차곱에서 낸 새 주석 72열의 M_5_50이 ldsc의 .l2.M_5_50과 같고, 두 칸의 합이 갈래의 크기와 같다")
def prop(g, cols, coef, rows):
    """모형의 열 이름(cols)과 계수(…, 열)에서 주석 rows의 (ph, en). coef가 (블록, 열)이면 블록마다. (e26 a04와 같은 식)"""
    N = GG[g]["names"]; allc = BN + N; ix = [allc.index(c) for c in cols]; Mv = np.concatenate([BM, GG[g]["M"]])[ix]; coef = np.asarray(coef, float); tot = coef @ Mv; out = {}
    for r in rows:
        ph = (coef @ GG[g]["G"][N.index(r)][ix]) / tot; out[r] = (ph, ph / (GG[g]["M"][N.index(r)] / MT))
    return out
SDc = sd_common(); Mb = m_tot()
def read(path):
    z = np.load(path); return [strip(str(n)) for n in z["names"]], z["coef"], z["part_delete"], float(z["h2_log"])
def spb_values(path, g):
    """e26의 SPb 값 (e26 a04와 같은 식; 확인에만 쓴다)."""
    cols, coef, pd_, h2 = read(path); assert len(cols) == 114 and cols[:97] == BN, (len(cols), path); v = {}; rows = [f"{k}_{g}" for k in CLS]; p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for k, r in zip(CLS, rows):
        j = cols.index(r); f = Mb / h2; v[f"q_{k}"] = (float(coef[j] * f), pd_[:, j] * f); v[f"tau_{k}"] = (float(coef[j] * f * SDc[r]), pd_[:, j] * f * SDc[r]); v[f"ph_{k}"] = (float(p0[r][0]), p1[r][0]); v[f"en_{k}"] = (float(p0[r][1]), p1[r][1])
    return v, h2
def spx_values(path, g):
    cols, coef, pd_, h2 = read(path); assert len(cols) == 117 and cols[:97] == BN, (len(cols), path); v = {}; rows = [f"{x}_{g}" for x in CELLS]; assert all(r in cols for r in rows); p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for x, r in zip(CELLS, rows):
        j = cols.index(r); f = Mb / h2; v[f"q_{x}"] = (float(coef[j] * f), pd_[:, j] * f); v[f"tau_{x}"] = (float(coef[j] * f * SDc[r]), pd_[:, j] * f * SDc[r]); v[f"ph_{x}"] = (float(p0[r][0]), p1[r][0]); v[f"en_{x}"] = (float(p0[r][1]), p1[r][1])
    for k in CLS:                                                                 # 갈래를 다시 합친 값
        m = np.array([Mof(g, f"{k}_{h}_{g}") for h in HALF]); w = m / m.sum(); v[f"q_{k}"] = (float(sum(wi * v[f"q_{k}_{h}"][0] for wi, h in zip(w, HALF))), sum(wi * v[f"q_{k}_{h}"][1] for wi, h in zip(w, HALF)))
        v[f"ph_{k}"] = (sum(v[f"ph_{k}_{h}"][0] for h in HALF), sum(v[f"ph_{k}_{h}"][1] for h in HALF)); v[f"en_{k}"] = (v[f"ph_{k}"][0] / (m.sum() / MT), v[f"ph_{k}"][1] / (m.sum() / MT))
    for h in HALF:                                                                # 효과 크기 구간을 갈래에 걸쳐 합친 값
        m = np.array([Mof(g, f"{k}_{h}_{g}") for k in CLS]); w = m / m.sum(); v[f"q_all_{h}"] = (float(sum(wi * v[f"q_{k}_{h}"][0] for wi, k in zip(w, CLS))), sum(wi * v[f"q_{k}_{h}"][1] for wi, k in zip(w, CLS)))
        v[f"ph_all_{h}"] = (sum(v[f"ph_{k}_{h}"][0] for k in CLS), sum(v[f"ph_{k}_{h}"][1] for k in CLS))
    v["ph_L5"] = (sum(v[f"ph_{k}"][0] for k in CLS), sum(v[f"ph_{k}"][1] for k in CLS))
    for m_ in ("CAGE", "H3K27ac"): j = cols.index(f"L5_{g}_{m_}"); f = SDc[f"L5_{g}_{m_}"] * Mb / h2; v[f"tau_{m_}"] = (float(coef[j] * f), pd_[:, j] * f)
    return v, h2
# ---------- 확인: 기존 SPb 값의 재현 ----------
S4 = pd.read_csv(Path(__file__).resolve().parents[2]/"e26_tissue_specificity"/"results"/"a04_spb.csv").set_index(["id", "group"]); worst = 0.0; n = 0
for i, g in [("N_HEIGHT", "stromal"), ("TC", "liver"), ("T064", "stromal"), ("T064", "adipose")] + [(i, g) for i, g in grid()[::40]]:
    v, _ = spb_values(AA/"runs"/f"{i}__SPb_{g}.npz", g); n += 1
    for q in ("q_Sp", "q_Md", "q_Sh", "tau_Sp", "tau_Sh", "ph_Sp", "ph_Sh", "en_Sp", "en_Sh"):
        worst = max(worst, abs(v[q][0] - S4.loc[(i, g), q]) / max(1e-12, abs(S4.loc[(i, g), q])), abs(jse(v[q][1]) - S4.loc[(i, g), q + "_se"]) / max(1e-12, S4.loc[(i, g), q + "_se"]))
P(f"확인: 기존 SPb 적합 {n}개에서 다시 낸 값과 표준오차가 4a의 표와 같다 — 가장 큰 상대 차이 {worst:.1e}"); assert worst < 1e-9, "값의 재현 실패 — 멈춘다"; P("통과")
# ---------- 값 ----------
T = traits(); GRID = grid(); ENS = set(enriched()); VS = {}; H2 = {}; miss = []; failed = []
for i, g in GRID + [(t, g) for t in B14 for g in FIVE]:
    p = RUN/f"{i}__SPx_{g}.npz"
    if not p.exists(): (failed if Path(str(p).replace(".npz", ".FAILED.txt")).exists() else miss).append(p.name); continue
    VS[(i, g)], H2[(i, g)] = spx_values(p, g)
P(f"SPx 값이 있는 쌍 {len(VS)}개(패널 {sum(i not in OWN for i, _ in VS)}, 14형질 {sum(i in OWN for i, _ in VS)}); 실패(빈 블록) {len(failed)}개 {failed[:8]}; 없는 것 {len(miss)}개 {miss[:8]}")
assert not miss, "적합이 끝나지 않았다 — c03_fit.py fit을 먼저 돌린다"
rows = []
for (i, g), v in sorted(VS.items()):
    r = dict(id=i, group=g, trait=EN[i] if i in OWN else T.trait[i], set="bench" if i in OWN else "panel", cls=("own" if OWN[i] == g else "other") if i in OWN else ("enriched" if (i, g) in ENS else "not enriched"), h2=H2[(i, g)])
    for q in sorted(v): r[q] = v[q][0]; r[q + "_se"] = jse(v[q][1])
    rows.append(r)
pd.DataFrame(rows).to_csv(RES/"c04_spx.csv", index=False); save_Q(VS, CC/"c04_spx.npz")
pd.DataFrame([dict(group=g, cell=x, M=Mof(g, f"{x}_{g}"), pct=Mof(g, f"{x}_{g}") / MT * 100) for g in ALL12 for x in CELLS]).to_csv(RES/"c04_sizes.csv", index=False)
(RES/"c04_check.txt").write_text("\n".join(log), encoding="utf-8")
