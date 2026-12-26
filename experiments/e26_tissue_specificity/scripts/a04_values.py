"""e26 a04: 적합에서 쌍마다의 값과 delete 값 200개를 낸다.
 갈래 k ∈ {Sp, Md, Sh} (SPb): τ*_k = 계수 × sd(공통 SNP) × M_5_50 / h²,  q_k = 계수 × M_5_50 / h² (주석 크기에 따르지 않는 SNP 하나의 몫),
   ph_k = 그 갈래의 SNP가 싣는 유전력의 비율 = Σ_j G[k, j] 계수_j / Σ_j M_j 계수_j,  en_k = ph_k / (M_k / M_전체)  (ldsc --overlap-annot과 같은 식).
   G = 공통 SNP(0.05 < MAF < 0.95)에서 주석의 교차곱, M_j = 주석 j의 공통 SNP 합. delete 값은 계수의 delete 값으로 같은 식을 다시 계산한다(h²는 로그의 값으로 둔다).
 EAbL: 세 층위 효과 주석의 τ*(yL_<층위>)와 DNase 중·저활성 세 구간의 τ*(lo1–lo3).
 기존 적합(농축된 253쌍과 14형질의 자기 묶음): y(EAb), y0(T3all), d(HL10의 H10 − Lo10)과 H10·Lo10의 en.
 단계 (python -I -X utf8 a04_values.py gmat <k> <K> | main):
   gmat = 염색체마다 묶음의 주석 27열 × (baselineLD 97열 + 그 27열)의 교차곱.
   main = 확인 3(HEIGHT__T3all의 Prop._SNPs, Prop._h2, Enrichment를 기존 ldsc 출력과 견준다, 상대 차이 < 1e-6), 값 추출, 확인 5(음성 대조, 손으로 다시 계산한 쌍 하나).
 출력: exp4a/gmat/chr<c>.npz | results/a04_check.txt, a04_spb.csv, a04_eabl.csv, a04_old.csv, a04_neg.txt, a04_summary.txt, exp4a/a04_{spb,eabl,old}.npz
"""
import sys, re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from alib import *
STAGE = sys.argv[1]; GM = AA/"gmat"; GM.mkdir(parents=True, exist_ok=True); PF = BL/"plink_files"
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def gfiles(g):
    """묶음의 주석 파일(염색체 번호 앞까지)과 그 열 이름."""
    ab = (W if g in FIVE else ZZ)/"annot"/f"AB_{g}"/f"AB_{g}."; hl = (Q3 if g in FIVE else ZZ)/"annot"/f"HL10_{g}"/f"HL10_{g}."
    return [Y/"annot"/f"L5_{g}_{m}"/f"L5_{g}_{m}." for m in LAY] + [AA/"annot"/f"SP3_{g}"/f"SP3_{g}.", ab, AA/"annot"/f"ABlo_{g}"/f"ABlo_{g}.", hl]
if STAGE == "gmat":
    k, K = int(sys.argv[2]), int(sys.argv[3])
    for c in list(range(1, 23))[k::K]:
        if (GM/f"chr{c}.npz").exists(): continue
        bim = pd.read_csv(PF/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1], names=["SNP"]).SNP.to_numpy(); frq = pd.read_csv(PF/f"1000G.EUR.hg38.{c}.frq", sep=r"\s+", usecols=["SNP", "MAF"])
        assert (frq.SNP.to_numpy() == bim).all(); com = ((frq.MAF > .05) & (frq.MAF < .95)).to_numpy()
        b = pd.read_csv(BL/"baselineLD_v2.2"/f"baselineLD.{c}.annot.gz", sep="\t"); assert (b.SNP.to_numpy() == bim).all(); bn = [x for x in b.columns if x not in ("CHR", "BP", "SNP", "CM")]; Bm = b[bn].to_numpy(np.float64)[com]; del b
        out = dict(base_names=np.array(bn), base_M=Bm.sum(0), M_tot=np.array(int(com.sum())))
        for g in ALL12:
            A = pd.concat([pd.read_csv(f"{f}{c}.annot.gz", sep="\t") for f in gfiles(g)], axis=1); assert len(A) == len(bim) and A.shape[1] == 27, (g, A.shape); Am = A.to_numpy(np.float64)[com]
            out[f"{g}|names"] = np.array(list(A.columns)); out[f"{g}|G"] = Am.T @ np.hstack([Bm, Am]); out[f"{g}|M"] = Am.sum(0)
        np.savez(GM/f"chr{c}.npz", **out); print(f"chr{c} 완료", flush=True)
    sys.exit(0)
assert STAGE == "main"
# ---------- 교차곱을 모은다 ----------
Z = [np.load(GM/f"chr{c}.npz") for c in range(1, 23)]; BN = [str(x) for x in Z[0]["base_names"]]; assert all([str(x) for x in z["base_names"]] == BN for z in Z)
BM = sum(z["base_M"] for z in Z); MT = int(sum(int(z["M_tot"]) for z in Z)); GG = {}
for g in ALL12:
    nm = [str(x) for x in Z[0][f"{g}|names"]]; GG[g] = dict(names=nm, G=sum(z[f"{g}|G"] for z in Z), M=sum(z[f"{g}|M"] for z in Z))
P(f"공통 SNP {MT:,}개 (baselineLD의 M_5_50 {m_tot():,.0f}); baselineLD 열 {len(BN)}개"); assert MT == round(m_tot()) and abs(BM[0] - MT) < .5
for g in ALL12:                                                                  # 교차곱의 M이 ldsc가 쓴 M_5_50과 같다
    for f, cols in ((AA/"annot"/f"SP3_{g}"/f"SP3_{g}.", [f"{k}_{g}" for k in CLS]), (AA/"annot"/f"ABlo_{g}"/f"ABlo_{g}.", [f"{b}_{g}" for b in LO])):
        m = sum(np.array(open(f"{f}{c}.l2.M_5_50").read().split(), float) for c in range(1, 23)); mine = np.array([GG[g]["M"][GG[g]["names"].index(x)] for x in cols]); assert np.abs(m - mine).max() < .5, (g, m, mine)
P("교차곱에서 낸 새 주석 72열의 M_5_50이 ldsc의 .l2.M_5_50과 같다")
def prop(g, cols, coef, rows):
    """모형의 열 이름(cols)과 계수(…, 열)에서 주석 rows의 (ph, en). coef가 (블록, 열)이면 블록마다."""
    N = GG[g]["names"]; allc = BN + N; ix = [allc.index(c) for c in cols]; Mv = np.concatenate([BM, GG[g]["M"]])[ix]; coef = np.asarray(coef, float); tot = coef @ Mv; out = {}
    for r in rows:
        ph = (coef @ GG[g]["G"][N.index(r)][ix]) / tot; out[r] = (ph, ph / (GG[g]["M"][N.index(r)] / MT))
    return out
# ---------- 확인 3 ----------
R = pd.read_csv(F3/"sldsc"/"HEIGHT__T3all.results", sep="\t"); lg = open(F3/"sldsc"/"HEIGHT__T3all.log", encoding="utf-8", errors="replace").read(); ref = re.search(r"--ref-ld-chr (\S+)", lg).group(1).split(",")
assert len(ref) == 4 and all(f"L5_stromal_{m}" in r for m, r in zip(LAY, ref[1:])), ref; cols = [strip(n) for n in R.Category]; rows = [f"L5_stromal_{m}" for m in LAY]; pr = prop("stromal", cols, R.Coefficient.to_numpy(), rows); worst = 0.0
for r in rows:
    o = R[R.Category.map(strip) == r].iloc[0]; ps = GG["stromal"]["M"][GG["stromal"]["names"].index(r)] / MT; d = [abs(ps / o["Prop._SNPs"] - 1), abs(pr[r][0] / o["Prop._h2"] - 1), abs(pr[r][1] / o["Enrichment"] - 1)]; worst = max(worst, *d)
    P(f"확인 (3): {r} — Prop._SNPs {ps:.6f}, Prop._h2 {pr[r][0]:.6f}, Enrichment {pr[r][1]:.4f}; 기존 출력과의 상대 차이 {max(d):.1e}")
assert worst < 1e-6, "농축 배수의 재현 실패 — 멈춘다"; P("통과")
# ---------- 값 ----------
SDc = sd_common(); Mb = m_tot()
def read(path):
    z = np.load(path); return [strip(str(n)) for n in z["names"]], z["coef"], z["part_delete"], float(z["h2_log"])
def spb_values(path, g):
    cols, coef, pd_, h2 = read(path); assert len(cols) == 114 and cols[:97] == BN, (len(cols), path); v = {}; rows = [f"{k}_{g}" for k in CLS]; p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for k, r in zip(CLS, rows):
        j = cols.index(r); f = Mb / h2; v[f"q_{k}"] = (float(coef[j] * f), pd_[:, j] * f); v[f"tau_{k}"] = (float(coef[j] * f * SDc[r]), pd_[:, j] * f * SDc[r]); v[f"ph_{k}"] = (float(p0[r][0]), p1[r][0]); v[f"en_{k}"] = (float(p0[r][1]), p1[r][1])
    for m in ("CAGE", "H3K27ac"): j = cols.index(f"L5_{g}_{m}"); f = SDc[f"L5_{g}_{m}"] * Mb / h2; v[f"tau_{m}"] = (float(coef[j] * f), pd_[:, j] * f)
    Mk = np.array([GG[g]["M"][GG[g]["names"].index(r)] for r in rows]); v["ph_L5"] = (sum(v[f"ph_{k}"][0] for k in CLS), sum(v[f"ph_{k}"][1] for k in CLS)); v["en_L5"] = (v["ph_L5"][0] / (Mk.sum() / MT), v["ph_L5"][1] / (Mk.sum() / MT))
    v["q_L5"] = (float(sum(w * v[f"q_{k}"][0] for w, k in zip(Mk / Mk.sum(), CLS))), sum(w * v[f"q_{k}"][1] for w, k in zip(Mk / Mk.sum(), CLS)))      # 세 갈래의 q를 크기로 가중한 평균
    return v, h2
def eabl_values(path, g):
    cols, coef, pd_, h2 = read(path); assert len(cols) == 115, (len(cols), path); v = {}
    for name, r in [(f"yL_{m}", f"L5_{g}_{m}") for m in LAY] + [(f"lo{j + 1}", f"{b}_{g}") for j, b in enumerate(LO)] + [(f"ab{j}", f"AB{j}_{g}_DNASE") for j in (1, 2, 3, 4)]:
        j = cols.index(r); f = SDc[r] * Mb / h2; v[name] = (float(coef[j] * f), pd_[:, j] * f)
    return v
def old_values(paths, g):
    v = values(paths, g); cols, coef, pd_, h2 = read(paths["HL10"]); rows = [f"{h}_{g}_{m}" for m in LAY for h in ("H10", "Lo10")]; assert cols[:97] == BN and cols[97:] and set(rows) == set(cols[97:]), cols[97:]
    p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for m in LAY:
        for h in ("H10", "Lo10"): r = f"{h}_{g}_{m}"; v[f"en{h}_{m}"] = (float(p0[r][1]), p1[r][1])
        v[f"enD_{m}"] = (v[f"enH10_{m}"][0] - v[f"enLo10_{m}"][0], v[f"enH10_{m}"][1] - v[f"enLo10_{m}"][1])
    return v
EN_ = enriched(); ENS = set(EN_); GRID = grid(); U2 = lineage().set_index(["id", "lineage"]); T = traits(); miss = []; failed = []
def table(V, extra):
    rows = []
    for (i, g), v in sorted(V.items()):
        r = dict(id=i, group=g, **extra(i, g))
        for q in sorted(v): r[q] = v[q][0]; r[q + "_se"] = jse(v[q][1])
        rows.append(r)
    return pd.DataFrame(rows)
def cls(i, g):
    u = U2.loc[(i, g)]; return "enriched" if (i, g) in ENS else ("non-enriched" if u.p1 >= .05 else "between")
VS = {}; H2 = {}
for i, g in GRID + [(t, g) for t in B14 for g in FIVE]:
    p = RUN/f"{i}__SPb_{g}.npz"
    if not p.exists(): (failed if Path(str(p).replace(".npz", ".FAILED.txt")).exists() else miss).append(p.name); continue
    VS[(i, g)], H2[(i, g)] = spb_values(p, g)
VL = {}
for i, g in EN_ + [(t, OWN[t]) for t in B14]:
    p = RUN/f"{i}__EAbL_{g}.npz"
    if not p.exists(): (failed if Path(str(p).replace(".npz", ".FAILED.txt")).exists() else miss).append(p.name); continue
    VL[(i, g)] = eabl_values(p, g)
P(f"\nSPb 값이 있는 쌍 {len(VS)}개(패널 {sum(i not in OWN for i, _ in VS)}, 14형질 {sum(i in OWN for i, _ in VS)}), EAbL {len(VL)}개; 실패(빈 블록) {len(failed)}개 {failed[:8]}; 없는 것 {len(miss)}개 {miss[:8]}")
assert not miss, "적합이 끝나지 않았다 — a03_fit.py fit을 먼저 돌린다"
VO = {(i, g): old_values(pair_paths(i, g), g) for i, g in EN_}; VO.update({(t, OWN[t]): old_values(bench_paths(t), OWN[t]) for t in B14}); P(f"기존 적합의 값 {len(VO)}쌍 (농축된 쌍 {len(EN_)} + 14형질)")
name = lambda i: EN[i] if i in OWN else T.trait[i]
ex_p = lambda i, g: dict(trait=name(i), set="bench" if i in OWN else "panel", cls=("own" if OWN[i] == g else "other") if i in OWN else cls(i, g), z_sel=float("nan") if i in OWN else float(U2.loc[(i, g)].z), h2=H2.get((i, g), float("nan")))
S = table(VS, ex_p); S.to_csv(RES/"a04_spb.csv", index=False); save_Q(VS, AA/"a04_spb.npz")
ex_o = lambda i, g: dict(trait=name(i), set="bench" if i in OWN else "panel")
table(VL, ex_o).to_csv(RES/"a04_eabl.csv", index=False); save_Q(VL, AA/"a04_eabl.npz"); table(VO, ex_o).to_csv(RES/"a04_old.csv", index=False); save_Q(VO, AA/"a04_old.npz")
P("패널 격자의 쌍: " + ", ".join(f"{k} {int(((S.set == 'panel') & (S.cls == k)).sum())}" for k in ("enriched", "non-enriched", "between")) + f"; z ≥ 4인 농축된 쌍 {int(((S.set == 'panel') & (S.cls == 'enriched') & (S.z_sel >= 4)).sum())}")
# ---------- 확인 5: 음성 대조와 손 계산 ----------
P("\n== 확인 (5) 음성 대조 (Z를 섞은 요약 통계): 더한 주석의 계수의 z = 계수 / jackknife s.e.")
neg = []; zmax = 0.0
for model, n_add in ((f"SPb_{NEGG}", 17), (f"EAbL_{NEGG}", 18)):
    cols, coef, pd_, h2 = read(RUN/f"NEG__{model}.npz"); zs = [(c, float(coef[j] / jse(pd_[:, j]))) for j, c in enumerate(cols) if j >= 97]; assert len(zs) == n_add; zmax = max(zmax, max(abs(z) for _, z in zs))
    s = f"  [{model}] h2 {h2:.4f}; " + "; ".join(f"{c} {z:+.2f}" for c, z in zs); P(s); neg.append(s)
s = f"  가장 큰 |z| = {zmax:.2f} — " + ("통과 (모두 3 미만)" if zmax < 3 else "기준(3 미만)을 넘음"); P(s); neg.append(s); (RES/"a04_neg.txt").write_text("\n".join(neg), encoding="utf-8")
i0, g0 = sorted(ENS)[len(ENS) // 2]; z = np.load(RUN/f"{i0}__SPb_{g0}.npz"); nm = [str(n) for n in z["names"]]; j = [k for k, n in enumerate(nm) if n.startswith(f"Sp_{g0}L2")][0]
sd = float(pd.read_parquet(AA/"annot_table.parquet", columns=[f"Sp_{g0}"])[f"Sp_{g0}"].to_numpy(np.float64).std()); h2 = float(re.search(r"Total Observed scale h2: ([\d.eE+-]+)", open(RUN/f"{i0}__SPb_{g0}.log", encoding="utf-8").read()).group(1))
Mh = sum(float(open(BL/"baselineLD_v2.2"/f"baselineLD.{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23)); hand = float(z["coef"][j]) * sd * Mh / h2; got = VS[(i0, g0)]["tau_Sp"][0]
P(f"  손 계산: {i0} {g0}의 τ*_Sp = 계수 {float(z['coef'][j]):.4e} × sd {sd:.6f} × M {Mh:,.0f} / h² {h2:.4f} = {hand:.8f}; 표의 값 {got:.8f} (차이 {abs(hand - got):.1e})"); assert abs(hand - got) < 1e-9 * max(1, abs(hand))
(RES/"a04_check.txt").write_text("\n".join(l for l in log if "확인" in l or "통과" in l or "손 계산" in l or "교차곱" in l), encoding="utf-8"); (RES/"a04_summary.txt").write_text("\n".join(log), encoding="utf-8")
