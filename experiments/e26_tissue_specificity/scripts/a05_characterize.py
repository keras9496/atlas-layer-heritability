"""e26 a05: 지도의 특성을 다섯 축으로 정리한다 (축 4의 유전체 특성표는 a01_annot.py props).
 가중 모형은 e22 w09·w10, e23–e25와 같다(alib.Model): 값 = 묶음 평균 + GWAS 효과 + 쌍 고유 효과 + 추정 오차, REML, 표준오차는 블록 jackknife. 합친 값 = 쌍이 8개 이상인 묶음의 평균을 같은 무게로 평균.
 축 1 (패널 격자 792쌍, SPb): 갈래 k ∈ {Sp, Md, Sh}의 τ*, q(SNP 하나의 몫), en(농축 배수)
        T1·T3 = 농축된 253쌍의 합친 값 M_k; 농축되지 않은 409쌍과 792쌍 전체의 같은 값
        T2    = y_ig = μ_g + β·E_ig + u_i + v_ig + e_ig (농축된 쌍과 농축되지 않은 쌍 662개; E = 농축 여부)의 β_k, 선택 z ≥ 4인 농축된 쌍만 쓴 β_k, β^(q)_Sp − β^(q)_Sh, GWAS 안의 단순 평균 차이
 축 2 (선택이 없는 대비): 14형질 × 다섯 묶음의 SPb. d_t(k) = 자기 묶음의 값 − 나머지 네 묶음의 평균; 14형질과 myeloid가 아닌 11형질의 평균(공동 jackknife)
        패널에서 분류가 있는 GWAS(BR, S, BI, LL): 분류에 맞는 묶음의 평균 − 나머지 묶음의 평균. 맞는 묶음은 CONC에 적은 대로다.
 축 3 (기존 적합): 14형질 × 세 층위의 ν(T3all) → μ(EAb) → δ(HL10), H10과 Lo10의 농축 배수; 패널 253쌍의 같은 농축 배수
 축 5 (EAbL): 세 층위의 합친 값 M_L, M_L / N, M_L / M, 묶음마다의 값, 중·저활성 구간의 τ*; 14형질의 값
 단계 (python -I -X utf8 a05_characterize.py check | main):
   check = 확인 4. 이 코드로 e25의 열두 묶음 합친 값(z05_supplementary.csv의 twelve)과 e22 w06_actbin.csv를 다시 낸다(차이 < 1e-6).
 출력: results/a05_check.txt | a05_axis1_groups.csv, a05_axis1_pooled.csv, a05_axis1_beta.csv, a05_axis2_matrix.csv, a05_axis2_contrast.csv, a05_axis3_bench.csv, a05_axis3_panel.csv, a05_axis5.csv, a05_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from alib import *
STAGE = sys.argv[1]; Z95 = 1.959963984540054; E25 = EXP.parent/"e25_layer_generality"; E22 = EXP.parent/"e22_benchmark14"
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def rec(rows, **kw):
    if "estimate" in kw and "se" in kw and kw["se"] == kw["se"] and kw["se"] > 0: kw["ci_lo"], kw["ci_hi"] = kw["estimate"] - Z95 * kw["se"], kw["estimate"] + Z95 * kw["se"]; kw["z"] = kw["estimate"] / kw["se"]; kw.setdefault("p_one_sided", float(stats.norm.sf(kw["z"])))
    rows.append(kw); return kw
def fmt(k, d=2): return f"{k['estimate']:+.{d}f} ± {k['se']:.{d}f}"
def fp(k): return f"{fmt(k)} (P = {k['p_one_sided']:.1e})"
def pooled(vals, q, pairs, groups=ALL12):
    """묶음 평균과 합친 값. (gm의 결과, 합친 값에 쓰는 묶음, (합친 값, delete 값))"""
    r = gm({p: vals[p][q] for p in pairs}, pairs, groups); G = r["groups"]; J = [g for g, n in zip(G, r["n"]) if n >= NMIN]; c = np.zeros(len(G)); c[[G.index(g) for g in J]] = 1 / len(J)
    return r, J, (float(c @ r["mu"]), r["B"] @ c)
VO = load_Q(AA/"a04_old.npz"); ENP = enriched(); EX = set(excluded())
if STAGE == "check":
    S = pd.read_csv(E25/"results"/"z05_supplementary.csv"); S = S[(S.set == "twelve") & S.group.isna() & S.stat.isin(["M", "N", "R", "Delta"])].set_index(["layer", "stat"]); worst = 0.0; assert len(S) == 12
    for l in LAY:
        o = {s: pooled(VO, f"{q}_{l}", ENP)[2] for s, q in (("M", "y"), ("N", "y0"), ("Delta", "d"))}; o["R"] = (o["M"][0] / o["N"][0], o["M"][1] / o["N"][1])
        for s, v in o.items(): worst = max(worst, abs(v[0] - S.loc[(l, s), "estimate"]), abs(jse(v[1]) - S.loc[(l, s), "se"]))
        P(f"확인 (4): {l} — 열두 묶음의 합친 값 M {o['M'][0]:+.4f}, N {o['N'][0]:+.4f}, R {o['R'][0]:+.4f}, Δ {o['Delta'][0]:+.4f}; 3z의 값과 표준오차, 지금까지 가장 큰 차이 {worst:.1e}")
    W6 = pd.read_csv(E22/"results"/"w06_actbin.csv"); assert len(W6) == 14; w2 = 0.0
    for r in W6.itertuples(): v = VO[(r.trait, r.group)]; assert r.group == OWN[r.trait]; w2 = max(w2, abs(v[f"y_{r.layer}"][0] - r.bins), abs(jse(v[f"y_{r.layer}"][1]) - r.bins_se), abs(v[f"y0_{r.layer}"][0] - r.effect_only))
    P(f"확인 (4): e22 w06_actbin.csv의 14형질 — 효과만 모형의 τ*, 활성 구간을 넣은 뒤의 τ*와 표준오차, 가장 큰 차이 {w2:.1e}")
    assert max(worst, w2) < 1e-6, "집계의 재현 실패 — 멈춘다"; P("통과"); (RES/"a05_check.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr); sys.exit(0)
assert STAGE == "main"
VS = load_Q(AA/"a04_spb.npz"); VL = load_Q(AA/"a04_eabl.npz"); SP = pd.read_csv(RES/"a04_spb.csv"); PAN = SP[SP.set == "panel"]; T = traits()
cl = {(r.id, r.group): r.cls for r in PAN.itertuples()}; zs = {(r.id, r.group): r.z_sel for r in PAN.itertuples()}
EN_ = sorted(p for p, c in cl.items() if c == "enriched"); NE = sorted(p for p, c in cl.items() if c == "non-enriched"); ALLP = sorted(cl); EN4 = [p for p in EN_ if zs[p] >= 4]
assert EN_ == sorted(ENP) and len(NE) == 409 and len(ALLP) == 792 and len(EN4) == 98, (len(EN_), len(NE), len(ALLP), len(EN4))
MEAS = {"tau": "τ*", "q": "q", "en": "농축 배수"}
# =====================================================================================================================
P("== 축 1. 패널 격자에서 DNase 효과 주석의 고유(Sp, c ≤ 3)·중간(Md, 4–7)·공유(Sh, c ≥ 8) 갈래 (SPb: CAGE·H3K27ac 효과와 활성 네 구간 × 세 층위를 함께 넣은 모형)")
g1 = []; p1 = []; b1 = []; POOL = {}
for tag, pairs, title in (("enriched", EN_, "농축된 쌍 253개"), ("non-enriched", NE, "농축되지 않은 쌍 409개"), ("grid", ALLP, "격자 전체 792쌍")):
    P(f"\n-- {title}")
    for m in MEAS:
        for k in CLS + (["L5"] if m != "tau" else []):
            q = f"{m}_{k}"; r, J, M = pooled(VS, q, pairs); POOL[(tag, q)] = M; med = float(np.median([VS[p][q][0] for p in pairs]))
            for j, g in enumerate(r["groups"]): rec(g1, set=tag, measure=m, cls=k, group=g, n=r["n"][j], estimate=float(r["mu"][j]), se=jse(r["B"][:, j]))
            kk = rec(p1, set=tag, measure=m, cls=k, stat="M", n_groups=len(J), n_pairs=len(pairs), n_gwas=r["n_gwas"], estimate=M[0], se=jse(M[1]), median=med, sd_gwas=r["tau"], sd_pair=r["sigma"])
            P(f"   {MEAS[m]:6s} {k:3s}: 합친 값({len(J)}묶음) = {fp(kk)}; 쌍의 중앙값 {med:+.2f}")
    for m in ("tau", "q", "en"):
        a, b = POOL[(tag, f"{m}_Sp")], POOL[(tag, f"{m}_Sh")]; kk = rec(p1, set=tag, measure=m, cls="Sp − Sh", stat="difference", estimate=a[0] - b[0], se=jse(a[1] - b[1])); P(f"   {MEAS[m]} Sp − Sh = {fmt(kk)} (양측 P = {2 * stats.norm.sf(abs(kk['z'])):.1e})")
P("\n-- 묶음마다 (농축된 쌍; τ*와 q)")
G1 = pd.DataFrame(g1)
for g in ALL12:
    d = G1[(G1.set == "enriched") & (G1.group == g)].set_index(["measure", "cls"])
    if len(d): P(f"   {KO[g]:16s} (쌍 {int(d.n.iloc[0]):2d}) τ*: " + ", ".join(f"{k} {d.loc[('tau', k), 'estimate']:+.2f}±{d.loc[('tau', k), 'se']:.2f}" for k in CLS) + " | q: " + ", ".join(f"{k} {d.loc[('q', k), 'estimate']:+.1f}±{d.loc[('q', k), 'se']:.1f}" for k in CLS))
P("\n-- T2: 같은 GWAS와 같은 묶음을 맞춘 뒤 농축된 쌍이 농축되지 않은 쌍보다 큰 정도 β (농축된 쌍은 같은 GWAS에서 M1_<g>로 골랐다. 선택이 없는 축 2와 함께 읽는다)")
BET = {}
for tag, en in (("all enriched", EN_), ("z ≥ 4", EN4)):
    pairs = sorted(en + NE); E = {p: float(cl[p] == "enriched") for p in pairs}
    for m in ("tau", "q"):
        for k in CLS:
            r = gm({p: VS[p][f"{m}_{k}"] for p in pairs}, pairs, ALL12, extra=E); assert r["groups"][-1] == "extra"; BET[(tag, m, k)] = (float(r["mu"][-1]), r["B"][:, -1])
            kk = rec(b1, set=tag, measure=m, cls=k, stat="beta", n_pairs=len(pairs), n_enriched=len(en), n_gwas=r["n_gwas"], estimate=BET[(tag, m, k)][0], se=jse(BET[(tag, m, k)][1])); P(f"   [{tag:12s}; 쌍 {len(pairs)}] {MEAS[m]:3s} β_{k} = {fp(kk)}")
        a, b = BET[(tag, m, "Sp")], BET[(tag, m, "Sh")]; kk = rec(b1, set=tag, measure=m, cls="Sp − Sh", stat="beta difference", estimate=a[0] - b[0], se=jse(a[1] - b[1])); P(f"   [{tag:12s}] {MEAS[m]} β_Sp − β_Sh = {fp(kk)}")
    ids = sorted({i for i, _ in en} & {i for i, _ in NE})
    for m in ("tau", "q"):
        D = {}
        for k in CLS:
            v = [(np.mean([VS[p][f"{m}_{k}"][0] for p in en if p[0] == i]) - np.mean([VS[p][f"{m}_{k}"][0] for p in NE if p[0] == i]), np.mean([VS[p][f"{m}_{k}"][1] for p in en if p[0] == i], 0) - np.mean([VS[p][f"{m}_{k}"][1] for p in NE if p[0] == i], 0)) for i in ids]
            D[k] = (float(np.mean([x[0] for x in v])), np.mean([x[1] for x in v], 0)); kk = rec(b1, set=tag, measure=m, cls=k, stat="within-GWAS simple difference", n_gwas=len(ids), estimate=D[k][0], se=jse(D[k][1]), n_positive=int(sum(x[0] > 0 for x in v)))
            P(f"   [{tag:12s}] GWAS 안의 단순 평균 차이(GWAS {len(ids)}개) {MEAS[m]:3s} {k}: {fp(kk)}; 양수인 GWAS {kk['n_positive']}개")
        kk = rec(b1, set=tag, measure=m, cls="Sp − Sh", stat="within-GWAS simple difference", n_gwas=len(ids), estimate=D["Sp"][0] - D["Sh"][0], se=jse(D["Sp"][1] - D["Sh"][1])); P(f"   [{tag:12s}] 단순 평균 차이의 Sp − Sh ({MEAS[m]}): {fp(kk)}")
pd.DataFrame(g1).to_csv(RES/"a05_axis1_groups.csv", index=False); pd.DataFrame(p1).to_csv(RES/"a05_axis1_pooled.csv", index=False); pd.DataFrame(b1).to_csv(RES/"a05_axis1_beta.csv", index=False)
# =====================================================================================================================
P("\n== 축 2. 선택이 없는 대비: 14형질 × 다섯 묶음의 SPb (자기 묶음은 e22와 같은 배정)")
m2 = []; c2 = []
for t in B14:
    for g in FIVE:
        r = dict(trait=t, name=EN[t], group=g, own=OWN[t] == g)
        for q in ("tau_Sp", "tau_Md", "tau_Sh", "q_Sp", "q_Md", "q_Sh", "q_L5", "en_Sp", "en_Md", "en_Sh", "en_L5"): r[q] = VS[(t, g)][q][0]; r[q + "_se"] = jse(VS[(t, g)][q][1])
        m2.append(r)
M2 = pd.DataFrame(m2); M2.to_csv(RES/"a05_axis2_matrix.csv", index=False)
for q, lab in (("q_Sp", "고유 갈래의 q"), ("q_Sh", "공유 갈래의 q"), ("tau_Sp", "고유 갈래의 τ*"), ("tau_Sh", "공유 갈래의 τ*")):
    P(f"\n-- {lab} (값 / 표준오차 = z; *는 자기 묶음)"); P("   " + " " * 22 + "".join(f"{KO[g]:>18s}" for g in FIVE))
    for t in B14:
        d = M2[M2.trait == t].set_index("group"); P(f"   {EN[t]:22s}" + "".join(f"{d.loc[g, q]:+8.2f} ({d.loc[g, q] / d.loc[g, q + '_se']:+5.1f}){'*' if OWN[t] == g else ' '}" for g in FIVE))
P("\n-- d_t = 자기 묶음의 값 − 나머지 네 묶음의 평균; 형질에 걸친 단순 평균과 역분산 가중 평균(공동 jackknife)")
SETS = {"14 traits": B14, "11 non-myeloid traits": [t for t in B14 if OWN[t] != "myeloid"], "3 myeloid traits": [t for t in B14 if OWN[t] == "myeloid"]}; DT = {}
for q in ("tau_Sp", "tau_Md", "tau_Sh", "q_Sp", "q_Md", "q_Sh", "q_L5", "en_Sp", "en_Sh"):
    for t in B14:
        o = [g for g in FIVE if g != OWN[t]]; a = VS[(t, OWN[t])][q]; DT[(q, t)] = (a[0] - np.mean([VS[(t, g)][q][0] for g in o]), a[1] - np.mean([VS[(t, g)][q][1] for g in o], 0))
        rec(c2, contrast="own − mean of other four", quantity=q, trait=t, own=OWN[t], estimate=float(DT[(q, t)][0]), se=jse(DT[(q, t)][1]), own_is_max=bool(VS[(t, OWN[t])][q][0] == max(VS[(t, g)][q][0] for g in FIVE)))
    for name, ts in SETS.items():
        e = float(np.mean([DT[(q, t)][0] for t in ts])); dv = np.mean([DT[(q, t)][1] for t in ts], 0); kk = rec(c2, contrast="own − mean of other four", quantity=q, trait=f"mean: {name}", estimate=e, se=jse(dv), n_positive=int(sum(DT[(q, t)][0] > 0 for t in ts)), n_own_max=int(sum(VS[(t, OWN[t])][q][0] == max(VS[(t, g)][q][0] for g in FIVE) for t in ts)), n=len(ts))
        iv = ivw([DT[(q, t)] for t in ts]); ki = rec(c2, contrast="own − mean of other four", quantity=q, trait=f"ivw mean: {name}", estimate=iv[0], se=jse(iv[1]), n=len(ts))
        P(f"   {q:7s} [{name:22s}] 단순 평균 {fp(kk)}; 역분산 가중 {fp(ki)}; 양수 {kk['n_positive']}/{len(ts)}, 자기 묶음이 다섯 가운데 가장 큰 형질 {kk['n_own_max']}/{len(ts)}")
for m in ("tau", "q"):
    for name, ts in SETS.items():
        a = (np.mean([DT[(f"{m}_Sp", t)][0] for t in ts]), np.mean([DT[(f"{m}_Sp", t)][1] for t in ts], 0)); b = (np.mean([DT[(f"{m}_Sh", t)][0] for t in ts]), np.mean([DT[(f"{m}_Sh", t)][1] for t in ts], 0))
        kk = rec(c2, contrast="(own − others) Sp − Sh", quantity=m, trait=f"mean: {name}", estimate=float(a[0] - b[0]), se=jse(a[1] - b[1])); P(f"   {MEAS[m]} d(Sp) − d(Sh) [{name}]: {fp(kk)}")
P("   형질마다 d_t (q): " + "; ".join(f"{EN[t]} Sp {DT[('q_Sp', t)][0]:+.1f} (z {DT[('q_Sp', t)][0] / jse(DT[('q_Sp', t)][1]):+.1f}), Sh {DT[('q_Sh', t)][0]:+.1f} (z {DT[('q_Sh', t)][0] / jse(DT[('q_Sh', t)][1]):+.1f})" for t in B14))
CONC = {"BR": ["CNS_tissue", "neural_cells"], "S": ["stromal"], "BI": ["lymphoid", "myeloid"], "LL": ["liver"]}      # 분류에 맞는 묶음
ids = sorted({i for i, _ in ALLP}); CLSS = {i: T.group[i] for i in ids}; P("\n-- 패널에서 분류가 있는 GWAS: 분류에 맞는 묶음의 평균 − 나머지 묶음의 평균 (열두 묶음 모두, 선택 없음). 분류: " + ", ".join(f"{c} {sum(v == c for v in CLSS.values())}" for c in ("BR", "S", "BI", "LL", "U")) + "; 맞는 묶음: " + "; ".join(f"{c} → {', '.join(v)}" for c, v in CONC.items()))
for q in ("tau_Sp", "tau_Sh", "q_Sp", "q_Md", "q_Sh", "q_L5"):
    D = {}
    for i in ids:
        if CLSS[i] not in CONC: continue
        c = CONC[CLSS[i]]; o = [g for g in ALL12 if g not in c]; D[i] = (np.mean([VS[(i, g)][q][0] for g in c]) - np.mean([VS[(i, g)][q][0] for g in o]), np.mean([VS[(i, g)][q][1] for g in c], 0) - np.mean([VS[(i, g)][q][1] for g in o], 0))
        rec(c2, contrast="concordant − other groups (panel)", quantity=q, trait=i, own=CLSS[i], estimate=float(D[i][0]), se=jse(D[i][1]))
    for name, ts in [("all classified", sorted(D))] + [(c, [i for i in sorted(D) if CLSS[i] == c]) for c in CONC]:
        if not ts: continue
        e = float(np.mean([D[i][0] for i in ts])); dv = np.mean([D[i][1] for i in ts], 0); kk = rec(c2, contrast="concordant − other groups (panel)", quantity=q, trait=f"mean: {name}", estimate=e, se=jse(dv), n=len(ts), n_positive=int(sum(D[i][0] > 0 for i in ts)))
        iv = ivw([D[i] for i in ts]) if len(ts) > 1 else D[ts[0]]; ki = rec(c2, contrast="concordant − other groups (panel)", quantity=q, trait=f"ivw mean: {name}", estimate=float(iv[0]), se=jse(iv[1]), n=len(ts))
        P(f"   {q:7s} [{name:14s} GWAS {len(ts):2d}] 단순 평균 {fp(kk)}; 역분산 가중 {fp(ki)}; 양수 {kk['n_positive']}/{len(ts)}")
pd.DataFrame(c2).to_csv(RES/"a05_axis2_contrast.csv", index=False)
# =====================================================================================================================
P("\n== 축 3. 기존 적합: 14형질 × 세 층위의 ν(효과만) → μ(활성 네 구간을 넣은 뒤) → δ(활성을 맞춘 반분의 차이), H10과 Lo10의 농축 배수")
r3 = []
for t in B14:
    v = VO[(t, OWN[t])]
    for l in LAY:
        r = dict(trait=t, name=EN[t], group=OWN[t], layer=l)
        for s, q in (("nu", f"y0_{l}"), ("mu", f"y_{l}"), ("delta", f"d_{l}"), ("en_H10", f"enH10_{l}"), ("en_Lo10", f"enLo10_{l}"), ("en_diff", f"enD_{l}")): r[s] = v[q][0]; r[s + "_se"] = jse(v[q][1]); r[s + "_z"] = r[s] / r[s + "_se"]
        r["R"] = r["mu"] / r["nu"]; r3.append(r)
R3_ = pd.DataFrame(r3); R3_.to_csv(RES/"a05_axis3_bench.csv", index=False)
for l in LAY:
    P(f"\n-- {l}"); d = R3_[R3_.layer == l]
    for r in d.itertuples(): P(f"   {r.name:22s} {KO[r.group]:9s} ν {r.nu:+.2f}±{r.nu_se:.2f} | μ {r.mu:+.2f}±{r.mu_se:.2f} (z {r.mu_z:+.1f}) | δ {r.delta:+.2f}±{r.delta_se:.2f} (z {r.delta_z:+.1f}) | 농축 배수 H10 {r.en_H10:.1f}±{r.en_H10_se:.1f}, Lo10 {r.en_Lo10:.1f}±{r.en_Lo10_se:.1f}, 차이 {r.en_diff:+.1f}±{r.en_diff_se:.1f}")
    P(f"   세기: μ의 z > 1.645인 형질 {int((d.mu_z > 1.645).sum())}/14, δ의 z > 1.645인 형질 {int((d.delta_z > 1.645).sum())}/14, ν의 z > 1.645 {int((d.nu_z > 1.645).sum())}/14; H10의 농축 배수가 Lo10보다 큰 형질 {int((d.en_diff > 0).sum())}/14; 중앙값 H10 {d.en_H10.median():.1f}, Lo10 {d.en_Lo10.median():.1f}")
    for name, ts in SETS.items():
        o = {s: ivw([VO[(t, OWN[t])][f"{q}_{l}"] for t in ts]) for s, q in (("mu", "y"), ("nu", "y0"), ("delta", "d"), ("en_H10", "enH10"), ("en_Lo10", "enLo10"), ("en_diff", "enD"))}
        P(f"   역분산 가중 평균 [{name}]: " + ", ".join(f"{s} {o[s][0]:+.2f}±{jse(o[s][1]):.2f}" for s in o))
P("\n-- 패널의 농축된 253쌍: 활성이 같은 상위 10% 안에서 효과가 큰 절반(H10)과 작은 절반(Lo10)의 농축 배수 (가중 모형의 합친 값과 쌍의 중앙값)")
r3p = []
for l in LAY:
    o = {}
    for s, q in (("en_H10", f"enH10_{l}"), ("en_Lo10", f"enLo10_{l}"), ("en_diff", f"enD_{l}")):
        r, J, M = pooled(VO, q, ENP); o[s] = rec(r3p, layer=l, stat=s, group="pooled", n_groups=len(J), estimate=M[0], se=jse(M[1]), median=float(np.median([VO[p][q][0] for p in ENP])))
        for j, g in enumerate(r["groups"]): rec(r3p, layer=l, stat=s, group=g, n=r["n"][j], estimate=float(r["mu"][j]), se=jse(r["B"][:, j]), median=float(np.median([VO[p][q][0] for p in ENP if p[1] == g])))
    P(f"   {l:8s} H10 {fmt(o['en_H10'])} (중앙값 {o['en_H10']['median']:.1f}); Lo10 {fmt(o['en_Lo10'])} (중앙값 {o['en_Lo10']['median']:.1f}); 차이 {fp(o['en_diff'])}")
D3 = pd.DataFrame(r3p); D3.to_csv(RES/"a05_axis3_panel.csv", index=False)
P("   묶음마다 DNase의 농축 배수 (H10 / Lo10): " + "; ".join(f"{KO[g]} {D3[(D3.layer == 'DNASE') & (D3.stat == 'en_H10') & (D3.group == g)].estimate.iloc[0]:.1f} / {D3[(D3.layer == 'DNASE') & (D3.stat == 'en_Lo10') & (D3.group == g)].estimate.iloc[0]:.1f}" for g in ALL12 if len(D3[(D3.group == g)])))
# =====================================================================================================================
P("\n== 축 5. 활성 통제의 범위: EAbL = EAb + DNase 활성 백분위 0.60–0.80, 0.40–0.60, 0.20–0.40의 세 구간 (농축된 253쌍)")
r5 = []; assert sorted(p for p in VL if p[0] not in OWN) == sorted(ENP)
for l in LAY:
    fits = {s: pooled(VL if s == "ML" else VO, q, ENP) for s, q in (("ML", f"yL_{l}"), ("M", f"y_{l}"), ("N", f"y0_{l}"))}; ML, M, N = (fits[s][2] for s in ("ML", "M", "N")); J = fits["ML"][1]
    k = {"M_L": rec(r5, layer=l, group="pooled", stat="M_L", n_groups=len(J), estimate=ML[0], se=jse(ML[1])), "M": rec(r5, layer=l, group="pooled", stat="M", estimate=M[0], se=jse(M[1])), "N": rec(r5, layer=l, group="pooled", stat="N", estimate=N[0], se=jse(N[1])),
         "M_L/N": rec(r5, layer=l, group="pooled", stat="M_L/N", estimate=ML[0] / N[0], se=jse(ML[1] / N[1])), "M_L/M": rec(r5, layer=l, group="pooled", stat="M_L/M", estimate=ML[0] / M[0], se=jse(ML[1] / M[1])), "M_L − M": rec(r5, layer=l, group="pooled", stat="M_L − M", estimate=ML[0] - M[0], se=jse(ML[1] - M[1]))}
    P(f"   {l:8s} M_L = {fp(k['M_L'])}; M(EAb) = {fmt(k['M'])}; N(효과만) = {fmt(k['N'])}; M_L/N = {k['M_L/N']['estimate']:+.2f} ({k['M_L/N']['ci_lo']:+.2f}–{k['M_L/N']['ci_hi']:+.2f}); M_L/M = {k['M_L/M']['estimate']:+.2f} ({k['M_L/M']['ci_lo']:+.2f}–{k['M_L/M']['ci_hi']:+.2f}); M_L − M = {fmt(k['M_L − M'])}")
    a, b, c = fits["ML"][0], fits["M"][0], fits["N"][0]; assert a["groups"] == b["groups"] == c["groups"]
    for j, g in enumerate(a["groups"]):
        rec(r5, layer=l, group=g, stat="mu_L", n=a["n"][j], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); rec(r5, layer=l, group=g, stat="mu", n=a["n"][j], estimate=float(b["mu"][j]), se=jse(b["B"][:, j])); rec(r5, layer=l, group=g, stat="nu", n=a["n"][j], estimate=float(c["mu"][j]), se=jse(c["B"][:, j]))
        rec(r5, layer=l, group=g, stat="mu_L − mu", n=a["n"][j], estimate=float(a["mu"][j] - b["mu"][j]), se=jse(a["B"][:, j] - b["B"][:, j]))
    if l != "H3K27ac": P("      묶음마다 μ_L (괄호는 EAb의 μ): " + "; ".join(f"{KO[g]} {a['mu'][j]:+.2f}±{jse(a['B'][:, j]):.2f} ({b['mu'][j]:+.2f})" for j, g in enumerate(a["groups"])))
P("   활성 구간의 τ* (EAbL; 합친 값): ")
for q, lab in (("ab1", "AB1 DNase ≥ 0.99"), ("ab2", "AB2 0.95–0.99"), ("ab3", "AB3 0.90–0.95"), ("ab4", "AB4 0.80–0.90"), ("lo1", "ABlo1 0.60–0.80"), ("lo2", "ABlo2 0.40–0.60"), ("lo3", "ABlo3 0.20–0.40")):
    r, J, M = pooled(VL, q, ENP); kk = rec(r5, layer="DNASE", group="pooled", stat=q, estimate=M[0], se=jse(M[1])); P(f"      {lab:18s} {fp(kk)}")
    for j, g in enumerate(r["groups"]): rec(r5, layer="DNASE", group=g, stat=q, n=r["n"][j], estimate=float(r["mu"][j]), se=jse(r["B"][:, j]))
P("\n-- 14형질의 자기 묶음 (DNase와 CAGE: 효과만 ν → EAb μ → EAbL μ_L)")
for t in B14:
    a, o = VL[(t, OWN[t])], VO[(t, OWN[t])]
    for l in LAY: rec(r5, layer=l, group=OWN[t], stat="bench mu_L", trait=t, estimate=a[f"yL_{l}"][0], se=jse(a[f"yL_{l}"][1]), mu=o[f"y_{l}"][0], mu_se=jse(o[f"y_{l}"][1]), nu=o[f"y0_{l}"][0])
    P(f"   {EN[t]:22s} {KO[OWN[t]]:9s} DNase {o['y0_DNASE'][0]:+.2f} → {o['y_DNASE'][0]:+.2f}±{jse(o['y_DNASE'][1]):.2f} → {a['yL_DNASE'][0]:+.2f}±{jse(a['yL_DNASE'][1]):.2f} | CAGE {o['y0_CAGE'][0]:+.2f} → {o['y_CAGE'][0]:+.2f}±{jse(o['y_CAGE'][1]):.2f} → {a['yL_CAGE'][0]:+.2f}±{jse(a['yL_CAGE'][1]):.2f} | ABlo1–3 " + ", ".join(f"{a[q][0]:+.2f}" for q in ("lo1", "lo2", "lo3")))
for name, ts in SETS.items():
    for l in ("DNASE", "CAGE"):
        x = ivw([VL[(t, OWN[t])][f"yL_{l}"] for t in ts]); y = ivw([VO[(t, OWN[t])][f"y_{l}"] for t in ts]); kk = rec(r5, layer=l, group=name, stat="bench ivw mu_L", estimate=x[0], se=jse(x[1])); k2 = rec(r5, layer=l, group=name, stat="bench ivw mu", estimate=y[0], se=jse(y[1]))
        P(f"   역분산 가중 평균 [{name}] {l}: EAbL {fp(kk)}; EAb {fp(k2)}")
pd.DataFrame(r5).to_csv(RES/"a05_axis5.csv", index=False)
(RES/"a05_summary.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
