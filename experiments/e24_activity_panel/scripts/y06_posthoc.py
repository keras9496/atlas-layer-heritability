"""e24 y06: 같은 층위끼리의 비교 (사후 분석; 미리 정한 검정이 아니다). y05의 분류에는 쓰지 않는다.
 물음: y04와 y05에서 stromal만 대표 층위가 DNase다. stromal과 다른 묶음의 차이가 조직 묶음의 차이인지, DNase와 CAGE의 차이인지를 같은 층위끼리 견주어 본다.
 (1) 층위마다, 모든 묶음에서 같은 층위의 효과 τ*: 활성을 넣은 뒤의 평균 μ, 효과만의 평균 ν, R = μ/ν, 다섯 묶음이 같다는 Wald 검정, H7–H9와 같은 대비.
 (2) 층위마다, 모든 묶음에서 같은 층위의 δ(HL10의 H10 − Lo10): 평균과 Wald 검정.
 모형과 쌍(제외 후 102쌍)은 y04와 같다.
실행: python -I -X utf8 y06_posthoc.py
출력: results/y06_posthoc.csv, y06_posthoc.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from ylib import *
Z95 = 1.959963984540054; log = []; rows = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
CONTRASTS = [("H7", "stromal", ["myeloid", "lymphoid"]), ("H8", "liver", ["myeloid", "lymphoid"]), ("H9", "stromal", ["CNS_tissue"])]
V = load_V(YY/"y03_delete.npz"); EX = set(excluded()); MAIN = [p for p in sorted(V) if p[0] not in EX]
D = {}
for i, g in MAIN:
    h = load_tau(pair_paths(i, g)["HL10"]); D[(i, g)] = {l: (h[f"H10_{g}_{l}"][0] - h[f"Lo10_{g}_{l}"][0], h[f"H10_{g}_{l}"][1] - h[f"Lo10_{g}_{l}"][1]) for l in LAY}
for p in MAIN: assert abs(D[p][REP[p[1]]][0] - V[p]["delta"][0]) < 1e-12
P("사후 분석(미리 정한 검정이 아니다). 제외 후 쌍 102개, y04와 같은 가중 모형.")
for l in LAY:
    a = gm({p: V[p][f"e_{l}"] for p in V}, MAIN); b = gm({p: V[p][f"e0_{l}"] for p in V}, MAIN); d = gm({p: D[p][l] for p in D}, MAIN); G = a["groups"]
    P(f"\n== 모든 묶음에서 {l}의 효과 주석")
    for j, g in enumerate(G):
        se = jse(a["B"][:, j]); r = float(a["mu"][j] / b["mu"][j]); rs = jse(a["B"][:, j] / b["B"][:, j]); ds = jse(d["B"][:, j]); nlo = b["mu"][j] - Z95 * jse(b["B"][:, j])
        rows.append(dict(layer=l, group=g, n=a["n"][j], mu=float(a["mu"][j]), mu_se=se, mu_p=float(stats.norm.sf(a["mu"][j] / se)), nu=float(b["mu"][j]), nu_se=jse(b["B"][:, j]), R=r, R_se=rs, R_lo=r - Z95 * rs, R_hi=r + Z95 * rs, nu_ci_excludes_0=bool(nlo > 0), delta=float(d["mu"][j]), delta_se=ds, delta_p=float(stats.norm.sf(d["mu"][j] / ds))))
        P(f"   {KO[g]:9s} (쌍 {a['n'][j]:2d}) μ = {a['mu'][j]:+.2f} ± {se:.2f} (단측 P = {stats.norm.sf(a['mu'][j] / se):.1e}); ν = {b['mu'][j]:+.2f} ± {jse(b['B'][:, j]):.2f}; R = {r:+.2f} (95% 구간 {r - Z95 * rs:+.2f}–{r + Z95 * rs:+.2f}){'' if nlo > 0 else ' [ν의 구간이 0을 포함: R을 읽지 않는다]'}; δ = {d['mu'][j]:+.2f} ± {ds:.2f} (단측 P = {stats.norm.sf(d['mu'][j] / ds):.1e})")
    for nm, r in (("μ", a), ("δ", d)):
        Wd, df, pc, pf = wald(r["mu"], r["B"]); rows.append(dict(layer=l, group=f"wald_{'mu' if nm == 'μ' else 'delta'}", mu=Wd, mu_p=pc, p_F=pf)); P(f"   다섯 묶음의 {nm}가 같다: Wald = {Wd:.1f} (자유도 {df}), P = {pc:.1e} (F 근사 {pf:.1e})")
    for h, plus, minus in CONTRASTS:
        c = cvec(G, plus, minus); x = float(c @ a["mu"]); se = jse(a["B"] @ c); y = float(c @ d["mu"]); ys = jse(d["B"] @ c)
        rows.append(dict(layer=l, group=f"{h}: {plus} − mean({', '.join(minus)})", mu=x, mu_se=se, mu_p=float(stats.norm.sf(x / se)), delta=y, delta_se=ys, delta_p=float(stats.norm.sf(y / ys))))
        P(f"   {h}와 같은 대비({plus} − {', '.join(minus)}), 두 쪽 모두 {l}: μ {x:+.2f} ± {se:.2f} (단측 P = {stats.norm.sf(x / se):.1e}); δ {y:+.2f} ± {ys:.2f} (단측 P = {stats.norm.sf(y / ys):.1e})")
pd.DataFrame(rows).to_csv(RES/"y06_posthoc.csv", index=False); (RES/"y06_posthoc.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
