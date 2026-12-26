"""e25 z05: 층위마다의 묶음 평균, 합친 값, 층위 사이의 유지율 차이, 보조 분석.
 가중 모형은 e22 w09·w10, e23, e24와 같다(zzlib.Model): 값 = 묶음 평균 + GWAS 효과 + 쌍 고유 효과 + 추정 오차, REML, 표준오차는 블록 jackknife.
 층위 l마다: μ_l,g = y_l의 묶음 평균(활성 네 구간을 넣은 뒤의 효과 τ*), ν_l,g = y0_l의 묶음 평균(효과만), δ_l,g = d_l의 묶음 평균(활성을 맞춘 반분의 차이).
 합친 값(쌍이 8개 이상인 묶음의 묶음 평균을 같은 무게로 평균): M_l, N_l, R_l = M_l / N_l, Δ_l. 층위 차이 = R_DNASE − R_CAGE (같은 delete 값에서).
 단계 (python -I -X utf8 z05_tests.py check | main):
   check = e24 y06_posthoc.csv의 값(다섯 묶음의 층위마다 μ, ν, δ와 표준오차)을 이 코드로 다시 낸다(차이 < 1e-6).
   main  = 제외 후 쌍(주 분석)과 171쌍 전체, 그리고 보조 분석.
 출력: results/z05_check.txt | z05_groups.csv, z05_pooled.csv, z05_contrasts.csv, z05_supplementary.csv, z05_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from zzlib import *
STAGE = sys.argv[1]; Z95 = 1.959963984540054
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
EX = set(excluded())
if STAGE == "check":
    Y6 = pd.read_csv(E24/"results"/"y06_posthoc.csv"); Y6 = Y6[Y6.group.isin(FIVE)].set_index(["layer", "group"]); MAIN5 = [p for p in pairs5() if p[0] not in EX]; assert len(MAIN5) == 102
    V5 = {p: values(pair_paths(*p), p[1]) for p in MAIN5}; worst = 0.0
    for l in LAY:
        for q, col in ((f"y_{l}", "mu"), (f"y0_{l}", "nu"), (f"d_{l}", "delta")):
            r = gm({p: V5[p][q] for p in V5}, MAIN5, FIVE)
            for j, g in enumerate(r["groups"]): worst = max(worst, abs(r["mu"][j] - Y6.loc[(l, g), col]), abs(jse(r["B"][:, j]) - Y6.loc[(l, g), col + "_se"]))
        P(f"확인: {l} — 다섯 묶음의 μ, ν, δ와 표준오차, 지금까지 가장 큰 차이 {worst:.1e}")
    assert worst < 1e-6, "집계의 재현 실패 — 멈춘다"; P("통과"); (RES/"z05_check.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr); sys.exit(0)
assert STAGE == "main"
V = load_V(ZZ/"z04_delete.npz"); V5 = load_V(ZZ/"z04_delete5.npz"); ALL = sorted(V); MAIN = [p for p in ALL if p[0] not in EX]; MAIN5 = [p for p in sorted(V5) if p[0] not in EX]
OLD = {i for i, _ in MAIN5}; TOP = top_group()
grow = []; prow = []; crow = []; srow = []
def ci(d, se): return d - Z95 * se, d + Z95 * se
def rec(rows, **kw):
    if "estimate" in kw and "se" in kw and kw["se"] == kw["se"] and kw["se"] > 0: kw["ci_lo"], kw["ci_hi"] = ci(kw["estimate"], kw["se"]); kw.setdefault("p_one_sided", float(stats.norm.sf(kw["estimate"] / kw["se"])))
    rows.append(kw); return kw
def fmt(k, d=2): return f"{k['estimate']:+.{d}f} ± {k['se']:.{d}f}"
def analysis(vals, pairs, groups, tag, title, rows_g=grow, rows_p=prow, rows_c=crow, verbose=True):
    """층위마다의 묶음 평균과 합친 값. 돌려주는 것: 합친 값의 사전 {(층위, 이름): (값, delete 값)}"""
    P(title); fit = {l: {q: gm({p: vals[p][f"{q}_{l}"] for p in pairs}, pairs, groups) for q in ("y", "y0", "d")} for l in LAY}
    a0 = fit[LAY[0]]["y"]; G = a0["groups"]; n = dict(zip(G, a0["n"])); J = [g for g in G if n[g] >= NMIN]; ix = [G.index(g) for g in J]; c = np.zeros(len(G)); c[ix] = 1 / len(J)
    P(f"  [{tag}] 쌍 {len(pairs)}개, GWAS {a0['n_gwas']}개, 묶음 {len(G)}개; 합친 값에 쓰는 묶음({NMIN}쌍 이상) {len(J)}개: {', '.join(KO[g] for g in J)}" + (f"; 빼는 묶음: {', '.join(KO[g] + ' ' + str(n[g]) + '쌍' for g in G if g not in J)}" if len(J) < len(G) else ""))
    out = {}
    for l in LAY:
        a, b, d = fit[l]["y"], fit[l]["y0"], fit[l]["d"]; assert a["groups"] == b["groups"] == d["groups"] == G
        if verbose: P(f"  -- {l}: 모형의 표준편차 y는 GWAS {a['tau']:.2f}, 쌍 {a['sigma']:.2f}; y0는 GWAS {b['tau']:.2f}, 쌍 {b['sigma']:.2f}")
        for j, g in enumerate(G):
            km = rec(rows_g, set=tag, layer=l, group=g, stat="mu", n=n[g], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); kn = rec(rows_g, set=tag, layer=l, group=g, stat="nu", n=n[g], estimate=float(b["mu"][j]), se=jse(b["B"][:, j]))
            kr = rec(rows_g, set=tag, layer=l, group=g, stat="R", n=n[g], estimate=float(a["mu"][j] / b["mu"][j]), se=jse(a["B"][:, j] / b["B"][:, j])); kd = rec(rows_g, set=tag, layer=l, group=g, stat="delta", n=n[g], estimate=float(d["mu"][j]), se=jse(d["B"][:, j]))
            if verbose: P(f"     {KO[g]:16s} (쌍 {n[g]:2d}) μ = {fmt(km)} (단측 P = {km['p_one_sided']:.1e}); ν = {fmt(kn)}; R = {kr['estimate']:+.2f} (95% 구간 {kr['ci_lo']:+.2f}–{kr['ci_hi']:+.2f}); δ = {fmt(kd)} (단측 P = {kd['p_one_sided']:.1e})")
        M = (float(c @ a["mu"]), a["B"] @ c); N = (float(c @ b["mu"]), b["B"] @ c); Rr = (M[0] / N[0], M[1] / N[1]); Dl = (float(c @ d["mu"]), d["B"] @ c); out[l] = dict(M=M, N=N, R=Rr, Delta=Dl)
        k = {s: rec(rows_p, set=tag, layer=l, stat=s, n_groups=len(J), n_pairs=sum(n[g] for g in J), estimate=v[0], se=jse(v[1])) for s, v in out[l].items()}
        P(f"     합친 값 [{l}]: M = {fmt(k['M'])} (단측 P = {k['M']['p_one_sided']:.1e}); N = {fmt(k['N'])}; R = {k['R']['estimate']:+.2f} ± {k['R']['se']:.2f} (95% 구간 {k['R']['ci_lo']:+.2f}–{k['R']['ci_hi']:+.2f}); Δ = {fmt(k['Delta'])} (단측 P = {k['Delta']['p_one_sided']:.1e})")
        for s, r in (("mu", a), ("delta", d)):
            Wd, df, pc, pf = wald(r["mu"][ix], r["B"][:, ix]); rows_c.append(dict(set=tag, contrast=f"equality of group means ({s}), {l}", layer=l, estimate=Wd, df=df, p=pc, p_F=pf))
            if verbose: P(f"     묶음 {len(J)}개의 {'μ' if s == 'mu' else 'δ'}가 같다 [{l}]: Wald = {Wd:.1f} (자유도 {df}), P = {pc:.1e} (F 근사 {pf:.1e})")
    x = out["DNASE"]["R"]; y = out["CAGE"]["R"]; k = rec(rows_c, set=tag, contrast="L3: R_DNASE − R_CAGE (pooled)", estimate=x[0] - y[0], se=jse(x[1] - y[1])); P(f"  층위 차이: R_DNASE − R_CAGE = {fmt(k)} (95% 구간 {k['ci_lo']:+.2f}–{k['ci_hi']:+.2f}; 단측 P = {k['p_one_sided']:.1e})")
    x = out["DNASE"]["Delta"]; y = out["CAGE"]["Delta"]; k = rec(rows_c, set=tag, contrast="Δ_DNASE − Δ_CAGE (pooled)", estimate=x[0] - y[0], se=jse(x[1] - y[1])); P(f"  둘째 통제의 층위 차이: Δ_DNASE − Δ_CAGE = {fmt(k)} (단측 P = {k['p_one_sided']:.1e})")
    for j, g in enumerate(G):
        fa, fb, fc, fd = fit["DNASE"]["y"], fit["DNASE"]["y0"], fit["CAGE"]["y"], fit["CAGE"]["y0"]; e = float(fa["mu"][j] / fb["mu"][j] - fc["mu"][j] / fd["mu"][j]); dv = fa["B"][:, j] / fb["B"][:, j] - fc["B"][:, j] / fd["B"][:, j]
        rec(rows_c, set=tag, contrast="R_DNASE − R_CAGE (group)", group=g, n=n[g], estimate=e, se=jse(dv))
    if verbose: P("  묶음마다 R_DNASE − R_CAGE: " + "; ".join(f"{KO[r['group']]} {r['estimate']:+.2f} ({r['ci_lo']:+.2f}–{r['ci_hi']:+.2f})" for r in rows_c if r.get("set") == tag and r["contrast"] == "R_DNASE − R_CAGE (group)"))
    return fit, J
P("== 주 분석: 제외 후 쌍 (μ = 활성 네 구간을 넣은 뒤의 효과 τ*의 묶음 평균, ν = 효과만 넣은 모형의 같은 평균, R = μ/ν, δ = 활성을 맞춘 반분의 차이)")
fit, J = analysis(V, MAIN, SEVEN, "main", "")
P(""); analysis(V, ALL, SEVEN, "all171", "== 보조 1: 171쌍 전체(제외 없음)")
P("\n== 보조 2: 세 층위 효과 계수의 합 (제외 후 쌍)")
a = gm({p: V[p]["sum"] for p in MAIN}, MAIN, SEVEN); b = gm({p: V[p]["sum0"] for p in MAIN}, MAIN, SEVEN); G = a["groups"]; ix = [G.index(g) for g in J]; c = np.zeros(len(G)); c[ix] = 1 / len(J)
for j, g in enumerate(G): rec(srow, set="main", analysis="sum", group=g, stat="mu", n=a["n"][j], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); rec(srow, set="main", analysis="sum", group=g, stat="nu", n=b["n"][j], estimate=float(b["mu"][j]), se=jse(b["B"][:, j])); rec(srow, set="main", analysis="sum", group=g, stat="R", n=a["n"][j], estimate=float(a["mu"][j] / b["mu"][j]), se=jse(a["B"][:, j] / b["B"][:, j]))
k1 = rec(srow, set="main", analysis="sum", group="pooled", stat="M", estimate=float(c @ a["mu"]), se=jse(a["B"] @ c)); k2 = rec(srow, set="main", analysis="sum", group="pooled", stat="R", estimate=float(c @ a["mu"]) / float(c @ b["mu"]), se=jse((a["B"] @ c) / (b["B"] @ c)))
P(f"     합친 값: 합의 M = {fmt(k1)} (단측 P = {k1['p_one_sided']:.1e}); R = {k2['estimate']:+.2f} (95% 구간 {k2['ci_lo']:+.2f}–{k2['ci_hi']:+.2f})")
P("     묶음마다 합의 R: " + "; ".join(f"{KO[r['group']]} {r['estimate']:+.2f} ({r['ci_lo']:+.2f}–{r['ci_hi']:+.2f})" for r in srow if r["analysis"] == "sum" and r["stat"] == "R" and r["group"] != "pooled"))
def ivw_rows(pairs, tag, name, quiet=False):
    """층위마다 y의 역분산 가중 평균(공동 jackknife)과 중앙값, 같은 가중치를 y0에 써서 낸 유지율, d의 역분산 가중 평균."""
    for l in LAY:
        if not pairs: continue
        w = np.array([1 / jse(V[p][f"y_{l}"][1]) ** 2 for p in pairs]); w = w / w.sum(); m = float(sum(wi * V[p][f"y_{l}"][0] for wi, p in zip(w, pairs))); mdv = sum(wi * V[p][f"y_{l}"][1] for wi, p in zip(w, pairs))
        m0 = float(sum(wi * V[p][f"y0_{l}"][0] for wi, p in zip(w, pairs))); m0dv = sum(wi * V[p][f"y0_{l}"][1] for wi, p in zip(w, pairs)); dm, ddv = ivw([V[p][f"d_{l}"] for p in pairs]); med = float(np.median([V[p][f"y_{l}"][0] for p in pairs]))
        k1 = rec(srow, set=tag, analysis=name, layer=l, stat="ivw_mean_y", n=len(pairs), estimate=m, se=jse(mdv), median=med); k2 = rec(srow, set=tag, analysis=name, layer=l, stat="R_common_weights", n=len(pairs), estimate=m / m0, se=jse(mdv / m0dv)); k3 = rec(srow, set=tag, analysis=name, layer=l, stat="ivw_mean_d", n=len(pairs), estimate=dm, se=jse(ddv))
        if not quiet: P(f"     {name:28s} {l:8s} (쌍 {len(pairs):2d}) y {fmt(k1)} (P = {k1['p_one_sided']:.1e}), 중앙값 {med:+.2f}; 같은 가중치의 유지율 {k2['estimate']:+.2f} ({k2['ci_lo']:+.2f}–{k2['ci_hi']:+.2f}); δ {fmt(k3)} (P = {k3['p_one_sided']:.1e})")
P("\n== 보조 3: 3y의 주 분석에 없던 GWAS의 쌍만 (역분산 가중 평균; 값만 적고 읽지 않는다)"); NEW = [p for p in MAIN if p[0] not in OLD]; P(f"     쌍 {len(NEW)}개: " + ", ".join(f"{i} {g}" for i, g in NEW)); ivw_rows(NEW, "main", "new GWAS only")
P("\n== 보조 4: 그 묶음이 GWAS의 최상위 묶음인 쌍만 — adipose (역분산 가중 평균)"); ivw_rows([p for p in MAIN if p[1] == "adipose" and TOP[p[0]] == "adipose"], "main", "top group: adipose")
P("\n== 보조 5: 묶음마다 역분산 가중 평균과 중앙값 (제외 후 쌍)")
for g in SEVEN: ivw_rows([p for p in MAIN if p[1] == g], "main", f"ivw: {g}")
P(""); V12 = {**V5, **V}; analysis(V12, sorted(MAIN5 + MAIN), ALL12, "twelve", "== 보조 6: 열두 묶음을 함께 (3y의 102쌍 + 제외 후 151쌍; 다섯 묶음의 쌍은 이미 본 것이다)", rows_g=srow, rows_p=srow, rows_c=srow, verbose=False)
pd.DataFrame(grow).to_csv(RES/"z05_groups.csv", index=False); pd.DataFrame(prow).to_csv(RES/"z05_pooled.csv", index=False); pd.DataFrame(crow).to_csv(RES/"z05_contrasts.csv", index=False); pd.DataFrame(srow).to_csv(RES/"z05_supplementary.csv", index=False)
(RES/"z05_summary.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
