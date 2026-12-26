"""e24 y04: 묶음 평균 μ(활성을 통제한 뒤의 효과 τ*), 유지율 R, 묶음 사이의 검정, 둘째 통제, 보조 분석.
 가중 모형은 e22 w09·w10, e23과 같다(ylib.Model): 값 = 묶음 평균 + GWAS 효과 + 쌍 고유 효과 + 추정 오차, REML, 표준오차는 블록 jackknife.
 단계 (python -I -X utf8 y04_tests.py check | main):
   check = (가) 14형질의 기존 적합에서 w06_actbin.csv의 bins, bins_se, retained와 w04_activity.csv의 effect_only, delta, delta_se를 다시 낸다(차이 < 1e-9).
           (나) 가중 모형: T3all 적합의 균형에서 다섯 묶음 평균과 stromal − 네 묶음(w10_means.csv, w10_contrasts.csv)을 k를 바꿔 다시 낸다(차이 < 1e-6°).
   main  = 제외 후 쌍(주 분석)과 117쌍 전체: μ, ν(T3all의 같은 층위 평균), R = μ/ν, H6(Wald), H7–H9(μ의 대비)와 같은 대비의 R, 둘째 통제(HL10의 δ).
           보조: 세 층위 효과 계수의 합, 묶음 × 세 층위의 평균표, 최상위 묶음인 쌍만, 역분산 가중 평균과 중앙값, 같은 GWAS 안의 차이.
 출력: results/y04_check.txt | y04_groups.csv, y04_contrasts.csv, y04_supplementary.csv, y04_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from ylib import *
STAGE = sys.argv[1]; Z95 = 1.959963984540054
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
NON = [g for g in FIVE if g != "stromal"]
CONTRASTS = [("H7", "stromal", ["myeloid", "lymphoid"]), ("H8", "liver", ["myeloid", "lymphoid"]), ("H9", "stromal", ["CNS_tissue"])]
if STAGE == "check":
    # (가) 14형질
    A6 = pd.read_csv(E22/"results"/"w06_actbin.csv").set_index("trait"); A4 = pd.read_csv(E22/"results"/"w04_activity.csv").set_index("trait"); worst = 0.0
    for t, g in OWN.items():
        v = values(bench_paths(t), g); assert A6.layer[t] == REP[g]
        d = [abs(v["y"][0] - A6.bins[t]), abs(jse(v["y"][1]) - A6.bins_se[t]), abs(v["y"][0] / v["y0"][0] - A6.retained[t]), abs(v["y0"][0] - A4.effect_only[t]), abs(v["delta"][0] - A4.delta[t]), abs(jse(v["delta"][1]) - A4.delta_se[t])]
        worst = max(worst, *d)
    P(f"확인 (가): 14형질의 bins, bins_se, retained, effect_only, delta, delta_se — 가장 큰 차이 {worst:.1e}"); assert worst < 1e-9, "집계의 재현 실패 — 멈춘다"
    # (나) 가중 모형: 균형으로 w10을 다시 낸다
    u = lineage(); e = u[(u.p1 < .05 / 12) & (u.tau > 0) & u.lineage.isin(FIVE)]; vals = {}
    for i, g in zip(e.id, e.lineage):
        b, ok = balance(pair_paths(i, g)["T3all"], g)
        if ok: vals[(i, g)] = b
    R = pd.read_csv(E22/"results"/"w10_means.csv"); R = R[(R.set == "five") & (R.construction == "all")].set_index("group"); Cn = pd.read_csv(E22/"results"/"w10_contrasts.csv"); cr = Cn[(Cn.construction == "all") & (Cn.contrast == "stromal − mean of four")].iloc[0]
    for k in sys.argv[2:] or ["1", "0.05", "auto"]:
        r = gm(vals, sorted(vals), FIVE, None if k == "auto" else float(k)); c = cvec(r["groups"], "stromal", NON); d = float(c @ r["mu"]); se = jse(r["B"] @ c)
        w = max([abs(r["mu"][j] - R.model_mean[g]) for j, g in enumerate(r["groups"])] + [abs(jse(r["B"][:, j]) - R.se_jackknife[g]) for j, g in enumerate(r["groups"])] + [abs(d - cr.estimate), abs(se - cr.se_jackknife)])
        P(f"확인 (나): k = {k} (쓴 값 {r['k']:.4g}) — stromal {r['mu'][r['groups'].index('stromal')]:.2f}°, stromal − 네 묶음 {d:+.2f}° ± {se:.2f}°; w10과의 가장 큰 차이 {w:.1e}°"); assert w < 1e-6, "가중 모형의 재현 실패 — 멈춘다"
    P("통과"); (RES/"y04_check.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr); sys.exit(0)
assert STAGE == "main"
V = load_V(YY/"y03_delete.npz"); EX = set(excluded()); TOP = top_group(); ALL = sorted(V); MAIN = [p for p in ALL if p[0] not in EX]
Q = lambda q: {p: V[p][q] for p in V}
grow = []; crow = []; srow = []
def ci(d, se): return d - Z95 * se, d + Z95 * se
def rec(rows, **kw):
    if "estimate" in kw and "se" in kw and kw["se"] == kw["se"]: kw["ci_lo"], kw["ci_hi"] = ci(kw["estimate"], kw["se"]); kw.setdefault("p_one_sided", float(stats.norm.sf(kw["estimate"] / kw["se"])))
    rows.append(kw)
def ratio(a, b, tag, what, rows, label="R"):
    """묶음마다 a의 평균 / b의 평균과 jackknife. {묶음: (R, delete R)}"""
    out = {}
    for j, g in enumerate(a["groups"]):
        r = float(a["mu"][j] / b["mu"][j]); dv = a["B"][:, j] / b["B"][:, j]; out[g] = (r, dv); rec(rows, set=tag, stat=label, quantity=what, group=g, n=a["n"][j], estimate=r, se=jse(dv))
    return out
def analysis(pairs, tag):
    a = gm(Q("y"), pairs); b = gm(Q("y0"), pairs); dl = gm(Q("delta"), pairs); G = a["groups"]; assert G == FIVE == b["groups"] == dl["groups"]
    for j, g in enumerate(G):
        rec(grow, set=tag, stat="mu", quantity="y", group=g, n=a["n"][j], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); rec(grow, set=tag, stat="nu", quantity="y0", group=g, n=b["n"][j], estimate=float(b["mu"][j]), se=jse(b["B"][:, j]))
        rec(grow, set=tag, stat="delta", quantity="delta", group=g, n=dl["n"][j], estimate=float(dl["mu"][j]), se=jse(dl["B"][:, j]))
    Rr = ratio(a, b, tag, "y/y0", grow)
    P(f"  [{tag}] 쌍 {len(pairs)}개, GWAS {a['n_gwas']}개 | 모형의 표준편차: y는 GWAS {a['tau']:.2f}, 쌍 {a['sigma']:.2f}; y0는 GWAS {b['tau']:.2f}, 쌍 {b['sigma']:.2f}")
    for j, g in enumerate(G):
        se = jse(a["B"][:, j]); lo, hi = ci(Rr[g][0], jse(Rr[g][1])); sd = jse(dl["B"][:, j])
        P(f"     {KO[g]:9s} ({REP[g]:5s}, 쌍 {a['n'][j]:2d}) μ = {a['mu'][j]:+.2f} ± {se:.2f} (단측 P = {stats.norm.sf(a['mu'][j] / se):.1e}); ν = {b['mu'][j]:.2f} ± {jse(b['B'][:, j]):.2f}; R = {Rr[g][0]:+.2f} ± {jse(Rr[g][1]):.2f} (95% 구간 {lo:+.2f}–{hi:+.2f}); δ = {dl['mu'][j]:+.2f} ± {sd:.2f} (단측 P = {stats.norm.sf(dl['mu'][j] / sd):.1e})")
    Wd, df, pc, pf = wald(a["mu"], a["B"]); crow.append(dict(set=tag, hypothesis="H6", contrast="equality of five group means (Wald)", scale="mu", estimate=Wd, df=df, p=pc, p_F=pf)); P(f"     H6: Wald = {Wd:.1f} (자유도 {df}), P = {pc:.1e} (F 근사 {pf:.1e})")
    for h, plus, minus in CONTRASTS:
        c = cvec(G, plus, minus); d = float(c @ a["mu"]); se = jse(a["B"] @ c); rec(crow, set=tag, hypothesis=h, contrast=f"{plus} − mean({', '.join(minus)})", scale="mu", estimate=d, se=se)
        dr = Rr[plus][0] - float(np.mean([Rr[g][0] for g in minus])); dvr = Rr[plus][1] - np.mean([Rr[g][1] for g in minus], axis=0); rec(crow, set=tag, hypothesis=h, contrast=f"{plus} − mean({', '.join(minus)})", scale="R", estimate=dr, se=jse(dvr))
        lo, hi = ci(dr, jse(dvr)); P(f"     {h}: μ의 대비 {d:+.2f} ± {se:.2f} (단측 P = {stats.norm.sf(d / se):.1e}) | R의 대비 {dr:+.2f} ± {jse(dvr):.2f} (95% 구간 {lo:+.2f}–{hi:+.2f})")
P("== 주 분석: 제외 후 쌍 (μ = 활성 네 구간을 넣은 뒤의 대표 층위 효과 τ*의 묶음 평균, ν = 효과만 넣은 모형의 같은 평균, R = μ/ν, δ = 둘째 통제)")
analysis(MAIN, "main")
P("\n== 보조 1: 117쌍 전체(제외 없음)"); analysis(ALL, "all117")
P("\n== 보조 2: 세 층위 효과 계수의 합 (제외 후 쌍)")
a = gm(Q("sum"), MAIN); b = gm(Q("sum0"), MAIN); Rs = ratio(a, b, "main", "sum/sum0", srow)
for j, g in enumerate(a["groups"]):
    rec(srow, set="main", stat="mu", quantity="sum", group=g, n=a["n"][j], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); rec(srow, set="main", stat="nu", quantity="sum0", group=g, n=b["n"][j], estimate=float(b["mu"][j]), se=jse(b["B"][:, j]))
    lo, hi = ci(Rs[g][0], jse(Rs[g][1])); P(f"     {KO[g]:9s} 합의 μ = {a['mu'][j]:+.2f} ± {jse(a['B'][:, j]):.2f} (단측 P = {stats.norm.sf(a['mu'][j] / jse(a['B'][:, j])):.1e}); ν = {b['mu'][j]:.2f} ± {jse(b['B'][:, j]):.2f}; R = {Rs[g][0]:+.2f} ± {jse(Rs[g][1]):.2f} (95% 구간 {lo:+.2f}–{hi:+.2f})")
Wd, df, pc, pf = wald(a["mu"], a["B"]); srow.append(dict(set="main", stat="wald", quantity="sum", estimate=Wd, p=pc, p_F=pf)); P(f"     합의 μ가 같다: Wald = {Wd:.1f} (자유도 {df}), P = {pc:.1e} (F 근사 {pf:.1e})")
P("\n== 보조 3: 묶음 × 세 층위의 평균표 (제외 후 쌍): 활성을 넣은 뒤 μ ± s.e. | 효과만 ν")
for l in LAY:
    a = gm(Q(f"e_{l}"), MAIN); b = gm(Q(f"e0_{l}"), MAIN)
    for j, g in enumerate(a["groups"]): rec(srow, set="main", stat="mu", quantity=f"e_{l}", group=g, n=a["n"][j], estimate=float(a["mu"][j]), se=jse(a["B"][:, j])); rec(srow, set="main", stat="nu", quantity=f"e0_{l}", group=g, n=b["n"][j], estimate=float(b["mu"][j]), se=jse(b["B"][:, j]))
    P(f"     {l:8s} " + "; ".join(f"{KO[g]} {a['mu'][j]:+.2f} ± {jse(a['B'][:, j]):.2f} | {b['mu'][j]:+.2f}" for j, g in enumerate(a["groups"])))
def ivw_table(pairs, tag, title):
    """묶음마다 y의 역분산 가중 평균(공동 jackknife)과 중앙값, 같은 가중치를 y0에 써서 낸 유지율."""
    P(title)
    for g in FIVE:
        ks = [p for p in pairs if p[1] == g]
        if not ks: P(f"     {KO[g]:9s} 쌍 없음"); continue
        w = np.array([1 / jse(V[p]["y"][1]) ** 2 for p in ks]); w = w / w.sum(); m = float(sum(wi * V[p]["y"][0] for wi, p in zip(w, ks))); mdv = sum(wi * V[p]["y"][1] for wi, p in zip(w, ks))
        m0 = float(sum(wi * V[p]["y0"][0] for wi, p in zip(w, ks))); m0dv = sum(wi * V[p]["y0"][1] for wi, p in zip(w, ks)); r = m / m0; rdv = mdv / m0dv; med = float(np.median([V[p]["y"][0] for p in ks]))
        rec(srow, set=tag, stat="ivw_mean", quantity="y", group=g, n=len(ks), estimate=m, se=jse(mdv), median=med); rec(srow, set=tag, stat="R_common_weights", quantity="y/y0", group=g, n=len(ks), estimate=r, se=jse(rdv))
        lo, hi = ci(r, jse(rdv)); P(f"     {KO[g]:9s} (쌍 {len(ks):2d}) 역분산 가중 평균 {m:+.2f} ± {jse(mdv):.2f} (단측 P = {stats.norm.sf(m / jse(mdv)):.1e}), 중앙값 {med:+.2f}; 같은 가중치의 유지율 {r:+.2f} ± {jse(rdv):.2f} (95% 구간 {lo:+.2f}–{hi:+.2f})")
ivw_table([p for p in MAIN if TOP[p[0]] == p[1]], "main_top", "\n== 보조 4: 그 묶음이 GWAS의 최상위 묶음인 쌍만 (제외 후; 역분산 가중 평균. stromal과 myeloid는 쌍이 적어 읽지 않는다)")
ivw_table(MAIN, "main", "\n== 보조 5: 역분산 가중 평균과 중앙값 (제외 후 쌍)")
P("\n== 보조 6: 같은 GWAS 안의 차이 (제외 후 쌍; GWAS마다 y의 차이, 역분산 가중 평균, 공동 jackknife)")
for h, plus, minus in CONTRASTS:
    items = []
    for i in sorted({i for i, g in MAIN if g == plus}):
        oth = [g for g in minus if (i, g) in V and (i, g) in MAIN]
        if oth: items.append((V[(i, plus)]["y"][0] - np.mean([V[(i, g)]["y"][0] for g in oth]), V[(i, plus)]["y"][1] - np.mean([V[(i, g)]["y"][1] for g in oth], axis=0)))
    if len(items) < 3: P(f"     {h}: GWAS {len(items)}개 — 3개 미만이어서 내지 않는다"); srow.append(dict(set="main", stat="within_gwas", quantity="y", contrast=h, n=len(items))); continue
    m, dv = ivw(items); rec(srow, set="main", stat="within_gwas", quantity="y", contrast=h, n=len(items), estimate=m, se=jse(dv)); P(f"     {h} ({plus} − {', '.join(minus)}): GWAS {len(items)}개, {m:+.2f} ± {jse(dv):.2f} (단측 P = {stats.norm.sf(m / jse(dv)):.1e})")
pd.DataFrame(grow).to_csv(RES/"y04_groups.csv", index=False); pd.DataFrame(crow).to_csv(RES/"y04_contrasts.csv", index=False); pd.DataFrame(srow).to_csv(RES/"y04_supplementary.csv", index=False)
(RES/"y04_summary.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
