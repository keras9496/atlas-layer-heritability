"""e23 x04: 구성마다 묶음 평균, stromal − 나머지 네 묶음, 같은 GWAS 안의 차이, 원래 결과와의 차이.
 가중 모형은 e22 w09·w10과 같다(xlib.Model): y = 묶음 평균 + GWAS 효과 + 쌍 고유 효과 + 추정 오차, REML, 표준오차는 블록 jackknife.
 단계 (python -I -X utf8 x04_tests.py check | main):
   check = 새 코드로 기존 전체 트랙 구성(E)의 값을 다시 낸다: 다섯 묶음과 12묶음의 평균, stromal − 네 묶음(w10_means.csv, w10_contrasts.csv; 차이 < 1e-6°),
           같은 GWAS 안의 차이(w07_summary.txt의 +21.0° ± 6.8°, GWAS 21개). 어긋나면 멈춘다.
   main  = 구성 E, A, Ap, B, C, C3:
           (1) 다섯 묶음 모형의 평균  (2) Δ = stromal − 네 묶음 평균, 95% 구간, 단측 P  (3) 같은 GWAS 안의 차이 W  (4) D = Δ(구성) − Δ(E), 같은 블록의 delete 추정값으로
           x05의 분류에 쓰지 않는 것: stromal − (간, 뇌 조직), 12묶음 모형(E, C, C3), 공통 쌍(E, A, B, C 모두에서 균형이 정의되는 쌍), 묶음 단위로 합친 각도
 출력: results/x04_check.txt | x04_means.csv, x04_contrasts.csv, x04_within.csv, x04_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from xlib import *
STAGE = sys.argv[1]
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
E = pairs(); KEYS = [(r.id, r.lineage) for r in E.itertuples()]
def contrast(M, f, Bt, plus, minus):
    c = cvec(M, plus, minus); return float(c @ f["beta"]), Bt @ c
if STAGE == "check":
    DE, missing = build("E", KEYS); assert not missing
    R = pd.read_csv(E22/"results"/"w10_means.csv"); Cn = pd.read_csv(E22/"results"/"w10_contrasts.csv"); worst = 0.0
    for groups, setname in ((FIVE, "five"), (LIN, "twelve")):
        M = Model(DE, groups); f, Bt = fitjk(M); ref = R[(R.set == setname) & (R.construction == "all")].set_index("group")
        for k, g in enumerate(M.cols):
            n = sum(gg == g for _, gg in M.pairs); assert n == ref.n_pairs[g], (g, n); worst = max(worst, abs(f["beta"][k] - ref.model_mean[g]), abs(jse(Bt[:, k]) - ref.se_jackknife[g]))
        P(f"확인: {setname} 묶음 평균 — 쌍 {len(M.pairs)}개, " + "; ".join(f"{KO[g]} {f['beta'][k]:.2f}° ± {jse(Bt[:, k]):.2f}°" for k, g in enumerate(M.cols)))
        if setname == "five":
            d, dv = contrast(M, f, Bt, "stromal", NON); r = Cn[(Cn.construction == "all") & (Cn.contrast == "stromal − mean of four")].iloc[0]; worst = max(worst, abs(d - r.estimate), abs(jse(dv) - r.se_jackknife))
            P(f"확인: stromal − 네 묶음 평균 {d:+.2f}° ± {jse(dv):.2f}° (w10: {r.estimate:+.2f}° ± {r.se_jackknife:.2f}°)")
    P(f"  w10과의 가장 큰 차이 {worst:.1e}°"); assert worst < 1e-6, "집계의 재현 실패 — 멈춘다"
    n, m, se = within(DE); s = f"GWAS {n}개, {m:+.1f}° ± {se:.1f}°"; P(f"확인: 같은 GWAS 안의 차이 — {s} (w07: GWAS 21개, +21.0° ± 6.8°)"); assert s == "GWAS 21개, +21.0° ± 6.8°", "같은 GWAS 안의 차이의 재현 실패 — 멈춘다"
    P("통과"); (RES/"x04_check.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr); sys.exit(0)
assert STAGE == "main"
DD = load_D(XX/"x03_delete.npz"); mrow = []; crow = []; wrow = []; DEL = {}
def ci(d, se): return d - 1.959963984540054 * se, d + 1.959963984540054 * se
def add(cons, model, name, d, se, **kw): lo, hi = ci(d, se); crow.append(dict(construction=cons, model=model, contrast=name, estimate=d, se_jackknife=se, ci_lo=lo, ci_hi=hi, p_one_sided=float(stats.norm.sf(d / se)), **kw))
def means(cons, model, M, f, Bt, D):
    for k, g in enumerate(M.cols):
        ys = np.array([D[p]["e"] for p in M.pairs if p[1] == g]); mrow.append(dict(construction=cons, model=model, group=g, n_pairs=len(ys), mean=f["beta"][k], se_jackknife=jse(Bt[:, k]), median=float(np.median(ys))))
    return "; ".join(f"{KO[g]} {f['beta'][k]:.1f}° ± {jse(Bt[:, k]):.1f}° ({sum(p[1] == g for p in M.pairs)})" for k, g in enumerate(M.cols))
def five(cons, D, model="five", pairs_=None):
    """다섯 묶음 모형: 평균, Δ, stromal − (간, 뇌 조직). 다섯 묶음 가운데 균형이 정의되는 쌍이 없는 묶음이 있으면 Δ를 내지 않는다."""
    M = Model(D, FIVE, pairs_); ns = sum(g == "stromal" for _, g in M.pairs); no = len(M.pairs) - ns
    if len(M.pairs) < len(M.cols) + 2: P(f"  [{cons}; {model}] 쌍이 너무 적다({len(M.pairs)}개) — 내지 않는다"); return None
    f, Bt = fitjk(M); P(f"  [{cons} {CNAME[cons]}; {model}] 쌍 {len(M.pairs)}개, GWAS {len(M.ids)}개 | " + means(cons, model, M, f, Bt, D) + f" | τ {np.sqrt(f['t2']):.1f}°, σ {np.sqrt(f['s2']):.1f}°")
    if len(M.cols) < 5: P("     쌍이 없는 묶음이 있어 Δ를 내지 않는다"); return None
    d, dv = contrast(M, f, Bt, "stromal", NON); add(cons, model, "stromal − mean of four", d, jse(dv), n_stromal=ns, n_other=no)
    d2, dv2 = contrast(M, f, Bt, "stromal", NEAR); add(cons, model, "stromal − mean of liver and CNS_tissue", d2, jse(dv2), n_stromal=ns, n_other=sum(g in NEAR for _, g in M.pairs))
    lo, hi = ci(d, jse(dv)); P(f"     Δ = stromal − 네 묶음 평균: {d:+.1f}° ± {jse(dv):.1f}° (95% 구간 {lo:+.1f}°–{hi:+.1f}°; 단측 P = {stats.norm.sf(d / jse(dv)):.1e}) | stromal − (간, 뇌 조직): {d2:+.1f}° ± {jse(dv2):.1f}°")
    return d, dv
P("== (1)(2) 다섯 묶음 모형: 묶음 평균 ± jackknife s.e. (쌍 수), Δ")
for cons in CONS: DEL[cons] = five(cons, DD[cons])
P("\n== (3) 같은 GWAS 안의 차이 W: stromal − 그 GWAS의 다른 묶음 평균 (다섯 묶음 사이, 역분산 가중, 공동 jackknife)")
for cons in CONS:
    n, m, se = within(DD[cons]); wrow.append(dict(construction=cons, n_gwas=n, estimate=m, se_jackknife=se)); P(f"  [{cons} {CNAME[cons]}] GWAS {n}개, {m:+.1f}° ± {se:.1f}°")
P("\n== (4) 원래 결과와의 차이 D = Δ(구성) − Δ(E): 같은 블록의 delete 추정값으로")
for cons in NEWCONS:
    if DEL[cons] is None or DEL["E"] is None: continue
    d = DEL[cons][0] - DEL["E"][0]; se = jse(DEL[cons][1] - DEL["E"][1]); add(cons, "five", "D = this − E (stromal − mean of four)", d, se); lo, hi = ci(d, se); P(f"  [{cons} {CNAME[cons]}] {d:+.1f}° ± {se:.1f}° (95% 구간 {lo:+.1f}°–{hi:+.1f}°)")
P("\n== 판정에 쓰지 않는 것")
P("  -- 12묶음 모형 (E, C, C3): 같은 주석이라도 모형 범위에 따라 stromal 평균과 차이가 달라진다")
for cons in ("E", "C", "C3"):
    M = Model(DD[cons], LIN); f, Bt = fitjk(M); P(f"  [{cons} {CNAME[cons]}; twelve] 쌍 {len(M.pairs)}개, GWAS {len(M.ids)}개 | " + means(cons, "twelve", M, f, Bt, DD[cons]) + f" | τ {np.sqrt(f['t2']):.1f}°, σ {np.sqrt(f['s2']):.1f}°")
    if all(g in M.cols for g in FIVE):
        d, dv = contrast(M, f, Bt, "stromal", NON); add(cons, "twelve", "stromal − mean of four", d, jse(dv), n_stromal=sum(g == "stromal" for _, g in M.pairs), n_other=sum(g in NON for _, g in M.pairs)); P(f"     12묶음 모형의 stromal − 네 묶음 평균: {d:+.1f}° ± {jse(dv):.1f}°")
    if "reproductive_endocrine" in M.cols: d, dv = contrast(M, f, Bt, "reproductive_endocrine", ["stromal"]); add(cons, "twelve", "reproductive_endocrine − stromal", d, jse(dv)); P(f"     생식·내분비 − stromal: {d:+.1f}° ± {jse(dv):.1f}°")
P("  -- 공통 쌍: E, A, B, C 모두에서 균형이 정의되는 다섯 묶음의 쌍")
common = sorted(set(valid(DD["E"], FIVE)) & set(valid(DD["A"], FIVE)) & set(valid(DD["B"], FIVE)) & set(valid(DD["C"], FIVE))); P(f"  공통 쌍 {len(common)}개 (stromal {sum(g == 'stromal' for _, g in common)}, 나머지 넷 {sum(g != 'stromal' for _, g in common)})")
CM = {cons: five(cons, DD[cons], "common", common) for cons in ("E", "A", "B", "C")}
for cons in ("A", "B", "C"):
    if CM[cons] is not None and CM["E"] is not None: d = CM[cons][0] - CM["E"][0]; se = jse(CM[cons][1] - CM["E"][1]); add(cons, "common", "D = this − E (stromal − mean of four)", d, se); P(f"     공통 쌍의 D [{cons}]: {d:+.1f}° ± {se:.1f}°")
P("  -- 묶음 단위로 합친 각도: 모든 쌍의 두 τ*를 같은 가중치로 평균한 벡터의 각도")
for cons in CONS:
    A = pooled(DD[cons])
    if not all(g in A for g in FIVE): continue
    d = A["stromal"][0] - np.mean([A[g][0] for g in NON]); dv = A["stromal"][1] - np.mean([A[g][1] for g in NON], axis=0); add(cons, "pooled", "stromal − mean of four", d, jse(dv), n_stromal=A["stromal"][2], n_other=sum(A[g][2] for g in NON))
    for g in FIVE: mrow.append(dict(construction=cons, model="pooled", group=g, n_pairs=A[g][2], mean=A[g][0], se_jackknife=jse(A[g][1])))
    P(f"  [{cons} {CNAME[cons]}] " + "; ".join(f"{KO[g]} {A[g][0]:.1f}° ± {jse(A[g][1]):.1f}° ({A[g][2]})" for g in FIVE) + f" | stromal − 네 묶음 평균 {d:+.1f}° ± {jse(dv):.1f}°")
pd.DataFrame(mrow).to_csv(RES/"x04_means.csv", index=False); pd.DataFrame(crow).to_csv(RES/"x04_contrasts.csv", index=False); pd.DataFrame(wrow).to_csv(RES/"x04_within.csv", index=False)
(RES/"x04_summary.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
