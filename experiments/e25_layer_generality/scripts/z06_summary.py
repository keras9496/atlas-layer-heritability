"""e25 z06: z05의 값을 아래 기준으로 분류한 표. z05의 값만 읽는다(새 계산 없음).
 주 가설(단측, 각각 0.05/3): L1 M_DNASE > 0, L2 Δ_DNASE > 0, L3 R_DNASE − R_CAGE > 0. N_l의 95% 구간이 0을 포함하면 그 층위의 R은 읽지 않고 L3은 검정하지 않는다.
 구간 기준: L4 R_CAGE의 95% 상한 < 0.35, L5 R_DNASE의 95% 하한 > 0.35.
 묶음마다(쌍 8개 이상), 층위마다 e24 y05와 같은 네 가지 분류: P(μ > 0) < 0.05/6과 R의 95% 상한 < 0.35의 조합. ν의 95% 구간이 0을 포함하면 "판정 불가".
 주 분석은 제외 후 쌍(set = main)이고 171쌍 전체(all171)는 보조로 같은 표를 낸다.
실행: python -I -X utf8 z06_summary.py
출력: results/z06_decisions.csv, z06_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from zzlib import *
A3 = 0.05 / 3; A6 = 0.05 / 6; RC = 0.35
G = pd.read_csv(RES/"z05_groups.csv"); Q = pd.read_csv(RES/"z05_pooled.csv"); C = pd.read_csv(RES/"z05_contrasts.csv"); log = []; rows = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def table(tag, title):
    P(title); q = Q[Q.set == tag].set_index(["layer", "stat"]); c = C[C.set == tag]; g = G[G.set == tag]; res = {}
    readable = {l: not (q.loc[(l, "N"), "ci_lo"] <= 0 <= q.loc[(l, "N"), "ci_hi"]) for l in ("DNASE", "CAGE")}
    m = q.loc[("DNASE", "M")]; res["L1"] = bool(m.estimate > 0 and m.p_one_sided < A3); rows.append(dict(set=tag, item="L1", layer="DNASE", estimate=m.estimate, se=m.se, p_one_sided=m.p_one_sided, verdict="확인" if res["L1"] else "미확인"))
    P(f"  L1 활성 네 구간을 넣은 뒤에도 DNase 효과가 남는다: M = {m.estimate:+.2f} ± {m.se:.2f}, 단측 P = {m.p_one_sided:.1e} → {'확인' if res['L1'] else '미확인'}  (묶음 {int(m.n_groups)}개, 쌍 {int(m.n_pairs)}개)")
    d = q.loc[("DNASE", "Delta")]; res["L2"] = bool(d.estimate > 0 and d.p_one_sided < A3); rows.append(dict(set=tag, item="L2", layer="DNASE", estimate=d.estimate, se=d.se, p_one_sided=d.p_one_sided, verdict="확인" if res["L2"] else "미확인"))
    P(f"  L2 활성을 맞춘 반분에서도 남는다: Δ = {d.estimate:+.2f} ± {d.se:.2f}, 단측 P = {d.p_one_sided:.1e} → {'확인' if res['L2'] else '미확인'}")
    x = c[c.contrast == "L3: R_DNASE − R_CAGE (pooled)"].iloc[0]; rd = q.loc[("DNASE", "R")]; rc = q.loc[("CAGE", "R")]
    if not all(readable.values()): res["L3"] = False; v3 = "미확인 (검정하지 않음: N의 95% 구간이 0을 포함 — " + ", ".join(l for l, ok in readable.items() if not ok) + ")"
    else: res["L3"] = bool(x.estimate > 0 and x.p_one_sided < A3); v3 = "확인" if res["L3"] else "미확인"
    rows.append(dict(set=tag, item="L3", estimate=x.estimate, se=x.se, ci_lo=x.ci_lo, ci_hi=x.ci_hi, p_one_sided=x.p_one_sided, verdict=v3))
    P(f"  L3 유지율이 층위에 따라 다르다: R_DNase = {rd.estimate:+.2f} ({rd.ci_lo:+.2f}–{rd.ci_hi:+.2f}), R_CAGE = {rc.estimate:+.2f} ({rc.ci_lo:+.2f}–{rc.ci_hi:+.2f}); 차이 {x.estimate:+.2f} ± {x.se:.2f}, 단측 P = {x.p_one_sided:.1e} → {v3}")
    res["L4"] = bool(readable["CAGE"] and rc.ci_hi < RC); res["L5"] = bool(readable["DNASE"] and rd.ci_lo > RC)
    rows.append(dict(set=tag, item="L4", layer="CAGE", estimate=rc.estimate, ci_lo=rc.ci_lo, ci_hi=rc.ci_hi, verdict="충족" if res["L4"] else "미충족")); rows.append(dict(set=tag, item="L5", layer="DNASE", estimate=rd.estimate, ci_lo=rd.ci_lo, ci_hi=rd.ci_hi, verdict="충족" if res["L5"] else "미충족"))
    P(f"  L4 R_CAGE의 95% 상한 {rc.ci_hi:+.2f} < 0.35 → {'충족' if res['L4'] else '미충족'}" + ("" if readable["CAGE"] else " (N_CAGE의 구간이 0을 포함: 읽지 않는다)") + f" | L5 R_DNase의 95% 하한 {rd.ci_lo:+.2f} > 0.35 → {'충족' if res['L5'] else '미충족'}" + ("" if readable["DNASE"] else " (N_DNase의 구간이 0을 포함: 읽지 않는다)"))
    P(f"  묶음마다의 판정 (기준: P < {A6:.4f}, R의 95% 상한 0.35)"); cnt = {}
    for l in ("DNASE", "CAGE", "H3K27ac"):
        keep = 0; judged = 0; cells = []
        for grp in SEVEN:
            s = g[(g.layer == l) & (g.group == grp)].set_index("stat"); mu, nu, r, dl = s.loc["mu"], s.loc["nu"], s.loc["R"], s.loc["delta"]; why = ""
            if mu.n < NMIN: v = "판정하지 않음"; why = f"쌍 {int(mu.n)}개"
            elif nu.ci_lo <= 0 <= nu.ci_hi: v = "판정 불가"; why = "ν의 95% 구간이 0을 포함"; judged += 1
            else: v = {(True, False): "남는다", (True, True): "조금 남는다", (False, True): "남지 않는다", (False, False): "판정 불가"}[(bool(mu.p_one_sided < A6), bool(r.ci_hi < RC))]; judged += 1
            keep += v in ("남는다", "조금 남는다")
            rows.append(dict(set=tag, item="group", layer=l, group=grp, n=int(mu.n), estimate=mu.estimate, se=mu.se, p_one_sided=mu.p_one_sided, nu=nu.estimate, nu_se=nu.se, R=r.estimate, ci_lo=r.ci_lo, ci_hi=r.ci_hi, delta=dl.estimate, delta_se=dl.se, delta_p=dl.p_one_sided, verdict=v, note=why))
            cells.append(f"     {l:8s} {KO[grp]:16s} (쌍 {int(mu.n):2d}) μ = {mu.estimate:+.2f} ± {mu.se:.2f} (P = {mu.p_one_sided:.1e}); R = {r.estimate:+.2f} ({r.ci_lo:+.2f}–{r.ci_hi:+.2f}); δ = {dl.estimate:+.2f} ± {dl.se:.2f} (P = {dl.p_one_sided:.1e}) → {v}{' [' + why + ']' if why else ''}")
        for s_ in cells: P(s_)
        cnt[l] = (keep, judged); P(f"     {l}: '남는다' 또는 '조금 남는다'인 묶음 {keep}개 / 판정한 묶음 {judged}개")
    return res, cnt
res, cnt = table("main", "== 판정표: 제외 후 쌍 (주 분석). 기준: 주 가설 단측 P < 0.0167")
P("\n== 위 기준에 따라 쓸 수 있는 주장")
k, j = cnt["DNASE"]; word = "일곱 묶음 전반에서" if (j == 6 and k >= 5) else ("대부분의 묶음에서(아닌 묶음의 이름을 든다)" if k == 4 else "일반성은 말하지 않는다(묶음의 이름을 든다)")
if j != 6: word += f" [판정한 묶음이 {j}개: '여섯 중' 기준을 그대로 적용할 수 없다]"
if not res["L1"]: P("  L1 미확인: 3y의 읽기는 다섯 묶음의 사후 관찰로만 적는다. 일곱 묶음에서 확인되지 않았다고 적는다.")
elif res["L1"] and res["L2"] and res["L3"]:
    P("  L1, L2, L3 모두 확인: '활성 위치를 통제한 뒤 남는 정보는 접근성(DNase) 효과 예측에 실린다'를 열두 묶음(다섯에서 관찰, 일곱에서 미리 정한 검정)의 결과로 쓸 수 있다. '같은 GWAS 패널, 다른 조직 묶음의 주석'이라는 한정을 함께 적는다.")
    if res["L4"]: P("  L4 충족: '발현(CAGE) 효과 예측은 대부분 활성 위치의 대리 지표다'를 더할 수 있다.")
else:
    if not res["L2"]: P("  L2 미확인: DNase 효과가 남는다는 문장은 '네 구간 통제에서만'이라고 한정한다.")
    if not res["L3"]: P("  L3 미확인: 층위 사이의 차이는 주장하지 않는다.")
if res["L1"]: P(f"  일반성의 말(DNase의 판정이 '남는다' 또는 '조금 남는다'인 묶음 {k}개 / {j}개): {word}"); P(f"  L5(DNase 효과의 큰 몫이 활성 위치와 독립): {'충족' if res['L5'] else '미충족'}")
P(""); table("all171", "== 보조: 171쌍 전체(제외 없음)에 같은 기준을 적용한 표 (판정에 쓰지 않는다)")
pd.DataFrame(rows).to_csv(RES/"z06_decisions.csv", index=False); (RES/"z06_summary.txt").write_text("\n".join(log), encoding="utf-8")
