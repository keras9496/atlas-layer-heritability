"""e24 y05: y04의 값을 아래 기준으로 분류한 표. y04의 값만 읽는다(새 계산 없음).
 묶음의 분류: P(μ > 0, 단측) < 0.01과 R의 95% 상한 < 0.35의 조합. 쌍 8개 미만이거나 ν의 95% 구간이 0을 포함하면 "판정 불가".
 H6: Wald의 χ² P < 0.05. H7–H9: H6이 확인된 경우에만, 단측 P < 0.05/3. 둘째 통제: δ의 평균 > 0이고 단측 P < 0.01.
 주 분석은 제외 후 쌍(set = main)이고 117쌍 전체(all117)는 보조로 같은 표를 낸다.
실행: python -I -X utf8 y05_summary.py
출력: results/y05_decisions.csv, y05_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from ylib import *
A1 = 0.05 / 5; A3 = 0.05 / 3; RC = 0.35; NMIN = 8
HG = {"H1": "stromal", "H2": "liver", "H3": "CNS_tissue", "H4": "myeloid", "H5": "lymphoid"}
CG = {"H7": ["stromal", "myeloid", "lymphoid"], "H8": ["liver", "myeloid", "lymphoid"], "H9": ["stromal", "CNS_tissue"]}
G = pd.read_csv(RES/"y04_groups.csv"); C = pd.read_csv(RES/"y04_contrasts.csv"); log = []; rows = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def table(tag, title):
    P(title); g = G[G.set == tag]; c = C[C.set == tag]; verdict = {}; small = set()
    for h, grp in HG.items():
        mu = g[(g.stat == "mu") & (g.group == grp)].iloc[0]; nu = g[(g.stat == "nu") & (g.group == grp)].iloc[0]; r = g[(g.stat == "R") & (g.group == grp)].iloc[0]; d = g[(g.stat == "delta") & (g.group == grp)].iloc[0]
        sig = mu.p_one_sided < A1; low = r.ci_hi < RC; why = ""
        if mu.n < NMIN: v = "판정 불가"; why = f"쌍 {int(mu.n)}개 (8개 미만)"; small.add(grp)
        elif nu.ci_lo <= 0 <= nu.ci_hi: v = "판정 불가"; why = "ν의 95% 구간이 0을 포함"
        else: v = {(True, False): "남는다", (True, True): "조금 남는다", (False, True): "남지 않는다", (False, False): "판정 불가"}[(bool(sig), bool(low))]
        ok = v in (("남는다", "조금 남는다") if h in ("H1", "H2", "H3") else ("남지 않는다", "조금 남는다")); lab = "두 통제 모두에서 확인" if (d.estimate > 0 and d.p_one_sided < A1) else "네 구간 통제에서만 확인"; verdict[grp] = v
        rows.append(dict(set=tag, hypothesis=h, group=grp, layer=REP[grp], n=int(mu.n), mu=mu.estimate, mu_se=mu.se, p_one_sided=mu.p_one_sided, nu=nu.estimate, nu_se=nu.se, R=r.estimate, R_lo=r.ci_lo, R_hi=r.ci_hi, verdict=v, note=why, confirmed=ok, delta=d.estimate, delta_se=d.se, delta_p=d.p_one_sided, second_control=lab))
        P(f"  {h} {KO[grp]:9s} ({REP[grp]:5s}, 쌍 {int(mu.n):2d}): μ = {mu.estimate:+.2f} ± {mu.se:.2f}, 단측 P = {mu.p_one_sided:.1e}; R = {r.estimate:+.2f} (95% 구간 {r.ci_lo:+.2f}–{r.ci_hi:+.2f}) → {v}{' [' + why + ']' if why else ''} — 가설 {'확인' if ok else '미확인'} | δ = {d.estimate:+.2f} ± {d.se:.2f} (P = {d.p_one_sided:.1e}): {lab}")
    h6 = c[c.hypothesis == "H6"].iloc[0]; ok6 = h6.p < 0.05; rows.append(dict(set=tag, hypothesis="H6", mu=h6.estimate, p_one_sided=h6.p, p_F=h6.p_F, confirmed=ok6, verdict="확인" if ok6 else "미확인"))
    P(f"  H6 다섯 묶음의 μ가 같지 않다: Wald = {h6.estimate:.1f}, P = {h6.p:.1e} (F 근사 {h6.p_F:.1e}) → {'확인' if ok6 else '미확인'}"); nconf = 0; ratio_ok = []
    for h, grps in CG.items():
        m = c[(c.hypothesis == h) & (c.scale == "mu")].iloc[0]; r = c[(c.hypothesis == h) & (c.scale == "R")].iloc[0]
        if not ok6: v = "검정하지 않음 (H6 미확인)"; ok = False
        elif small & set(grps): v = "검정하지 않음 (쌍 수)"; ok = False
        else: ok = bool(m.p_one_sided < A3); v = "확인" if ok else "미확인"
        nconf += ok; rr = bool(r.estimate > 0 and r.ci_lo > 0); ratio_ok.append(ok and rr)
        rows.append(dict(set=tag, hypothesis=h, group=m.contrast, mu=m.estimate, mu_se=m.se, p_one_sided=m.p_one_sided, R=r.estimate, R_lo=r.ci_lo, R_hi=r.ci_hi, verdict=v, confirmed=ok))
        P(f"  {h} {m.contrast}: μ의 대비 {m.estimate:+.2f} ± {m.se:.2f}, 단측 P = {m.p_one_sided:.1e} → {v} | R의 대비 {r.estimate:+.2f} (95% 구간 {r.ci_lo:+.2f}–{r.ci_hi:+.2f}; 판정에 쓰지 않음)")
    return verdict, ok6, nconf, ratio_ok
v, ok6, nconf, ratio_ok = table("main", "== 판정표: 제외 후 쌍 (주 분석). 기준: 묶음 P < 0.01, R의 95% 상한 0.35, H6 P < 0.05, 대비 P < 0.0167")
P("\n== 위 기준에 따라 쓸 수 있는 주장")
keep = [KO[g] for g in FIVE if v[g] in ("남는다", "조금 남는다")]; und = [KO[g] for g in FIVE if v[g] == "판정 불가"]
P("  활성을 통제한 뒤에도 효과 주석이 유전력을 싣는다고 쓸 수 있는 묶음: " + (", ".join(keep) if keep else "없음"))
if ok6 and nconf: P("  그 정도가 조직 묶음에 따라 다르다고 쓸 수 있다(확인된 대비만 든다)." + (" 비율로 말하는 문장도 쓸 수 있는 대비가 있다." if any(ratio_ok) else " R의 대비는 기준을 채우지 못해 비율로 말하는 문장은 쓰지 않는다."))
elif ok6: P("  H6은 확인되었으나 확인된 대비가 없다. 순서에 관한 문장은 쓰지 않는다.")
else: P("  H6 미확인: 묶음 사이의 차이는 주장하지 않는다. 묶음별 판정만 적는다.")
if v["stromal"] not in ("남는다", "조금 남는다"): P("  stromal의 판정이 '남는다'도 '조금 남는다'도 아니다: 키와 골밀도의 결과는 stromal 묶음의 성질로 일반화되지 않는다. 두 형질의 결과로만 쓴다.")
if len(und) >= 3: P(f"  판정 불가가 {len(und)}개({', '.join(und)}): 이 검정으로는 결론을 내지 못한다.")
P(""); table("all117", "== 보조: 117쌍 전체(제외 없음)에 같은 기준을 적용한 표 (판정에 쓰지 않는다)")
pd.DataFrame(rows).to_csv(RES/"y05_decisions.csv", index=False); (RES/"y05_summary.txt").write_text("\n".join(log), encoding="utf-8")
