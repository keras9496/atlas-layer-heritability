"""e23 x05: x04의 값을 아래 기준으로 분류한 표. 새 계산은 없고 x04의 표를 읽는다.
 분류 (A, B, C; Δ = 다섯 묶음 모형의 stromal − 네 묶음 평균, U = Δ의 95% 구간 상한, W = 같은 GWAS 안의 차이; 기준값 Δ(E) = 40.0°의 절반 = 20°):
   이동 있음 = 단측 P < 0.05/3, W > 0, U ≥ 20°
   약한 이동 = 단측 P < 0.05/3, U < 20°
   이동 없음 = 단측 P ≥ 0.05/3, U < 20°
   판정 불가 = 그 밖. 또는 균형이 정의되는 쌍이 stromal 10개 미만이거나 나머지 네 묶음 합계 20개 미만.
 원래 결과와의 차이 D = Δ(구성) − Δ(E)의 95% 구간이 0을 포함하면 "원래 크기와 구별되지 않는다", 0 아래면 "원래보다 작다".
실행: python -I -X utf8 x05_summary.py
출력: results/x05_decisions.csv, x05_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from xlib import *
ALPHA = 0.05 / 3; HALF = 20.0; MIN_S, MIN_O = 10, 20
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
C = pd.read_csv(RES/"x04_contrasts.csv"); Wn = pd.read_csv(RES/"x04_within.csv").set_index("construction")
def get(cons, model, name):
    r = C[(C.construction == cons) & (C.model == model) & (C.contrast == name)]; return r.iloc[0] if len(r) else None
rows = []
for cons in CONS:
    r = get(cons, "five", "stromal − mean of four"); w = Wn.loc[cons]; d = get(cons, "five", "D = this − E (stromal − mean of four)"); n2 = get(cons, "five", "stromal − mean of liver and CNS_tissue")
    row = dict(construction=cons, name=CNAME[cons], judged=cons in JUDGED)
    if r is None: row.update(verdict="판정 불가" if cons in JUDGED else "", reason="다섯 묶음 가운데 균형이 정의되는 쌍이 없는 묶음이 있다"); rows.append(row); continue
    row.update(delta=r.estimate, se=r.se_jackknife, ci_lo=r.ci_lo, ci_hi=r.ci_hi, p_one_sided=r.p_one_sided, n_stromal=int(r.n_stromal), n_other=int(r.n_other), within=w.estimate, within_se=w.se_jackknife, within_n_gwas=int(w.n_gwas))
    if n2 is not None: row.update(delta_liver_cns=n2.estimate, delta_liver_cns_se=n2.se_jackknife)
    if d is not None: row.update(D=d.estimate, D_se=d.se_jackknife, D_ci_lo=d.ci_lo, D_ci_hi=d.ci_hi, vs_original="원래 크기와 구별되지 않는다" if d.ci_lo <= 0 <= d.ci_hi else ("원래보다 작다" if d.ci_hi < 0 else "원래보다 크다"))
    if cons in JUDGED:
        sig = r.p_one_sided < ALPHA; low = r.ci_hi < HALF
        if r.n_stromal < MIN_S or r.n_other < MIN_O: v, why = "판정 불가", f"균형이 정의되는 쌍이 모자란다(stromal {int(r.n_stromal)}, 나머지 넷 {int(r.n_other)})"
        elif sig and low: v, why = "약한 이동", f"단측 P < 0.05/3, 상한 {r.ci_hi:.1f}° < 20°"
        elif sig and w.estimate > 0: v, why = "이동 있음", f"단측 P < 0.05/3, W > 0, 상한 {r.ci_hi:.1f}° ≥ 20°"
        elif sig: v, why = "판정 불가", f"단측 P < 0.05/3이나 같은 GWAS 안의 차이가 양수가 아니다(W = {w.estimate:+.1f}°)"
        elif low: v, why = "이동 없음", f"단측 P ≥ 0.05/3, 상한 {r.ci_hi:.1f}° < 20°"
        else: v, why = "판정 불가", f"단측 P ≥ 0.05/3, 상한 {r.ci_hi:.1f}° ≥ 20°"
        row.update(verdict=v, reason=why)
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(RES/"x05_decisions.csv", index=False); V = T.set_index("construction").verdict.to_dict()
P("== 판정표 (기준값 Δ(E)의 절반 = 20°, 단측 P의 기준 0.05/3)")
for r in T.itertuples():
    if not isinstance(getattr(r, "delta", None), float) or np.isnan(r.delta): P(f"  [{r.construction} {r.name}] {r.verdict} — {r.reason}"); continue
    s = f"  [{r.construction} {r.name}] Δ = {r.delta:+.1f}° ± {r.se:.1f}° (95% 구간 {r.ci_lo:+.1f}°–{r.ci_hi:+.1f}°; 단측 P = {r.p_one_sided:.1e}); 쌍 stromal {r.n_stromal}, 나머지 넷 {r.n_other}; W = {r.within:+.1f}° ± {r.within_se:.1f}° (GWAS {r.within_n_gwas}개)"
    if r.construction != "E" and isinstance(r.D, float) and not np.isnan(r.D): s += f"; D = {r.D:+.1f}° ± {r.D_se:.1f}° ({r.vs_original})"
    P(s + (f"\n      → {r.verdict}: {r.reason}" if r.judged else ("" if r.construction == "E" else "\n      (판정에 쓰지 않는다)")))
# ---- 읽기
yes = lambda v: v in ("이동 있음", "약한 이동"); no = lambda v: v == "이동 없음"; a, b, c = V["A"], V["B"], V["C"]
P("\n== A, B와 원래 결과(E: 있음)를 함께 읽기")
if yes(a) and yes(b): rd = "모델을 거치지 않아도 나타난다. 생물학이거나 측정 자료 수준의 차이"
elif no(a) and yes(b): rd = "모델의 출력에서만 나타난다. 모델의 인공물일 수도, A와 B의 구성 차이(크기, 피크 합집합 대 상위 5%, 시료 구성)일 수도 있고 이 분석으로는 가르지 못한다"
elif no(a) and no(b): rd = "변이 효과에만 실린 신호. 활성 위치로는 판정할 수 없고 변이 수준 검증이 필요"
elif yes(a) and no(b): rd = "예상 밖. 주석 구성부터 점검"
else: rd = "A 또는 B가 판정 불가여서 표의 네 줄 가운데 하나로 읽을 수 없다"
P(f"  A {a}, B {b} → {rd}")
P("== C를 따로 읽기")
P(f"  C {c} → " + ("CAGE 원자료만의 문제로는 설명하기 어렵다(같은 모델의 예측이므로 모델 후보는 겨냥하지 않는다)" if yes(c) else ("CAGE 대 DNase에 한정된 차이다" if no(c) else "가를 수 없다")))
P("== 결과에 따라 쓸 수 있는 문장")
nu = sum(v == "판정 불가" for v in (a, b, c))
if nu >= 2: st = "이 분석으로는 결론을 내지 못한다. 쌍 수와 구간을 적는다"
elif no(c): st = "CAGE 대 DNase에 한정된 차이다. \"프로모터 대 인핸서\" 해석을 쓰지 않는다"
elif yes(a) and yes(b) and yes(c): st = "stromal의 이동은 실측 피크와 다른 표지 쌍에서도 나타난다. 모델이나 한 측정법만으로는 설명되지 않는다"
elif yes(b) and yes(c): st = "이동은 모델의 예측(효과, 활성, 다른 표지 쌍)에서 일관되나 실측 피크로는 확인되지 않았다. 주장은 지금 수준에 둔다"
elif yes(c) and not yes(a) and not yes(b): st = "이동은 변이 효과 예측에만 있다. 변이 수준 검증이 필요하다"
else: st = "위의 경우에 없는 조합이다. 판정과 값을 그대로 적는다"
P(f"  {st}"); P("  (약한 이동이 있으면 그렇게 적는다: " + ", ".join(f"{k} {v}" for k, v in (("A", a), ("B", b), ("C", c))) + ")")
(RES/"x05_summary.txt").write_text("\n".join(log), encoding="utf-8")
