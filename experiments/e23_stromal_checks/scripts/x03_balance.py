"""e23 x03: 적합에서 τ*와 균형, delete 값 200개를 낸다. 음성 대조의 확인도 여기에서 한다.
 균형 = atan2(뒤 층위 τ*, 앞 층위 τ*) (도); 앞·뒤 = CAGE·DNase (E, A, Ap, B), H3K4me3·H3K4me1 (C, C3). 두 τ*의 합이 0 이하면 정의하지 않는다.
실행: python -I -X utf8 x03_balance.py
출력: results/x03_pairs.csv (패널의 쌍 × 구성), x03_bench.csv (14형질 × 구성), x03_neg.txt (음성 대조), x03_summary.txt, exp3x/x03_delete.npz (구성마다 두 τ*와 delete 값)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from xlib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
E = pairs(); KEYS = [(r.id, r.lineage) for r in E.itertuples()]
def row(key, g, cons, r):
    return dict(construction=cons, id=key, group=g, first=PAIR[cons][0], second=PAIR[cons][1], tau_first=r["c"], se_first=jse(r["cdv"]), tau_second=r["d"], se_second=jse(r["ddv"]), balance=r["e"], se_balance=jse(r["dv"]), defined=r["ok"])
P("== 패널의 농축된 쌍: 구성마다 적합 수, 실패 수, 균형이 정의되는 쌍")
DD = {}; rows = []; stop = False
for cons in CONS:
    keys = [(i, g) for i, g in KEYS if g in GROUPS[cons]]; D, missing = build(cons, keys); DD[cons] = D
    failed = [(i, g) for i, g in missing if Path(str(fit_path(i, cons, g)).replace(".npz", ".FAILED.txt")).exists()]; lost = [k for k in missing if k not in failed]; stop |= bool(lost)
    rows += [row(i, g, cons, D[(i, g)]) for i, g in sorted(D)]
    P(f"  [{cons} {CNAME[cons]}] 쌍 {len(keys)}개: 적합 {len(D)}개, 실패(빈 블록) {len(failed)}개, 적합이 없는 것 {len(lost)}개; 균형이 정의되는 쌍 {sum(r['ok'] for r in D.values())}개"
      + (f" (다섯 묶음에서 {len(valid(D, FIVE))}개: stromal {len(valid(D, ['stromal']))}, 나머지 넷 {len(valid(D, NON))})"))
    for i, g in failed: P(f"     실패: {i} {g} — {Path(str(fit_path(i, cons, g)).replace('.npz', '.FAILED.txt')).read_text(encoding='utf-8')}")
    for i, g in lost[:10]: P(f"     없음: {i} {g}")
assert not stop, "적합이 끝나지 않았다 — x02_fit.py fit을 먼저 돌린다"
pd.DataFrame(rows).to_csv(RES/"x03_pairs.csv", index=False); save_D(DD, XX/"x03_delete.npz")
T = pd.DataFrame(rows)
P("  균형의 jackknife s.e. 중앙값(정의되는 쌍): " + "; ".join(f"{c} {T[(T.construction == c) & T.defined].se_balance.median():.1f}°" for c in CONS))
# ---- 14형질: 자기 묶음
P("\n== 14형질, 자기 묶음 (기술용)")
brow = []
for t in B14:
    for cons in CONS:
        D, missing = build(cons, [(t, OWN[t])]); assert not missing, (t, cons, fit_path(t, cons, OWN[t]))
        brow.append(row(t, OWN[t], cons, D[(t, OWN[t])]))
Bn = pd.DataFrame(brow); Bn.to_csv(RES/"x03_bench.csv", index=False)
for t in B14:
    P(f"  {t:9s} {KO[OWN[t]]:9s} " + " | ".join(f"{r.construction} {r.balance:6.1f}° ± {r.se_balance:4.1f}°" + ("" if r.defined else "(정의 안 됨)") for r in Bn[Bn.id == t].itertuples()))
# ---- 음성 대조: Z를 섞은 요약 통계, 더한 주석 계수의 z
P("\n== 음성 대조 (Z를 섞은 요약 통계, stromal의 다섯 모형): 더한 주석 계수의 z = 계수 / jackknife s.e.")
neg = []; zmax = 0.0; SDc = sd_common()
for cons in NEWCONS:
    z = np.load(RUN/f"NEG__{KIND[cons]}_stromal.npz"); zs = []
    for k, n in enumerate([strip(n) for n in z["names"]]):
        if n in SDc.index: zz = float(z["coef"][k] / jse(z["part_delete"][:, k])); zs.append(f"{n} {zz:+.2f}"); zmax = max(zmax, abs(zz))
    s = f"  [{cons}] h2 {float(z['h2_log']):.4f}; " + "; ".join(zs); P(s); neg.append(s)
ok = zmax < 3; s = f"  가장 큰 |z| = {zmax:.2f} — " + ("통과 (모두 3 미만)" if ok else "기준(3 미만)을 넘음"); P(s); neg.append(s)
(RES/"x03_neg.txt").write_text("\n".join(neg), encoding="utf-8"); (RES/"x03_summary.txt").write_text("\n".join(log), encoding="utf-8")
