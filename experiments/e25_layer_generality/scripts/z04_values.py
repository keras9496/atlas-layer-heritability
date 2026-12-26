"""e25 z04: 적합에서 쌍마다, 층위마다의 값과 delete 값 200개를 낸다. 음성 대조의 확인도 여기에서 한다.
 층위마다 y_<층위> = EAb의 효과 τ*, y0_<층위> = T3all의 같은 τ*, d_<층위> = HL10의 τ*(H10) − τ*(Lo10); sum, sum0 = 세 층위 효과 τ*의 합.
 일곱 묶음의 171쌍(이 단계의 적합)과, 보조 분석(열두 묶음을 함께)에 쓰는 다섯 묶음의 117쌍(e24의 적합)을 따로 저장한다.
실행: python -I -X utf8 z04_values.py
출력: results/z04_pairs.csv, z04_neg.txt, z04_summary.txt, exp3z/z04_delete.npz, exp3z/z04_delete5.npz
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from zzlib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
PAIRS = pairs7(); EX = set(excluded()); T = traits(); TOP = top_group(); OLD = {i for i, _ in pairs5() if i not in EX}; V = {}; failed = []; lost = []
for i, g in PAIRS:
    p = pair_paths(i, g); miss = [k for k in ("EAb", "HL10") if not p[k].exists()]
    if miss:
        (failed if all(Path(str(p[k]).replace(".npz", ".FAILED.txt")).exists() for k in miss) else lost).append((i, g, miss)); continue
    V[(i, g)] = values(p, g)
P(f"== 일곱 묶음의 쌍 {len(PAIRS)}개: 값이 있는 쌍 {len(V)}개, 실패(빈 블록) {len(failed)}개, 적합이 없는 것 {len(lost)}개")
for i, g, m in failed: P(f"   실패: {i} {g} {m}")
for i, g, m in lost[:10]: P(f"   없음: {i} {g} {m}")
assert not lost, "적합이 끝나지 않았다 — z03_fit.py fit을 먼저 돌린다"
rows = []
for (i, g), v in sorted(V.items()):
    r = dict(id=i, group=g, trait=T.trait[i], excluded=i in EX, is_top=TOP[i] == g, in_3y=i in OLD)
    for q in QS: r[q] = v[q][0]; r[q + "_se"] = jse(v[q][1])
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(RES/"z04_pairs.csv", index=False); save_V(V, ZZ/"z04_delete.npz")
V5 = {(i, g): values(pair_paths(i, g), g) for i, g in pairs5()}; save_V(V5, ZZ/"z04_delete5.npz"); P(f"   다섯 묶음의 쌍(3y의 적합) {len(V5)}개의 값도 저장")
K = R[~R.excluded]; P("  제외 후 쌍 수: " + "; ".join(f"{KO[g]} {int((K.group == g).sum())}" for g in SEVEN) + f" — 합계 {len(K)}")
# ---- 음성 대조
P("\n== 음성 대조 (Z를 섞은 요약 통계): 계수의 z = 계수 / jackknife s.e.")
neg = []; zmax = 0.0; SDc = sd_common()
for model, keep in ((f"EAb_{NEGG}", lambda n: n.startswith("L5_")), (f"HL10_{NEGG}", lambda n: True)):
    z = np.load(RUN/f"NEG__{model}.npz"); zs = []
    for k, n in enumerate([strip(n) for n in z["names"]]):
        if n in SDc.index and keep(n): zz = float(z["coef"][k] / jse(z["part_delete"][:, k])); zs.append(f"{n} {zz:+.2f}"); zmax = max(zmax, abs(zz))
    assert len(zs) == (3 if model.startswith("EAb") else 6); s = f"  [{model}] h2 {float(z['h2_log']):.4f}; " + "; ".join(zs); P(s); neg.append(s)
s = f"  가장 큰 |z| = {zmax:.2f} — " + ("통과 (모두 3 미만)" if zmax < 3 else "기준(3 미만)을 넘음"); P(s); neg.append(s)
(RES/"z04_neg.txt").write_text("\n".join(neg), encoding="utf-8"); (RES/"z04_summary.txt").write_text("\n".join(log), encoding="utf-8")
