"""e27 b03: 외부 GWAS를 하나씩 뺐을 때의 R1과 R3a의 통계량. b02 test가 끝난 뒤 돌린다.
 새 적합 없음: b02 test가 둔 쌍의 값과 delete 값(exp4b/b02_spb.npz, b02_old.npz)만 읽는다. R1–R3의 기준에는 들어가지 않는 요약이다.
   R3a: d_i(Sp) = 예상 조직 묶음의 q_Sp 평균 − 나머지 묶음의 평균. 예상 조직이 myeloid가 아닌 15개 GWAS의 단순 평균과, 하나씩 뺀 14개의 평균(공동 jackknife).
   R1:  농축된 쌍 전체에 평균 하나를 두는 가중 모형(blib.one_mean)의 M_DNASE(EAb의 DNase τ*)와 Δ_DNASE(HL10의 H10 − Lo10), 그리고 GWAS 하나의 쌍을 모두 뺀 값.
 표준오차는 200블록 jackknife, P는 0보다 크다는 단측 검정이다. 전체를 쓴 줄은 b02_tests.csv의 값과 같다.
실행: python -I -X utf8 b03_leave_one_out.py
출력: results/b03_leave_one_out.csv (what, estimate, se, z, p_one_sided)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from blib import *
EXT = external(); KEYS = [k for k in EXT.index if EXT.source[k] == "MVP"]; EXPD = {k: list(EXT.expected[k]) for k in KEYS}; PRIM = [k for k in KEYS if "myeloid" not in EXPD[k]]
VS = load_Q(BB/"b02_spb.npz"); VO = load_Q(BB/"b02_old.npz"); rows = []
def d_of(q, k): e = EXPD[k]; o = [g for g in ALL12 if g not in e]; return (float(np.mean([VS[(k, g)][q][0] for g in e]) - np.mean([VS[(k, g)][q][0] for g in o])), np.mean([VS[(k, g)][q][1] for g in e], 0) - np.mean([VS[(k, g)][q][1] for g in o], 0))
def avg(items): return float(np.mean([x[0] for x in items])), np.mean([x[1] for x in items], 0)
def out(label, e, dv): s = jse(dv); z = e / s; rows.append(dict(what=label, estimate=e, se=s, z=z, p_one_sided=float(stats.norm.sf(z)))); print(f"{label:70s} {e:+.2f} ± {s:.2f} (z {z:+.2f}, P {stats.norm.sf(z):.3g})")
a = avg([d_of("q_Sp", k) for k in PRIM]); out("R3a d(q_Sp): 15 GWAS", *a)
for x in PRIM: a = avg([d_of("q_Sp", k) for k in PRIM if k != x]); out(f"R3a d(q_Sp): without {x} {EXT.trait[x]}", *a)
EN_ = sorted(VO)
for q, lab in (("y_DNASE", "M_DNASE"), ("d_DNASE", "Delta_DNASE")):
    m = one_mean({p: VO[p][q] for p in EN_}, EN_); out(f"{lab}: all 52 pairs", m[0], m[1])
    for x in sorted({k for k, _ in EN_}):
        pp = [p for p in EN_ if p[0] != x]; m = one_mean({p: VO[p][q] for p in pp}, pp); out(f"{lab}: without {x} {EXT.trait[x]} ({len(pp)} pairs)", m[0], m[1])
pd.DataFrame(rows).to_csv(RES/"b03_leave_one_out.csv", index=False)
