"""e25 z02: 입력 경로 확인, 제외 목록, 쌍 수, 적합 목록. 회귀는 하지 않는다. z01_annot.py가 끝난 뒤에 돌린다.
실행: python -I -X utf8 z02_inventory.py
출력: results/z02_inventory.txt, z02_pairs.csv (쌍마다 형질 이름, 제외 여부, 최상위 묶음인지, e24의 주 분석에 있던 GWAS인지(열 in_3y)), z02_jobs.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from zzlib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
bad = 0
P("== 입력")
for g in SEVEN:
    for model in (f"EAb_{g}", f"HL10_{g}"):
        for pre in refs(model):
            miss = [c for c in range(1, 23) for ext in ("annot.gz", "l2.ldscore.gz", "l2.M", "l2.M_5_50") if not Path(f"{pre}{c}.{ext}").exists()]
            if miss: bad += 1; P(f"  없음  {pre} (파일 {len(miss)}개)")
SDc = sd_common(); names = [f"L5_{g}_{m}" for g in SEVEN for m in LAY] + [f"AB{b}_{g}_{m}" for b in range(1, 5) for g in SEVEN for m in LAY] + [f"{h}_{g}_{m}" for h in ("H10", "Lo10") for g in SEVEN for m in LAY]
miss = [n for n in names if n not in SDc.index]; bad += len(miss); P(f"  주석과 LD 점수: 빠진 묶음 {bad}개; 표준편차 표에 없는 주석 {len(miss)}개 {miss[:5]}")
for p in (J3/"blocks.npz", J3/"snp_key.parquet", E24/"results"/"y06_posthoc.csv", YY/"runs"/"T064__EAb_stromal.npz", YY/"runs"/"T064__HL10_stromal.npz"):
    if not Path(p).exists(): bad += 1; P(f"  없음  {p}")
PAIRS = pairs7(); EX = excluded(); T = traits(); TOP = top_group(); OLD = {i for i, _ in pairs5() if i not in EX}
miss = [(i, g) for i, g in PAIRS if not pair_paths(i, g)["T3all"].exists() or not panel_ss(i).exists()]; bad += len(miss); P(f"  패널의 T3all 적합 또는 요약 통계가 없는 쌍 {len(miss)}개")
miss = [(i, g) for i, g in pairs5() for k in ("EAb", "HL10") if not pair_paths(i, g)[k].exists()]; bad += len(miss); P(f"  3y의 적합이 없는 다섯 묶음의 쌍 {len(miss)}개")
R = pd.DataFrame([dict(id=i, group=g, trait=T.trait[i], category=T.group[i], excluded=i in EX, top_group=TOP[i], is_top=TOP[i] == g, in_3y=i in OLD) for i, g in PAIRS]); R.to_csv(RES/"z02_pairs.csv", index=False)
P("\n== 쌍 수"); K = R[~R.excluded]
for g in SEVEN: P(f"  {KO[g]:16s} 전체 {int((R.group == g).sum()):2d}, 제외 후 {int((K.group == g).sum()):2d}, 최상위 묶음인 쌍 {int(((K.group == g) & K.is_top).sum()):2d}, 3y에 없던 GWAS의 쌍 {int(((K.group == g) & ~K.in_3y).sum()):2d}")
P(f"  합계: 전체 {len(R)}, 제외 후 {len(K)} (GWAS {K.id.nunique()}개, 그 가운데 3y의 주 분석에 있던 것 {K[K.in_3y].id.nunique()}개), 빠진 쌍 {int(R.excluded.sum())}; 제외 후 쌍이 {NMIN}개 미만인 묶음: {[g for g in SEVEN if (K.group == g).sum() < NMIN]}")
P(f"  음성 대조에 쓰는 GWAS: {neg_source()} ({T.trait[neg_source()]}), 묶음 {NEGG}")
J = pd.DataFrame([dict(set=k, key=i, model=f"{k}_{g}") for k in ("EAb", "HL10") for i, g in PAIRS] + [dict(set="neg", key="NEG", model=f"{k}_{NEGG}") for k in ("EAb", "HL10")])
J["exists"] = [(RUN/f"{r.key}__{r.model}.npz").exists() for r in J.itertuples()]; J.to_csv(RES/"z02_jobs.csv", index=False)
P("\n== 적합 목록"); P("  " + "; ".join(f"{k} {n}개" for k, n in J.groupby("set", sort=False).size().items()) + f" — 합계 {len(J)}개, 이미 있는 것 {int(J.exists.sum())}개")
P(f"\n빠진 것 {bad}개" + (" — 멈춘다" if bad else " — 통과")); (RES/"z02_inventory.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(1 if bad else 0)
