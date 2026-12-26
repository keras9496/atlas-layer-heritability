"""e23 x01: 입력 경로 확인, 주석 크기 표, 쌍과 적합 목록. 회귀는 하지 않는다.
실행: python -I -X utf8 x01_inventory.py
출력: results/x01_inventory.txt, x01_sizes.csv (묶음 × 층위의 공통 SNP 비율), x01_jobs.csv (적합 목록과 이미 있는지)
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from xlib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
bad = 0
def need(p, what):
    global bad
    ok = Path(p).exists(); bad += not ok; P(f"  {'있음' if ok else '없음'}  {what}: {p}")
P("== 입력")
for g in LIN:
    for cons in NEWCONS:
        if g not in GROUPS[cons]: continue
        for pre in refs(f"{KIND[cons]}_{g}"):
            miss = [c for c in range(1, 23) for ext in ("annot.gz", "l2.ldscore.gz", "l2.M", "l2.M_5_50") if not Path(f"{pre}{c}.{ext}").exists()]
            if miss: bad += 1; P(f"  없음  {pre} (파일 {len(miss)}개)")
P(f"  주석과 LD 점수: 빠진 묶음 {bad}개")
for p, what in ((E3/"measured_sd_common.csv", "실측 주석의 표준편차"), (L3/"annot_sd_common.csv", "예측 활성 주석의 표준편차"), (Y/"annot_sd_common.csv", "예측 효과 주석의 표준편차"),
                (J3/"blocks.npz", "정렬 블록 경계"), (J3/"snp_key.parquet", "SNP 열쇠"), (U3/"results"/"u02_lineage.csv", "농축된 쌍"), (E22/"results"/"w10_means.csv", "기존 묶음 평균"),
                (E22/"results"/"w10_contrasts.csv", "기존 차이"), (W/"runs"/"N_HEIGHT__BM_stromal.npz", "재현 확인 (가)"), (L3/"runs"/"BMD__A.npz", "재현 확인 (나)")):
    need(p, what)
E = pairs(); SDc = sd_common()
names = [f"{pre}_{g}_{m}" for g in FIVE for pre in ("M", "P", "A5") for m in ("CAGE", "DNASE", "H3K27ac")] + [f"L5_{g}_{m}" for g in LIN for m in ("CAGE", "DNASE", "H3K27ac", "H3K4me3", "H3K4me1")]
miss = [n for n in names if n not in SDc.index]; bad += len(miss); P(f"  표준편차 표에 없는 주석 {len(miss)}개 {miss[:5]}")
P("\n== 쌍")
P(f"  농축된 쌍 {len(E)}개, GWAS {E.id.nunique()}개; 다섯 묶음의 쌍 {int(E.lineage.isin(FIVE).sum())}개")
P("  " + "; ".join(f"{KO[g]} {int((E.lineage == g).sum())}" for g in LIN))
s = set(E[E.lineage == "stromal"].id); o = E[E.lineage.isin(NON)]; P(f"  stromal과 나머지 넷 가운데 하나 이상에 함께 농축된 GWAS {len(s & set(o.id))}개")
for i in sorted(set(E.id)): need(panel_ss(i), f"요약 통계 {i}") if not panel_ss(i).exists() else None
P(f"  패널 요약 통계: 빠진 것 {sum(not panel_ss(i).exists() for i in set(E.id))}개;  기존 균형(E)의 적합: 빠진 것 {sum(not fit_path(r.id, 'E', r.lineage).exists() for r in E.itertuples())}개")
P(f"  음성 대조와 재현 확인 (다)에 쓰는 GWAS: {neg_source()}")
# ---- 주석 크기: 공통 SNP 가운데 비율 (묶음 × 층위)
def size(pre):
    tot = None
    for c in range(1, 23):
        v = np.array(open(f"{pre}{c}.l2.M_5_50").read().split(), float); tot = v if tot is None else tot + v
    return tot / m_tot()
rows = []
for g in FIVE:
    for cons in ("A", "Ap", "B"):
        v = size(refs(f"{KIND[cons]}_{g}")[0]); rows.append(dict(group=g, construction=cons, first="CAGE", second="DNASE", size_first=v[0], size_second=v[1], size_H3K27ac=v[2]))
for g in LIN:
    v = {m: float(size(str(Y/"annot"/f"L5_{g}_{m}"/f"L5_{g}_{m}."))[0]) for m in ("CAGE", "DNASE", "H3K27ac", "H3K4me3", "H3K4me1")}
    rows.append(dict(group=g, construction="E", first="CAGE", second="DNASE", size_first=v["CAGE"], size_second=v["DNASE"], size_H3K27ac=v["H3K27ac"]))
    rows.append(dict(group=g, construction="C", first="H3K4me3", second="H3K4me1", size_first=v["H3K4me3"], size_second=v["H3K4me1"], size_H3K27ac=v["H3K27ac"]))
T = pd.DataFrame(rows); T["ratio_second_first"] = T.size_second / T.size_first; T.to_csv(RES/"x01_sizes.csv", index=False)
P("\n== 주석 크기 (공통 SNP 가운데 비율): 실측의 DNase/CAGE 크기 비")
for cons in ("A", "Ap"):
    P(f"  [{CNAME[cons]}] " + "; ".join(f"{KO[r.group]} {r.size_first * 100:.2f}%·{r.size_second * 100:.1f}% (비 {r.ratio_second_first:.1f})" for r in T[T.construction == cons].itertuples()))
P(f"  예측 주석(E, B, C)의 크기: {T[T.construction.isin(['E', 'B', 'C'])][['size_first', 'size_second']].to_numpy().min() * 100:.2f}%–{T[T.construction.isin(['E', 'B', 'C'])][['size_first', 'size_second']].to_numpy().max() * 100:.2f}%")
src = EXP.parent/"e04_measured_annotations"/"results"/"w01_sources.txt"
if src.exists(): P("  실측 시료(e04 w01_sources.txt): " + " | ".join(l.strip() for l in src.read_text(encoding="utf-8").splitlines() if l.strip().startswith("stromal") and "용어" in l))
# ---- 적합 목록
jobs = [dict(set=cons, key=r.id, model=f"{KIND[cons]}_{r.lineage}") for cons in NEWCONS for r in E.itertuples() if r.lineage in GROUPS[cons]]
jobs += [dict(set="bench", key=t, model=f"{KIND[cons]}_{OWN[t]}") for cons in NEWCONS for t in B14 if fit_path(t, cons, OWN[t]).parent == RUN]
jobs += [dict(set="neg", key="NEG", model=f"{KIND[cons]}_stromal") for cons in NEWCONS]
Jb = pd.DataFrame(jobs); Jb["exists"] = [(RUN/f"{r.key}__{r.model}.npz").exists() for r in Jb.itertuples()]; Jb.to_csv(RES/"x01_jobs.csv", index=False)
P("\n== 적합 목록"); P("  " + "; ".join(f"{k} {n}개" for k, n in Jb.groupby("set", sort=False).size().items()) + f" — 합계 {len(Jb)}개, 이미 있는 것 {int(Jb.exists.sum())}개")
for t in B14:
    for cons in ("E", "A", "B"):
        p = fit_path(t, cons, OWN[t])
        if p.parent != RUN and not p.exists(): bad += 1; P(f"  없음  14형질의 기존 적합 {t} {cons}: {p}")
P(f"\n빠진 것 {bad}개" + (" — 멈춘다" if bad else " — 통과")); (RES/"x01_inventory.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(1 if bad else 0)
