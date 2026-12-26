"""e26 a02: 쌍의 목록과 기존 적합의 경로를 확인한다. 회귀는 하지 않는다.
실행: python -I -X utf8 a02_inventory.py
출력: results/a02_inventory.csv, a02_inventory.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from alib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
U2 = lineage().set_index(["id", "lineage"]); EN_ = enriched(); ENS = set(EN_); G = grid(); T = traits(); rows = []
for i, g in G:
    u = U2.loc[(i, g)]; c = "enriched" if (i, g) in ENS else ("non-enriched" if u.p1 >= .05 else "between"); p = pair_paths(i, g)
    rows.append(dict(id=i, trait=T.trait[i], cls_trait=T.group[i], group=g, cls=c, z_sel=float(u.z), p_sel=float(u.p1), sumstats=panel_ss(i).exists(), old_fits=all(x.exists() for x in p.values()) if c == "enriched" else None))
for t in B14:
    p = bench_paths(t); rows.append(dict(id=t, trait=EN[t], cls_trait="bench", group=OWN[t], cls="own", sumstats=Path(SS14[t]).exists(), old_fits=all(x.exists() for x in p.values())))
R = pd.DataFrame(rows); R.to_csv(RES/"a02_inventory.csv", index=False); pan = R[R.cls_trait != "bench"]
P(f"패널 격자: GWAS {pan.id.nunique()}개 × 묶음 12개 = {len(pan)}쌍; " + ", ".join(f"{k} {int((pan.cls == k).sum())}쌍(GWAS {pan.id[pan.cls == k].nunique()}개)" for k in ("enriched", "non-enriched", "between")))
e = pan[pan.cls == "enriched"]; P(f"농축된 쌍의 선택 z: 최소 {e.z_sel.min():.2f}, 중앙값 {e.z_sel.median():.2f}, z ≥ 4인 쌍 {int((e.z_sel >= 4).sum())}개(GWAS {e.id[e.z_sel >= 4].nunique()}개)")
P("묶음마다 농축된 쌍: " + ", ".join(f"{KO[g]} {int((e.group == g).sum())}" for g in ALL12)); P("묶음마다 농축되지 않은 쌍: " + ", ".join(f"{KO[g]} {int(((pan.cls == 'non-enriched') & (pan.group == g)).sum())}" for g in ALL12))
c = pan.drop_duplicates("id").cls_trait.value_counts(); P("GWAS의 분류: " + ", ".join(f"{k} {int(v)}" for k, v in c.items()))
P(f"요약 통계가 없는 것 {int((~R.sumstats).sum())}개; 기존 적합(EAb, T3all, HL10)이 빠진 농축된 쌍 {int((e.old_fits == False).sum())}개, 14형질 {int((R[R.cls_trait == 'bench'].old_fits == False).sum())}개")
assert R.sumstats.all() and not (e.old_fits == False).any() and R[R.cls_trait == "bench"].old_fits.all()
(RES/"a02_inventory.txt").write_text("\n".join(log), encoding="utf-8")
