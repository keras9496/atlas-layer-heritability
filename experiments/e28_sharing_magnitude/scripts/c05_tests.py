"""e28 c05: 갈래(Sp, Md, Sh)의 결과가 예측 효과의 크기로 설명되는지 — 효과 크기를 두 구간으로 나눈 뒤의 대비 (탐색 분석; 미리 정한 평가가 아니다).
 값은 c04의 SPx(칸 x = 갈래 × {lo: R_e 0.95–0.975, hi: R_e ≥ 0.975}). q_x = SNP 하나의 몫(계수 × M_5_50 / h²). 표준오차는 200블록 jackknife, GWAS에 걸친 평균은 공동 jackknife.
 (0) 모형의 점검: 두 칸을 크기로 가중해 다시 합친 q_k가 e26의 SPb q_k와 같은 결과를 내는가(쌍마다의 상관, 14형질의 자기 묶음 대비).
 (A) 14형질 × 다섯 묶음(선택 없음; e26 a05의 축 2와 같은 대비): 칸마다 자기 묶음의 값, 나머지 네 묶음의 평균, d = 자기 − 나머지.
     같은 효과 크기 구간 안의 갈래 대비(Sp − Sh), 같은 갈래 안의 효과 크기 대비(hi − lo).
 (B) 패널에서 분류가 있는 GWAS 28개 × 열두 묶음: 분류에 맞는 묶음 − 나머지 묶음 (e26과 같은 대비), 칸마다.
 (C) 모든 묶음의 평균(조직을 가리지 않는 수준): GWAS마다 묶음에 걸친 q의 평균(같은 가중과 칸의 크기 가중), GWAS에 걸친 평균. 패널 66개 × 열두 묶음, 14형질 × 다섯 묶음.
 (D) 칸이 싣는 유전력의 비율(쌍의 중앙값).
 출력: results/c05_bench_matrix.csv, c05_contrasts.csv, c05_summary.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from clib import *
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
OUT = []
def rec(**kw):
    kw["z"] = kw["estimate"] / kw["se"] if kw.get("se") else float("nan"); kw["p_two_sided"] = float(2 * stats.norm.sf(abs(kw["z"]))); OUT.append(kw); return kw
def fmt(k, d=2): return f"{k['estimate']:+.{d}f} ± {k['se']:.{d}f} (z {k['z']:+.1f})"
def mean_(items): return float(np.mean([a for a, _ in items])), np.mean([d for _, d in items], 0)                    # GWAS에 걸친 단순 평균과 그 delete 값
def wsum(items, w): w = np.asarray(w, float) / np.sum(w); return float(sum(wi * a for wi, (a, _) in zip(w, items))), sum(wi * d for wi, (_, d) in zip(w, items))
def sub(a, b): return (a[0] - b[0], a[1] - b[1])
VS = load_Q(CC/"c04_spx.npz"); V4 = load_Q(AA/"a04_spb.npz"); SZ = pd.read_csv(RES/"c04_sizes.csv").set_index(["group", "cell"]).M; T = traits()
GRID = [p for p in grid() if p in VS]; IDS = sorted({i for i, _ in GRID}); BEN = [(t, g) for t in B14 for g in FIVE]; assert all(p in VS for p in BEN) and all((i, g) in VS for i in IDS for g in ALL12), "값이 없는 쌍이 있다"
P(f"SPx 값: 패널 {len(GRID)}쌍(GWAS {len(IDS)}개 × 열두 묶음), 14형질 × 다섯 묶음 {len(BEN)}쌍")
QX = [f"q_{x}" for x in CELLS]
# ======================================================================================================================
P("\n== (0) 모형의 점검: 다시 합친 갈래의 q (SPx) 대 4a의 q (SPb)")
for k in CLS:
    a = np.array([VS[p][f"q_{k}"][0] for p in GRID + BEN]); b = np.array([V4[p][f"q_{k}"][0] for p in GRID + BEN])
    P(f"   q_{k}: 쌍 {len(a)}개의 상관 {np.corrcoef(a, b)[0, 1]:.4f}, 차이(SPx − SPb)의 중앙값 {np.median(a - b):+.3f}, 절대 차이의 중앙값 {np.median(np.abs(a - b)):.3f} (SPb 값의 표준편차 {b.std():.2f})")
SETS = {"14 traits": B14, "11 non-myeloid traits": [t for t in B14 if OWN[t] != "myeloid"]}
def own_other(V, q, t):
    o = [g for g in FIVE if g != OWN[t]]; a = V[(t, OWN[t])][q]; b = (float(np.mean([V[(t, g)][q][0] for g in o])), np.mean([V[(t, g)][q][1] for g in o], 0)); return a, b
for k in ("Sp", "Sh"):
    for name, ts in SETS.items():
        for lab, V in (("SPb(4a)", V4), ("SPx 다시 합침", VS)):
            e, dv = mean_([sub(*own_other(V, f"q_{k}", t)) for t in ts]); kk = rec(part="0", set=name, quantity=f"q_{k}", contrast=f"own − mean of other four [{lab}]", estimate=e, se=jse(dv)); P(f"   d(q_{k}) [{name:22s}] {lab:14s} {fmt(kk)}")
# ======================================================================================================================
P("\n== (A) 14형질 × 다섯 묶음: 칸마다 자기 묶음의 q, 나머지 네 묶음의 평균, d = 자기 − 나머지 (형질에 걸친 단순 평균, 공동 jackknife)")
m2 = []
for t in B14:
    for g in FIVE:
        r = dict(trait=t, name=EN[t], group=g, own=OWN[t] == g)
        for q in QX + [f"en_{x}" for x in CELLS] + ["q_all_lo", "q_all_hi"]: r[q] = VS[(t, g)][q][0]; r[q + "_se"] = jse(VS[(t, g)][q][1])
        m2.append(r)
pd.DataFrame(m2).to_csv(RES/"c05_bench_matrix.csv", index=False)
A = {}
for name, ts in SETS.items():
    P(f"   [{name}]            자기 묶음              나머지 네 묶음           d = 자기 − 나머지        d > 0인 형질")
    for x in CELLS + ["all_lo", "all_hi"]:
        oo = [own_other(VS, f"q_{x}", t) for t in ts]; own = mean_([a for a, _ in oo]); oth = mean_([b for _, b in oo]); d = mean_([sub(a, b) for a, b in oo]); A[(name, x)] = dict(own=own, oth=oth, d=d)
        ko = rec(part="A", set=name, quantity=f"q_{x}", contrast="own group", estimate=own[0], se=jse(own[1])); kt = rec(part="A", set=name, quantity=f"q_{x}", contrast="mean of other four", estimate=oth[0], se=jse(oth[1]))
        kd = rec(part="A", set=name, quantity=f"q_{x}", contrast="own − mean of other four", estimate=d[0], se=jse(d[1]), n_positive=int(sum(a[0] - b[0] > 0 for a, b in oo)), n=len(ts))
        P(f"     {x:7s} {fmt(ko):>24s} {fmt(kt):>24s} {fmt(kd):>24s}   {kd['n_positive']}/{len(ts)}")
    P("     -- 같은 효과 크기 구간 안에서 갈래의 대비")
    for h in HALF:
        for lab, key, sgn in (("자기 묶음: Sp − Sh", "own", 1), ("나머지 묶음: Sh − Sp", "oth", -1), ("d(Sp) − d(Sh)", "d", 1)):
            a, b = A[(name, f"Sp_{h}")][key], A[(name, f"Sh_{h}")][key]; c = sub(a, b) if sgn == 1 else sub(b, a); kk = rec(part="A", set=name, quantity=f"q, {h}", contrast=lab, estimate=c[0], se=jse(c[1])); P(f"     {h}  {lab:22s} {fmt(kk)}")
    P("     -- 같은 갈래 안에서 효과 크기의 대비 (hi − lo)")
    for k in CLS + ["all"]:
        s = []
        for lab, key in (("자기 묶음", "own"), ("나머지 묶음", "oth"), ("d", "d")):
            c = sub(A[(name, f"{k}_hi")][key], A[(name, f"{k}_lo")][key]); kk = rec(part="A", set=name, quantity=f"q_{k}", contrast=f"hi − lo: {lab}", estimate=c[0], se=jse(c[1])); s.append(f"{lab} {fmt(kk)}")
        P(f"     {k:4s} " + "; ".join(s))
P("   형질마다 d (q): " + "; ".join(f"{EN[t]} " + " ".join(f"{x} {sub(*own_other(VS, f'q_{x}', t))[0]:+.1f}" for x in ("Sp_lo", "Sp_hi", "Sh_lo", "Sh_hi")) for t in B14))
# ======================================================================================================================
CONC = {"BR": ["CNS_tissue", "neural_cells"], "S": ["stromal"], "BI": ["lymphoid", "myeloid"], "LL": ["liver"]}; CLSS = {i: T.group[i] for i in IDS}; ids28 = [i for i in IDS if CLSS[i] in CONC]
P(f"\n== (B) 패널에서 분류가 있는 GWAS {len(ids28)}개: 분류에 맞는 묶음의 평균 − 나머지 묶음의 평균 (열두 묶음, 선택 없음; 4a와 같은 대비)")
B = {}
for x in CELLS + ["all_lo", "all_hi"]:
    D = {}
    for i in ids28:
        c = CONC[CLSS[i]]; o = [g for g in ALL12 if g not in c]; q = f"q_{x}"
        D[i] = ((float(np.mean([VS[(i, g)][q][0] for g in c])), np.mean([VS[(i, g)][q][1] for g in c], 0)), (float(np.mean([VS[(i, g)][q][0] for g in o])), np.mean([VS[(i, g)][q][1] for g in o], 0)))
    con = mean_([a for a, _ in D.values()]); oth = mean_([b for _, b in D.values()]); d = mean_([sub(a, b) for a, b in D.values()]); B[x] = dict(own=con, oth=oth, d=d)
    kc = rec(part="B", set="28 classified", quantity=f"q_{x}", contrast="concordant groups", estimate=con[0], se=jse(con[1])); ko = rec(part="B", set="28 classified", quantity=f"q_{x}", contrast="other groups", estimate=oth[0], se=jse(oth[1]))
    kd = rec(part="B", set="28 classified", quantity=f"q_{x}", contrast="concordant − other groups", estimate=d[0], se=jse(d[1]), n_positive=int(sum(a[0] - b[0] > 0 for a, b in D.values())), n=len(D))
    P(f"     {x:7s} 맞는 묶음 {fmt(kc):>24s} | 나머지 {fmt(ko):>24s} | 차이 {fmt(kd):>24s}   양수 {kd['n_positive']}/{len(D)}")
for h in HALF:
    c = sub(B[f"Sp_{h}"]["d"], B[f"Sh_{h}"]["d"]); kk = rec(part="B", set="28 classified", quantity=f"q, {h}", contrast="d(Sp) − d(Sh)", estimate=c[0], se=jse(c[1])); c2 = sub(B[f"Sh_{h}"]["oth"], B[f"Sp_{h}"]["oth"]); k2 = rec(part="B", set="28 classified", quantity=f"q, {h}", contrast="other groups: Sh − Sp", estimate=c2[0], se=jse(c2[1]))
    P(f"     {h}  d(Sp) − d(Sh) {fmt(kk)}; 나머지 묶음에서 Sh − Sp {fmt(k2)}")
# ======================================================================================================================
P("\n== (C) 모든 묶음의 평균 (조직을 가리지 않는 수준): GWAS마다 묶음에 걸친 q의 평균 → GWAS에 걸친 단순 평균 (공동 jackknife)")
C = {}
for sname, ids, groups, V in (("panel 66 × 12", IDS, ALL12, VS), ("bench 14 × 5", B14, FIVE, VS)):
    P(f"   [{sname}]             같은 가중                 칸의 크기 가중            양수인 GWAS(같은 가중)")
    for x in CELLS + ["all_lo", "all_hi"]:
        if x.startswith("all"): w = [sum(SZ[(g, f"{k}_{x[4:]}")] for k in CLS) for g in groups]
        else: w = [SZ[(g, x)] for g in groups]
        eq = [mean_([V[(i, g)][f"q_{x}"] for g in groups]) for i in ids]; sw = [wsum([V[(i, g)][f"q_{x}"] for g in groups], w) for i in ids]; C[(sname, x, "eq")] = mean_(eq); C[(sname, x, "sw")] = mean_(sw)
        ke = rec(part="C", set=sname, quantity=f"q_{x}", contrast="all-group mean (equal weights)", estimate=C[(sname, x, "eq")][0], se=jse(C[(sname, x, "eq")][1]), n_positive=int(sum(a > 0 for a, _ in eq)), n=len(ids))
        ks = rec(part="C", set=sname, quantity=f"q_{x}", contrast="all-group mean (size weights)", estimate=C[(sname, x, "sw")][0], se=jse(C[(sname, x, "sw")][1]), n_positive=int(sum(a > 0 for a, _ in sw)), n=len(ids))
        P(f"     {x:7s} {fmt(ke):>24s} {fmt(ks):>24s}   {ke['n_positive']}/{len(ids)}")
    for wt, wl in (("eq", "같은 가중"), ("sw", "크기 가중")):
        s = []
        for lab, a, b in [("Sh_lo − Sp_lo", "Sh_lo", "Sp_lo"), ("Sh_hi − Sp_hi", "Sh_hi", "Sp_hi"), ("Sh_lo − Md_lo", "Sh_lo", "Md_lo"), ("Sh_hi − Md_hi", "Sh_hi", "Md_hi"), ("Sp: hi − lo", "Sp_hi", "Sp_lo"), ("Md: hi − lo", "Md_hi", "Md_lo"), ("Sh: hi − lo", "Sh_hi", "Sh_lo"), ("all: hi − lo", "all_hi", "all_lo")]:
            c = sub(C[(sname, a, wt)], C[(sname, b, wt)]); kk = rec(part="C", set=sname, quantity="q", contrast=f"{lab} ({'equal' if wt == 'eq' else 'size'} weights)", estimate=c[0], se=jse(c[1])); s.append(f"{lab} {fmt(kk)}")
        P(f"     -- 대비({wl}): " + "; ".join(s))
for k in CLS:
    e = mean_([mean_([V4[(i, g)][f"q_{k}"] for g in ALL12]) for i in IDS]); kk = rec(part="C", set="panel 66 × 12", quantity=f"q_{k} [SPb, 4a]", contrast="all-group mean (equal weights)", estimate=e[0], se=jse(e[1])); P(f"     참고 — 4a의 SPb q_{k}: {fmt(kk)}")
# ======================================================================================================================
P("\n== (D) 칸이 싣는 유전력의 비율 (쌍의 중앙값, %) | 칸의 크기(공통 SNP %, 묶음의 중앙값)")
ENS = set(enriched()); MT = m_tot(); size = {x: float(np.median([SZ[(g, x)] / MT * 100 for g in ALL12])) for x in CELLS}
for name, ps in (("패널의 농축된 쌍", [p for p in GRID if p in ENS]), ("패널의 모든 쌍", GRID), ("14형질의 자기 묶음", [(t, OWN[t]) for t in B14])):
    P(f"   {name} ({len(ps)}쌍): " + "  ".join(f"{x} {np.median([VS[p][f'ph_{x}'][0] for p in ps]) * 100:5.2f}" for x in CELLS) + f"  | L5 전체 {np.median([VS[p]['ph_L5'][0] for p in ps]) * 100:5.2f}")
    for x in CELLS: rec(part="D", set=name, quantity=f"ph_{x}", contrast="median over pairs (%)", estimate=float(np.median([VS[p][f"ph_{x}"][0] for p in ps]) * 100), se=0.0, n=len(ps))
P("   칸의 크기: " + "  ".join(f"{x} {size[x]:5.2f}" for x in CELLS))
pd.DataFrame(OUT).to_csv(RES/"c05_contrasts.csv", index=False); (RES/"c05_summary.txt").write_text("\n".join(log), encoding="utf-8")
