"""e25 z01: 일곱 조직 묶음의 활성 구간 주석(AB)과 활성을 맞춘 반분 주석(HL10), 그 LD 점수.
 정의는 e22 w03_actbin.py, e16 q01_annot_ldscores.py와 같고, 묶음 목록만 열두 묶음이다.
   효과 e = 칸(묶음 × 층위) 안 트랙 |효과| 최댓값, R_e = e의 백분위. 활성 R_a = 트랙별 대상 SNP 백분위의 최댓값을 다시 백분위로.
   AB1 = R_a ≥ 0.99, AB2 = 0.95–0.99, AB3 = 0.90–0.95, AB4 = 0.80–0.90.
   R_a ≥ 0.90인 SNP을 R_a의 1%p 구간 10개로 나누고, 구간 안 e의 백분위 ≥ 0.5 = H10, < 0.5 = Lo10.
 열두 묶음을 모두 만들고, 다섯 묶음의 결과가 기존 주석 표(exp3w, exp3q)와 한 칸도 다르지 않은지 확인한 뒤 일곱 묶음의 것만 쓴다.
 단계 (python -I -X utf8 z01_annot.py act <k> <K> | check | main <k> <K>):
   act   = 묶음 조각의 활성 R_a (exp3z/score/Ra_<g>.npy)
   check = 효과, 주석, 확인, 주석 표와 표준편차 표 저장. 확인(어긋나면 멈춘다):
           (1) 다섯 묶음의 AB, H10, Lo10이 기존 주석 표와 같다(다른 칸 0개). (2) 열두 묶음의 e 상위 5%가 기존 효과 주석 L5(exp3d)와 같다.
           (3) 구간 크기 1, 4, 5, 10% ± 0.05%p; H10, Lo10 각 5% ± 0.05%p. (4) 구간마다 H와 Lo의 R_a 평균 차이 < 0.001.
   main  = 염색체 조각의 LD 점수(일곱 묶음의 주석 126개)
 출력: exp3z/annot/{AB,HL10}_<g>/..., exp3z/annot_table.parquet, exp3z/annot_sd_common.csv, results/z01_check.txt
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import os, sys, subprocess
import numpy as np, pandas as pd
import pyarrow.parquet as pq
from pathlib import Path
STAGE = sys.argv[1]
EXP = Path(__file__).resolve().parents[1]; X = Path(f"{DATA}/exp3"); C3 = Path(f"{DATA}/exp3c"); Y = Path(f"{DATA}/exp3d"); L = Path(f"{DATA}/exp3l")
W = Path(f"{DATA}/exp3w"); Q3 = Path(f"{DATA}/exp3q"); O = Path(f"{DATA}/exp3z"); AN = O/"annot"; SC = O/"score"; AN.mkdir(parents=True, exist_ok=True); SC.mkdir(exist_ok=True); (EXP/"results").mkdir(exist_ok=True)
PF = X/"GRCh38"/"plink_files"; LDSC = Path(f"{DATA}/tools/ldsc/ldsc.py")
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; SEVEN = ["GI", "adipose", "cardiovascular", "epithelial_barrier", "neural_cells", "reproductive_endocrine", "skeletal_muscle"]
LING = FIVE + SEVEN; MODS = ["CAGE", "DNASE", "H3K27ac"]
ACT = {"CAGE": "CAGE_ACTIVE", "DNASE": "DNASE_ACTIVE", "CHIP_HISTONE": "CHIP_HISTONE_ACTIVE"}
ABIN = {"AB1": (.99, 1.01), "AB2": (.95, .99), "AB3": (.90, .95), "AB4": (.80, .90)}; WANT = {"AB1": .01, "AB2": .04, "AB3": .05, "AB4": .10}
TL = pd.read_csv(C3/"track_lineage.csv")
EFF = {(g, m): (TL.scorer + "::" + TL.key)[(TL.lineage == g) & (TL["mod"] == m)].tolist() for g in LING for m in MODS}
ACC = {(g, m): (TL.scorer.map(ACT) + "::" + TL.key)[(TL.lineage == g) & (TL["mod"] == m)].tolist() for g in LING for m in MODS}
assert all(len(v) > 0 for v in EFF.values())
T = pd.read_parquet(X/"targets.parquet")[["chr", "rsid", "atlas_variant"]]
def ab_cols(g): return [f"{b}_{g}_{m}" for b in ABIN for m in MODS]                     # e22 w03의 묶음 안 순서
def hl_cols(g): return [f"H10_{g}_{m}" for m in MODS] + [f"Lo10_{g}_{m}" for m in MODS]   # e16 q01의 묶음 안 순서
NAMES = [c for g in SEVEN for c in ab_cols(g)] + [c for g in SEVEN for c in hl_cols(g)]
GROUPS = {**{f"AB_{g}": ab_cols(g) for g in SEVEN}, **{f"HL10_{g}": hl_cols(g) for g in SEVEN}}
TAB = O/"annot_table.parquet"
def read_cols(src, cols):
    V = []
    for f in sorted(src.glob("part_*.parquet")):
        have = set(pq.read_schema(f).names); miss = [c for c in cols if c not in have]; assert not miss, f"{f.name}: 열 없음 {miss[:3]}"
        V.append(pd.read_parquet(f, columns=["atlas_variant"] + cols).set_index("atlas_variant").astype(np.float32))
    V = pd.concat(V); V = V[~V.index.duplicated()]
    return T[["atlas_variant"]].join(V, on="atlas_variant").drop(columns="atlas_variant")
def bim_snps(c): return pd.read_csv(PF/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1], names=["SNP"]).SNP

if STAGE == "act":
    k, K = int(sys.argv[2]), int(sys.argv[3])
    for g in LING[k::K]:
        out = SC/f"Ra_{g}.npy"
        if out.exists(): continue
        cols = sorted(set(c for m in MODS for c in ACC[(g, m)])); D = read_cols(L/"atlas_active", cols); assert int(D.isna().sum().sum()) == 0, "활성도 결측"
        R = np.zeros((len(T), len(MODS)))
        for j, m in enumerate(MODS):
            sc = None
            for c in ACC[(g, m)]:
                r = D[c].rank(pct=True).to_numpy(); sc = r if sc is None else np.maximum(sc, r)
            R[:, j] = pd.Series(sc).rank(pct=True).to_numpy()
        np.save(SC/f"Ra_{g}.tmp.npy", R); os.replace(SC/f"Ra_{g}.tmp.npy", out); P(f"활성도 {g} 완료 (트랙 {len(cols)}개)")
    sys.exit(0)

if STAGE == "check":
    # ---------- 효과 e, R_e ----------
    need = sorted(set(c for v in EFF.values() for c in v)); parts = sorted((C3/"atlas").glob("part_*.parquet")); P(f"효과: 트랙 열 {len(need)}개, 조각 {len(parts)}개")
    V = []
    for f in parts:
        have = set(pq.read_schema(f).names); cols = [c for c in need if c in have]
        D = pd.read_parquet(f, columns=["atlas_variant"] + cols).set_index("atlas_variant").astype(np.float32)
        V.append(pd.DataFrame({f"{g}_{m}": (D[[c for c in v if c in have]].max(1) if any(c in have for c in v) else np.nan) for (g, m), v in EFF.items()}, index=D.index))
    V = pd.concat(V); V = V[~V.index.duplicated()]
    Ev = T[["atlas_variant"]].join(V, on="atlas_variant").drop(columns="atlas_variant").reset_index(drop=True); del V
    assert int(Ev.isna().sum().sum()) == 0, "효과 결측"
    Re = Ev.rank(pct=True)
    # ---------- 주석 ----------
    ann = {"rsid": T.rsid.to_numpy()}; l5 = {}; desc = []
    P("주석 크기(대상 SNP %)와 구간별 H–Lo의 R_a 평균 차이 최대")
    for g in LING:
        Ra = np.load(SC/f"Ra_{g}.npy"); assert Ra.shape == (len(T), 3)
        for j, m in enumerate(MODS):
            k = f"{g}_{m}"; ra = Ra[:, j]; e = Ev[k].to_numpy(); l5[f"L5_{k}"] = (Re[k].to_numpy() >= .95).astype(np.int8)
            for b, (lo, hi) in ABIN.items():
                a = ((ra >= lo) & (ra < hi)).astype(np.int8); ann[f"{b}_{k}"] = a; assert abs(a.mean() - WANT[b]) <= .0005, (b, k, a.mean())
            act = ra >= .90; st = np.clip(np.floor(np.round(ra[act] * 100, 9)) - 90, 0, 9).astype(int)
            within = pd.Series(e[act]).groupby(st).rank(pct=True).to_numpy()
            h = np.zeros(len(T), np.int8); l = np.zeros(len(T), np.int8); idx = np.flatnonzero(act); h[idx[within >= .5]] = 1; l[idx[within < .5]] = 1
            ann[f"H10_{k}"] = h; ann[f"Lo10_{k}"] = l
            dra = pd.DataFrame({"st": st, "ra": ra[act], "h": within >= .5}).groupby(["st", "h"]).ra.mean().unstack(); dmax = float((dra[True] - dra[False]).abs().max())
            assert abs(h.mean() - .05) <= .0005 and abs(l.mean() - .05) <= .0005, ("반분 크기", k, h.mean(), l.mean()); assert len(dra) == 10 and dmax < .001, ("활성 맞춤", k, dmax)
            P(f"  {k:32s} " + " ".join(f"{b} {ann[f'{b}_{k}'].mean() * 100:.3f}" for b in ABIN) + f" | H10 {h.mean() * 100:.3f} Lo10 {l.mean() * 100:.3f} ΔR_a {dmax:.1e} | 트랙 {len(ACC[(g, m)])}개")
    P("확인 (3)·(4) 통과")
    ann = pd.DataFrame(ann).drop_duplicates("rsid").set_index("rsid")
    # ---------- 확인 (1): 다섯 묶음의 주석이 기존 주석 표와 같다 ----------
    bad = 0; n = 0
    for old, cols in ((pd.read_parquet(W/"annot_table.parquet"), [c for g in FIVE for c in ab_cols(g)]), (pd.read_parquet(Q3/"annot_table.parquet"), [c for g in FIVE for c in hl_cols(g)])):
        assert old.index.equals(ann.index), "주석 표의 SNP이 다르다"; bad += int((old[cols].to_numpy() != ann[cols].to_numpy()).sum()); n += len(cols)
    P(f"확인 (1) 다섯 묶음의 AB, H10, Lo10 주석 {n}개 — 기존 주석 표와 다른 칸 {bad}개"); assert bad == 0, "재현 실패 — 멈춘다"
    # ---------- 확인 (2): 열두 묶음의 e 상위 5% = 기존 L5 (전체 bim SNP) ----------
    Cq = pd.DataFrame(l5); Cq["rsid"] = T.rsid.to_numpy(); Cq = Cq.drop_duplicates("rsid").set_index("rsid"); bad = 0
    for c in range(1, 23):
        b = bim_snps(c); R = Cq.reindex(b).fillna(0).astype(np.int8).reset_index(drop=True)
        for nme in Cq.columns: bad += int((pd.read_csv(Y/"annot"/nme/f"{nme}.{c}.annot.gz", sep="\t").iloc[:, 0].to_numpy() != R[nme].to_numpy()).sum())
    P(f"확인 (2) 열두 묶음의 효과 주석 L5 {Cq.shape[1]}개 — 기존 주석과 다른 칸 {bad}개"); assert bad == 0, "재현 실패 — 멈춘다"
    # ---------- 기술: 효과 주석과의 겹침 ----------
    def jac(a, b): return (a & b).sum() / max((a | b).sum(), 1)
    P("\n기술(일곱 묶음): 효과 상위 5% SNP 가운데 같은 칸의 활성 상위 5% / 10% / 20%에 드는 비율 | H10–L5, Lo10–L5의 겹침(Jaccard)")
    for g in SEVEN:
        for m in MODS:
            k = f"{g}_{m}"; e5 = Cq[f"L5_{k}"].to_numpy() == 1; a = {b: ann[f"{b}_{k}"].to_numpy() == 1 for b in ABIN}; t5 = a["AB1"] | a["AB2"]; t10 = t5 | a["AB3"]; t20 = t10 | a["AB4"]
            P(f"  {k:32s} {t5[e5].mean() * 100:5.1f}% / {t10[e5].mean() * 100:5.1f}% / {t20[e5].mean() * 100:5.1f}% | H {jac(ann[f'H10_{k}'].to_numpy() == 1, e5):.2f} / Lo {jac(ann[f'Lo10_{k}'].to_numpy() == 1, e5):.2f}")
    out = ann[NAMES]; out.to_parquet(TAB, compression="zstd"); out.std(ddof=0).rename("sd_common").to_csv(O/"annot_sd_common.csv")
    P(f"\n주석 표 저장: {TAB} ({len(out):,} SNP × {out.shape[1]})"); P("통과")
    (EXP/"results"/"z01_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)

# ---------------- main: LD 점수 (염색체 조각) ----------------
assert STAGE == "main"
k, K = int(sys.argv[2]), int(sys.argv[3])
ann = pd.read_parquet(TAB); assert list(ann.columns) == NAMES, "주석 표 열이 다르다"
env = dict(os.environ, PYTHONIOENCODING="utf-8", MSYS_NO_PATHCONV="1")
for c in list(range(1, 23))[k::K]:
    out_all = AN/"_all"/f"all.{c}"; (AN/"_all").mkdir(exist_ok=True)
    b = bim_snps(c); Ac = ann.reindex(b).fillna(0).astype(np.int8).reset_index(drop=True)
    if not Path(f"{out_all}.l2.ldscore.gz").exists():
        Ac.to_csv(f"{out_all}.annot.gz", sep="\t", index=False, compression="gzip")
        r = subprocess.run(["python", "-W", "ignore", str(LDSC), "--l2", "--bfile", str(PF/f"1000G.EUR.hg38.{c}"), "--ld-wind-cm", "1", "--annot", f"{out_all}.annot.gz", "--thin-annot",
                            "--out", str(out_all), "--print-snps", str(X/"hm3_no_MHC.list.txt")], cwd=LDSC.parent, env=env, capture_output=True, text=True)
        if not Path(f"{out_all}.l2.ldscore.gz").exists(): raise SystemExit(f"chr{c} l2 실패\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    Ld = pd.read_csv(f"{out_all}.l2.ldscore.gz", sep="\t"); M = open(f"{out_all}.l2.M").read().split(); M5 = open(f"{out_all}.l2.M_5_50").read().split(); assert len(M) == len(NAMES) == len(M5)
    for gname, cols in GROUPS.items():
        d = AN/gname; d.mkdir(exist_ok=True); idx = [NAMES.index(x) for x in cols]
        Ld[["CHR", "SNP", "BP"] + [f"{x}L2" for x in cols]].to_csv(d/f"{gname}.{c}.l2.ldscore.gz", sep="\t", index=False, compression="gzip")
        Ac[cols].to_csv(d/f"{gname}.{c}.annot.gz", sep="\t", index=False, compression="gzip")
        open(d/f"{gname}.{c}.l2.M", "w").write("\t".join(M[i] for i in idx)); open(d/f"{gname}.{c}.l2.M_5_50", "w").write("\t".join(M5[i] for i in idx))
    P(f"chr{c} 완료")
(EXP/"results"/f"z01_main_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
