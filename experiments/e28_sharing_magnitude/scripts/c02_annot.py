"""e28 c02: 갈래(Sp, Md, Sh) × 효과 크기 두 구간의 주석 여섯 칸(SX6)과 그 LD 점수 (탐색 분석).
 lo = 자기 묶음의 DNase 효과 백분위 R_e 0.95 이상 0.975 미만, hi = 0.975 이상 (L5_<g>_DNASE의 아래 절반과 위 절반). 갈래는 e26 a01의 Sp, Md, Sh.
 단계 (python -I -X utf8 c02_annot.py check | main <k> <K>):
   check = 주석 표를 만든다. 확인(어긋나면 멈춘다): 열두 묶음에서 lo + hi == 그 갈래(exp4a 주석 표; 다른 칸 0), 여섯 칸이 서로 겹치지 않는다, lo와 hi의 크기가 각각 대상 공통 SNP의 2.5% ± 0.01%p.
   main  = 염색체 조각의 LD 점수(주석 72개; e26 a01과 같은 l2 호출). 염색체마다 bim 순서의 여섯 칸의 합이 기존 SP3_<g> 주석 파일과 같은지 다시 본다.
 출력: exp4c/annot/SX6_<g>/..., exp4c/annot_table.parquet, exp4c/annot_sd_common.csv, results/c02_check.txt, c02_cells.csv
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import os, sys, subprocess
import numpy as np, pandas as pd
from pathlib import Path
STAGE = sys.argv[1]
EXP = Path(__file__).resolve().parents[1]; X = Path(f"{DATA}/exp3"); AA = Path(f"{DATA}/exp4a"); O = Path(f"{DATA}/exp4c"); AN = O/"annot"; AN.mkdir(parents=True, exist_ok=True); (EXP/"results").mkdir(exist_ok=True)
PF = X/"GRCh38"/"plink_files"; LDSC = Path(f"{DATA}/tools/ldsc/ldsc.py")
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; SEVEN = ["GI", "adipose", "cardiovascular", "epithelial_barrier", "neural_cells", "reproductive_endocrine", "skeletal_muscle"]
LING = FIVE + SEVEN; CLS = ["Sp", "Md", "Sh"]; HALF = ["lo", "hi"]; CUT = .975
def cells(g): return [f"{k}_{h}_{g}" for k in CLS for h in HALF]
NAMES = [c for g in LING for c in cells(g)]; GROUPS = {f"SX6_{g}": cells(g) for g in LING}; TAB = O/"annot_table.parquet"
def bim_snps(c): return pd.read_csv(PF/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1], names=["SNP"]).SNP

if STAGE == "check":
    T = pd.read_parquet(X/"targets.parquet")[["rsid"]]; Re = np.load(O/"score"/"Re_DNASE.npy"); assert Re.shape == (len(T), 12)
    old = pd.read_parquet(AA/"annot_table.parquet", columns=[f"{k}_{g}" for g in LING for k in CLS]); assert old.index.equals(pd.Index(T.rsid)) and old.index.is_unique
    ann = {}; rows = []
    for j, g in enumerate(LING):
        r = Re[:, j]; lo = (r >= .95) & (r < CUT); hi = r >= CUT; assert abs(lo.mean() - .025) <= 1e-4 and abs(hi.mean() - .025) <= 1e-4, (g, lo.mean(), hi.mean())
        for k in CLS:
            a = old[f"{k}_{g}"].to_numpy() == 1; ann[f"{k}_lo_{g}"] = (a & lo).astype(np.int8); ann[f"{k}_hi_{g}"] = (a & hi).astype(np.int8)
            assert ((ann[f"{k}_lo_{g}"] + ann[f"{k}_hi_{g}"]) == old[f"{k}_{g}"].to_numpy()).all(), ("lo + hi != 갈래", k, g)
            for h, m in (("lo", a & lo), ("hi", a & hi)): rows.append(dict(group=g, cls=k, half=h, n=int(m.sum()), pct=float(m.mean() * 100), Re_mean=float(r[m].mean()), Re_median=float(np.median(r[m])), top1=float((r[m] >= .99).mean()), top01=float((r[m] >= .999).mean())))
        A = np.column_stack([ann[c] for c in cells(g)]); assert A.sum(1).max() == 1, ("겹침", g)
    out = pd.DataFrame(ann, index=old.index)[NAMES]; out.to_parquet(TAB, compression="zstd"); out.std(ddof=0).rename("sd_common").to_csv(O/"annot_sd_common.csv")
    R = pd.DataFrame(rows); R.to_csv(EXP/"results"/"c02_cells.csv", index=False)
    P("확인 통과: 열두 묶음에서 lo + hi == 갈래(다른 칸 0), 여섯 칸의 겹침 0, lo와 hi 각각 2.5%")
    P("칸의 크기(대상 공통 SNP %) | 칸 안의 R_e 평균")
    for g in LING:
        d = R[R.group == g].set_index(["cls", "half"]); P(f"  {g:24s} " + " ".join(f"{k}_{h} {d.pct[(k, h)]:.3f}" for k in CLS for h in HALF) + " | " + " ".join(f"{d.Re_mean[(k, h)]:.4f}" for k in CLS for h in HALF))
    m = R.groupby(["cls", "half"])[["pct", "Re_mean", "Re_median", "top1", "top01"]].median(); P("열두 묶음의 중앙값\n" + m.round(4).to_string())
    P(f"주석 표 저장: {TAB} ({len(out):,} SNP × {out.shape[1]})"); (EXP/"results"/"c02_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)

assert STAGE == "main"
k, K = int(sys.argv[2]), int(sys.argv[3]); ann = pd.read_parquet(TAB); assert list(ann.columns) == NAMES, "주석 표 열이 다르다"
env = dict(os.environ, PYTHONIOENCODING="utf-8", MSYS_NO_PATHCONV="1")
for c in list(range(1, 23))[k::K]:
    out_all = AN/"_all"/f"all.{c}"; (AN/"_all").mkdir(exist_ok=True)
    b = bim_snps(c); Ac = ann.reindex(b).fillna(0).astype(np.int8).reset_index(drop=True)
    for g in LING:                                                                 # bim 순서에서 여섯 칸의 합이 기존 SP3 주석 파일과 같다
        sp = pd.read_csv(AA/"annot"/f"SP3_{g}"/f"SP3_{g}.{c}.annot.gz", sep="\t"); assert list(sp.columns) == [f"{q}_{g}" for q in CLS] and len(sp) == len(b)
        for q in CLS: assert ((Ac[f"{q}_lo_{g}"].to_numpy() + Ac[f"{q}_hi_{g}"].to_numpy()) == sp[f"{q}_{g}"].to_numpy()).all(), f"chr{c} {g} {q}: 여섯 칸의 합이 기존 갈래와 다르다"
    if not Path(f"{out_all}.l2.ldscore.gz").exists():
        Ac.to_csv(f"{out_all}.annot.gz", sep="\t", index=False, compression="gzip")
        r = subprocess.run(["python", "-W", "ignore", str(LDSC), "--l2", "--bfile", str(PF/f"1000G.EUR.hg38.{c}"), "--ld-wind-cm", "1", "--annot", f"{out_all}.annot.gz", "--thin-annot",
                            "--out", str(out_all), "--print-snps", str(X/"hm3_no_MHC.list.txt")], cwd=LDSC.parent, env=env, capture_output=True, text=True)
        if not Path(f"{out_all}.l2.ldscore.gz").exists(): raise SystemExit(f"chr{c} l2 실패\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    Ld = pd.read_csv(f"{out_all}.l2.ldscore.gz", sep="\t"); M = open(f"{out_all}.l2.M").read().split(); M5 = open(f"{out_all}.l2.M_5_50").read().split(); assert len(M) == len(NAMES) == len(M5)
    for gname, cols in GROUPS.items():
        d = AN/gname; d.mkdir(exist_ok=True); ix = [NAMES.index(x) for x in cols]
        Ld[["CHR", "SNP", "BP"] + [f"{x}L2" for x in cols]].to_csv(d/f"{gname}.{c}.l2.ldscore.gz", sep="\t", index=False, compression="gzip")
        Ac[cols].to_csv(d/f"{gname}.{c}.annot.gz", sep="\t", index=False, compression="gzip")
        open(d/f"{gname}.{c}.l2.M", "w").write("\t".join(M[i] for i in ix)); open(d/f"{gname}.{c}.l2.M_5_50", "w").write("\t".join(M5[i] for i in ix))
    P(f"chr{c} 완료")
(EXP/"results"/f"c02_main_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
