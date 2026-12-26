"""e27 b01: 외부 GWAS 요약 통계 정리와 QC. 서열 모델 주석은 하나도 쓰지 않는다(baselineLD와 패널의 요약 통계만).
 단계 (python -I -X utf8 b01_munge_qc.py head | munge [key ...] | ref | h2 <k> <K> | rg <k> <K> | table):
   head  = 내려받은 파일의 첫 줄들(열 이름 확인용).
   munge = rsID·효과/비효과 대립유전자·Z → SNV만, HapMap3 no-MHC → munge_sumstats.py (--signed-sumstats Z,0; e13 n01, e17 r01과 같다) → exp4b/sumstats/<key>.sumstats.gz (SNP A1 A2 N Z; 패널과 같은 꼴).
           정량 형질 Z = β / SE.  MVP 이분형(SE가 #NA) Z = sign(log OR) × Φ⁻¹(1 − P/2), N = 유효 표본 수 4 / (1/환자 + 1/대조).
           rsID가 없는 파일(MAGIC)은 GRCh37 위치로 HapMap3 SNP를 찾고, 대립유전자 쌍이 1000G와 같은 것(가닥 뒤집힘 포함)만 남긴다.
   ref   = 유전상관에 쓰는 LD 점수: baselineLD의 base 열(전체 SNP의 LD 점수)만 떼어 exp4b/ref/base.<chr>.에 둔다.
   h2    = baselineLD v2.2만 넣은 적합(blib.runner, 모형 BASE; 블록은 e09 정렬 경계). h2_z = h² / s.e.
   rg    = 외부 GWAS마다 패널 106개 전부와의 교차 형질 LDSC (ldsc_bv의 --rg; b01_rg_run.py). 가장 가까운 패널 형질 = rg²가 가장 큰 것.
   table = QC 표: HapMap3 SNP ≥ 850,000; h2_z ≥ 6.0 (OCD·전신경화증 ≥ 4.5); 가장 가까운 패널 형질과 rg² ≤ 0.80; 그 적합의 절편이 |절편| > 0.05이고 |z| > 3이면 뺀다.
 출력: results/b01_munge.txt, b01_rg.csv, b01_qc.csv, b01_qc.txt
"""
import sys, os, re, gzip, subprocess, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from blib import *
STAGE = sys.argv[1]; RAW = BB/"raw"; SS = BB/"sumstats"; REF = BB/"ref"; RG = BB/"rg"
for d in (SS, REF, RG, RUN): d.mkdir(parents=True, exist_ok=True)
LDSC = DATA/"tools"/"ldsc"; env = dict(os.environ, PYTHONIOENCODING="utf-8", MSYS_NO_PATHCONV="1"); EXT = external()
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def raw_file(k):
    d = RAW/k; f = [p for p in d.iterdir() if not p.name.endswith(".done")] if d.exists() else []; done = [p for p in (d.iterdir() if d.exists() else []) if p.name.endswith(".done")]
    return f[0] if len(f) == 1 and done else None
def opener(f):
    with open(f, "rb") as fh: gz = fh.read(2) == b"\x1f\x8b"
    return (lambda: gzip.open(f, "rt", encoding="utf-8", errors="replace")) if gz else (lambda: open(f, "rt", encoding="utf-8", errors="replace"))
if STAGE == "head":
    for k in EXT.index:
        f = raw_file(k)
        if f is None: P(f"[{k}] 아직 없음"); continue
        with opener(f)() as fh: lines = [next(fh).rstrip("\n")[:400] for _ in range(3)]
        P(f"[{k}] {EXT.trait[k]} — {f.name} ({f.stat().st_size / 1e6:.0f} MB)"); [P("    " + l) for l in lines]
    sys.exit(0)
# 형질 → 열 대응. kind: beta(Z = β/SE), or_p(Z = sign(log OR) × Φ⁻¹(1 − P/2)), or_se(Z = log OR / SE). n: 열 이름, "neff"(환자·대조 열에서), 또는 표의 수.
MVPQ = dict(sep="\t", rs="rsid", ea="effect_allele", oa="other_allele", b="beta", se="standard_error", p="p_value", frq="effect_allele_frequency", n="n", kind="beta")
MVPB = dict(sep="\t", rs="rsid", ea="effect_allele", oa="other_allele", b="odds_ratio", p="p_value", frq="effect_allele_frequency", nca="num_cases", nco="num_controls", kind="or_p")
MAGIC = dict(sep="\t", chr="chromosome", bp="base_pair_location", ea="effect_allele", oa="other_allele", b="beta", se="standard_error", p="p_value", n="sample_size", kind="beta", build="GRCh37")
SPEC = {**{k: MVPQ for k in ("X01", "X02", "X03", "X09", "X13", "X19", "X20")}, **{k: MVPB for k in ("X06", "X07", "X08", "X10", "X12", "X14", "X15", "X17", "X18")}, "X04": MAGIC, "X05": MAGIC}
SPEC_EXTRA = Path(__file__).with_name("b01_spec_extra.py")                     # X11, X16, X21의 열 대응
if SPEC_EXTRA.exists(): exec(SPEC_EXTRA.read_text(encoding="utf-8"))
HM3 = set(pd.read_csv(X/"hm3_no_MHC.list.txt", header=None)[0]); COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
def posmap():
    """GRCh37 (염색체, 위치) → HapMap3 rsID와 1000G의 대립유전자 쌍."""
    w = pd.concat([pd.read_csv(X/"1000G_Phase3_weights_hm3_no_MHC"/f"weights.hm3_noMHC.{c}.l2.ldscore.gz", sep="\t", usecols=["CHR", "SNP", "BP"]) for c in range(1, 23)])
    b = pd.concat([pd.read_csv(BL/"plink_files"/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1, 4, 5], names=["SNP", "B1", "B2"]) for c in range(1, 23)]).drop_duplicates("SNP")
    w = w[w.SNP.isin(HM3)].merge(b, on="SNP"); assert not w.duplicated(["CHR", "BP"]).any(); return w
def munge(inp, out):
    subprocess.run(["python", "-W", "ignore", "munge_sumstats.py", "--sumstats", str(inp), "--signed-sumstats", "Z,0", "--out", str(out)], cwd=LDSC, check=True, env=env, capture_output=True)
    t = open(f"{out}.log", encoding="utf-8").read(); P(f"  munge {Path(out).name}: {t[t.find('Writing'):].splitlines()[0]}")
    P("  " + " | ".join(l.split(' - INFO - ')[-1].strip() for l in t.splitlines() if "Mean chi^2" in l or "Lambda GC" in l or "Max chi^2" in l))
if STAGE == "munge":
    keys = sys.argv[2:] or list(EXT.index); PM = None
    for k in keys:
        f = raw_file(k); out = ext_ss(k)
        if out.exists(): continue
        if f is None or k not in SPEC: P(f"[{k}] {'파일이 아직 없다' if f is None else '열 대응이 아직 없다'} — 건너뜀"); continue
        c = dict(SPEC[k]); sep = c.pop("sep"); kind = c.pop("kind"); build = c.pop("build", None); fixn = c.pop("fixn", None); pre = c.pop("pre", None); nmul = c.pop("nmul", None); cols = {v: kk for kk, v in c.items()}; parts = []; n0 = 0; t0 = time.time()
        if "rs" not in c and PM is None: PM = posmap()
        for ch in pd.read_csv(f, sep=sep, usecols=list(cols), chunksize=3_000_000, low_memory=False, dtype=str, na_values=["#NA", "NA", "", ".", "nan"]):
            n0 += len(ch); ch = ch.rename(columns=cols)
            if "rs" in c: ch = ch[ch.rs.isin(HM3)]
            else:
                assert build == "GRCh37"; ch = ch[ch.chr.isin([str(i) for i in range(1, 23)])].copy(); ch["CHR"] = ch.chr.astype(int); ch["BP"] = pd.to_numeric(ch.bp, errors="coerce"); ch = ch.merge(PM, on=["CHR", "BP"]).rename(columns={"SNP": "rs"})
            parts.append(ch)
        M = pd.concat(parts, ignore_index=True); n1 = len(M); M["ea"] = M.ea.astype(str).str.upper(); M["oa"] = M.oa.astype(str).str.upper()
        if pre is not None: M = pre(M)
        M = M[M.ea.isin(list("ACGT")) & M.oa.isin(list("ACGT")) & (M.ea != M.oa)].copy()
        if "rs" not in c:                                                       # 위치로 찾은 SNP: 대립유전자 쌍이 1000G와 같아야 한다(가닥 뒤집힘 포함)
            a = M.ea + M.oa; b1 = M.B1 + M.B2; b2 = M.B2 + M.B1; fl = M.ea.map(COMP) + M.oa.map(COMP); ok = (a == b1) | (a == b2) | (fl == b1) | (fl == b2); P(f"  [{k}] 위치로 찾은 {len(M):,}행 가운데 대립유전자 쌍이 1000G와 다른 것 {int((~ok).sum()):,}행을 뺀다"); M = M[ok]
        for col in [x for x in ("b", "se", "p", "frq", "n", "nca", "nco") if x in M.columns]: M[col] = pd.to_numeric(M[col], errors="coerce")
        if fixn: M["n"] = 4 / (1 / float(EXT.n_or_cases[k]) + 1 / float(EXT.controls[k]))                 # N 열이 없는 파일: 표의 환자·대조 수에서 낸 유효 표본 수
        if nmul: M["n"] = nmul * M.n
        if "nca" in M.columns and "n" not in M.columns: M["n"] = 4 / (1 / M.nca + 1 / M.nco)
        if kind == "beta": M = M[(M.se > 0) & M.b.notna()]; M["Z"] = M.b / M.se
        elif kind == "or_se": M = M[(M.b > 0) & (M.se > 0)]; M["Z"] = np.log(M.b) / M.se
        elif kind == "or_p": M = M[(M.b > 0) & M.p.notna()]; M["Z"] = np.sign(np.log(M.b)) * stats.norm.isf(M.p.clip(lower=1e-323) / 2)
        M = M[M.n.notna() & (M.n > 0) & M.p.notna() & np.isfinite(M.Z)].drop_duplicates("rs")
        o = M.rename(columns={"rs": "SNP", "ea": "A1", "oa": "A2", "p": "P", "n": "N", "frq": "FRQ"}); o = o[[x for x in ("SNP", "A1", "A2", "Z", "P", "N", "FRQ") if x in o.columns]]; cov = len(o) / len(HM3)
        P(f"[{k}] {EXT.trait[k]} ({f.name}): 전체 {n0:,}행 → HapMap3 no-MHC {n1:,}행 → SNV {len(o):,}개 ({cov * 100:.0f} %), N 중앙값 {o.N.median():,.0f} (범위 {o.N.min():,.0f}–{o.N.max():,.0f}), 파일 P가 0인 SNP {int((o.P <= 0).sum()):,}개, |Z| 최대 {o.Z.abs().max():.1f} ({(time.time() - t0) / 60:.1f}분)")
        tmp = SS/f"{k}_in_hm3.tsv"; o.to_csv(tmp, sep="\t", index=False); munge(tmp, SS/f"{k}_munged")
        d = pd.read_csv(SS/f"{k}_munged.sumstats.gz", sep="\t").dropna(subset=["Z", "N"]).drop_duplicates("SNP")[["SNP", "A1", "A2", "N", "Z"]]; d.to_csv(out, sep="\t", index=False, compression="gzip"); tmp.unlink()
        P(f"  → {out.name}: SNP {len(d):,}개, N 중앙값 {d.N.median():,.0f}, 평균 χ² {(d.Z ** 2).mean():.3f}")
        with open(RES/"b01_munge.txt", "a", encoding="utf-8") as fh: fh.write("\n".join(log) + "\n"); log.clear()
    sys.exit(0)
if STAGE == "ref":
    for c in range(1, 23):
        d = pd.read_csv(BL/"baselineLD_v2.2"/f"baselineLD.{c}.l2.ldscore.gz", sep="\t", usecols=["CHR", "SNP", "BP", "baseL2"]); d.to_csv(REF/f"base.{c}.l2.ldscore.gz", sep="\t", index=False, compression="gzip")
        for s in ("M", "M_5_50"): open(REF/f"base.{c}.l2.{s}", "w").write(open(BL/"baselineLD_v2.2"/f"baselineLD.{c}.l2.{s}").read().split()[0])
    print("ref 완료"); sys.exit(0)
HAVE = [k for k in EXT.index if ext_ss(k).exists()]
if STAGE == "h2":
    k_, K = int(sys.argv[2]), int(sys.argv[3]); run = runner()
    for k in HAVE[k_::K]:
        try: run(ext_ss(k), "BASE", RUN/f"{k}__BASE")
        except EmptyBlock as e: Path(RUN/f"{k}__BASE.FAILED.txt").write_text(str(e), encoding="utf-8")
        print(k, "h2 완료", flush=True)
    sys.exit(0)
PANEL = list(traits().index)
if STAGE == "rg":
    k_, K = int(sys.argv[2]), int(sys.argv[3])
    for k in HAVE[k_::K]:
        if (RG/f"{k}.log").exists() and "Summary of Genetic Correlation Results" in open(RG/f"{k}.log", encoding="utf-8", errors="replace").read(): continue
        r = subprocess.run(["python", "-I", "-W", "ignore", str(Path(__file__).with_name("b01_rg_run.py")), str(BV), str(RG/k), "--rg", ",".join([str(ext_ss(k))] + [str(panel_ss(i)) for i in PANEL]), "--ref-ld-chr", str(REF/"base."), "--w-ld-chr", str(BL/"weights"/"weights.hm3_noMHC.")],
                           env=env, capture_output=True, text=True); print(k, "rg 완료" if r.returncode == 0 else f"rg 실패\n{r.stdout[-800:]}\n{r.stderr[-800:]}", flush=True)
    sys.exit(0)
assert STAGE == "table"
T = traits(); rows = []; rgrows = []
for k in EXT.index:
    r = dict(key=k, trait=EXT.trait[k], source=EXT.source[k], expected=EXT.expected_groups[k], downloaded=raw_file(k) is not None, munged=ext_ss(k).exists())
    if r["munged"]:
        d = pd.read_csv(ext_ss(k), sep="\t"); r.update(n_snp=len(d), n_median=float(d.N.median()), mean_chi2=float((d.Z ** 2).mean()))
        lg = RUN/f"{k}__BASE.log"
        if lg.exists():
            t = open(lg, encoding="utf-8").read(); m = re.search(r"Total Observed scale h2: ([\d.eE+-]+) \(([\d.eE+-]+)\)", t); h, se = float(m.group(1)), float(m.group(2)); m2 = re.search(r"Intercept: ([\d.eE+-]+) \(([\d.eE+-]+)\)", t); m3 = re.search(r"Lambda GC: ([\d.eE+-]+)", t)
            r.update(h2=h, h2_se=se, h2_z=h / se, intercept=float(m2.group(1)), intercept_se=float(m2.group(2)), lambda_gc=float(m3.group(1)))
        lg = RG/f"{k}.log"
        if lg.exists() and "Summary of Genetic Correlation Results" in (t := open(lg, encoding="utf-8", errors="replace").read()):
            tb = t[t.index("Summary of Genetic Correlation Results"):].splitlines()[1:]; hd = tb[0].split(); q = []
            for line in tb[1:]:
                w = line.split()
                if len(w) != len(hd): break
                q.append(dict(zip(hd, w)))
            q = pd.DataFrame(q); q["id"] = q.p2.map(lambda s: Path(s).name.split(".")[0])
            for c_ in ("rg", "se", "z", "p", "gcov_int", "gcov_int_se"): q[c_] = pd.to_numeric(q[c_], errors="coerce")
            q["key"] = k; q["panel_trait"] = q.id.map(T.trait); q["int_z"] = q.gcov_int / q.gcov_int_se; rgrows.append(q[["key", "id", "panel_trait", "rg", "se", "z", "p", "gcov_int", "gcov_int_se", "int_z"]])
            v = q.dropna(subset=["rg"]); v = v[v.se < .25] if (v.se < .25).any() else v; b = v.loc[(v.rg ** 2).idxmax()]          # 가장 가까운 패널 형질: rg의 표준오차가 0.25 미만인 것 가운데 rg²가 가장 큰 것
            r.update(nearest=b.id, nearest_trait=b.panel_trait, rg=float(b.rg), rg_se=float(b.se), rg2=float(b.rg ** 2), gcov_int=float(b.gcov_int), gcov_int_se=float(b.gcov_int_se), gcov_int_z=float(b.int_z),
                     n_rg=len(v), max_abs_int_z=float(q.int_z.abs().max()), n_int_flag=int(((q.gcov_int.abs() > .05) & (q.int_z.abs() > 3)).sum()))
    rows.append(r)
Q = pd.DataFrame(rows); LOWZ = {"X16", "X21"}
if "h2_z" in Q.columns and "rg2" in Q.columns:
    Q["ok_snp"] = Q.n_snp >= 850_000; Q["ok_h2"] = Q.h2_z >= Q.key.map(lambda k: 4.5 if k in LOWZ else 6.0); Q["ok_rg"] = ~(Q.rg2 > .80); Q["ok_int"] = ~((Q.gcov_int.abs() > .05) & (Q.gcov_int_z.abs() > 3)); Q["qc_pass"] = Q.munged & Q.ok_snp & Q.ok_h2 & Q.ok_rg & Q.ok_int
    for r in Q.itertuples():
        if not r.munged: P(f"[{r.key}] {r.trait:32s} 정리되지 않음"); continue
        P(f"[{r.key}] {r.trait:32s} SNP {r.n_snp:,} {'' if r.ok_snp else '(미달)'} | h² {r.h2:.4f} ± {r.h2_se:.4f}, z {r.h2_z:5.1f} {'' if r.ok_h2 else '(미달)'} | 절편 {r.intercept:.3f}, λGC {r.lambda_gc:.3f} | 가장 가까운 패널 형질 {r.nearest} {str(r.nearest_trait)[:34]}: rg {r.rg:+.2f} ± {r.rg_se:.2f} (rg² {r.rg2:.2f}{'' if r.ok_rg else ' — 사실상 같은 형질'}), 교차 절편 {r.gcov_int:+.3f} ± {r.gcov_int_se:.3f} (z {r.gcov_int_z:+.1f}{'' if r.ok_int else ' — 표본 겹침'}) | 패널 전체에서 |절편| > 0.05이고 |z| > 3인 것 {r.n_int_flag}개 → {'통과' if r.qc_pass else '탈락'}")
    P(f"\n통과 {int(Q['qc_pass'].sum())}개 / 후보 {len(Q)}개: " + ", ".join(Q.key[Q['qc_pass']]))
Q.to_csv(RES/"b01_qc.csv", index=False); (RES/"b01_qc.txt").write_text("\n".join(log), encoding="utf-8")
if rgrows: pd.concat(rgrows).to_csv(RES/"b01_rg.csv", index=False)
