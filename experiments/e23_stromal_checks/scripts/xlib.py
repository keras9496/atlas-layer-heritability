"""e23 공용: stromal 주석의 접근성 쪽 이동을 다른 주석 구성에서 다시 본다.
 기존 스크립트는 import하지 않는다(불러오면 본문이 실행된다). 아래 함수는 e22의 것과 같고, x02 check와 x04 check가 기존 값을 다시 내는지 확인한다.
   실행기(runner)                    ← e22 w01_fit.py (ldsc 패치, run)
   τ*, 균형(load_tau, phi), ivw, jse ← e22 wlib_panel.py (_load, _phi, ivw, jse, jcov)
   가중 모형(Model, fitjk)           ← e22 w09_weighted.py (Model), w10_constructions.py (fitjk)
   같은 GWAS 안의 차이(within)       ← e22 w07_central.py (나)의 마지막 계산
 구성 (baselineLD v2.2에 더하는 주석; <g> = 조직 묶음):
   E  = T3all_<g> : 예측 효과 CAGE, DNase, H3K27ac (기존 적합, exp3u)          12묶음
   A  = BM_<g>    : 실측 세 층위, 창 있음 (exp3e M_<g>_*)                        5묶음
   Ap = BMp_<g>   : 실측 세 층위, 창 없음 (exp3e P_<g>_*)                        5묶음
   B  = A5_<g>    : 예측 활성 상위 5%의 세 층위 (exp3l)                          5묶음
   C  = H34_<g>   : 예측 효과 H3K4me3, H3K4me1 (exp3d)                          12묶음
   C3 = H34K_<g>  : C + 예측 효과 H3K27ac                                       12묶음
 균형 = atan2(뒤 층위 τ*, 앞 층위 τ*) (도). 앞·뒤 = CAGE·DNase (E, A, Ap, B), H3K4me3·H3K4me1 (C, C3).
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import re, io, sys, contextlib
import numpy as np, pandas as pd
from pathlib import Path
from scipy import optimize, stats

EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results"; RES.mkdir(exist_ok=True); DATA = Path(DATA)
X = DATA/"exp3"; BL = X/"GRCh38"; Y = DATA/"exp3d"; E3 = DATA/"exp3e"; F3 = DATA/"exp3f"; J3 = DATA/"exp3j"; L3 = DATA/"exp3l"; N3 = DATA/"exp3n"; R3 = DATA/"exp3r"
U = DATA/"exp3u"; W = DATA/"exp3w"; XX = DATA/"exp3x"; BV = DATA/"tools"/"ldsc_bv"; RUN = XX/"runs"
U3 = EXP.parent/"e20_gwas_panel"; E22 = EXP.parent/"e22_benchmark14"
LIN = ["CNS_tissue", "neural_cells", "myeloid", "lymphoid", "liver", "GI", "cardiovascular", "skeletal_muscle", "adipose", "stromal", "reproductive_endocrine", "epithelial_barrier"]
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; NON = [g for g in FIVE if g != "stromal"]; NEAR = ["liver", "CNS_tissue"]   # NEAR: 실측 DNase/CAGE 크기 비가 stromal과 비슷한 묶음
KO = {"CNS_tissue": "뇌 조직", "neural_cells": "신경 세포", "myeloid": "myeloid", "lymphoid": "lymphoid", "liver": "간", "GI": "위장관", "cardiovascular": "심혈관", "skeletal_muscle": "골격근", "adipose": "지방", "stromal": "stromal",
      "reproductive_endocrine": "생식·내분비", "epithelial_barrier": "상피·장벽"}
CONS = ["E", "A", "Ap", "B", "C", "C3"]; NEWCONS = ["A", "Ap", "B", "C", "C3"]; JUDGED = ["A", "B", "C"]
KIND = {"E": "T3all", "A": "BM", "Ap": "BMp", "B": "A5", "C": "H34", "C3": "H34K"}
GROUPS = {"E": LIN, "A": FIVE, "Ap": FIVE, "B": FIVE, "C": LIN, "C3": LIN}
PAIR = {"E": ("CAGE", "DNASE"), "A": ("CAGE", "DNASE"), "Ap": ("CAGE", "DNASE"), "B": ("CAGE", "DNASE"), "C": ("H3K4me3", "H3K4me1"), "C3": ("H3K4me3", "H3K4me1")}
CNAME = {"E": "예측 효과(기존)", "A": "실측", "Ap": "실측, 창 없음", "B": "예측 활성", "C": "히스톤 쌍", "C3": "히스톤 세 주석"}
SEED = 20261224

def refs(model):
    """모형 이름 → --ref-ld-chr에 더할 접두어들 (e22 w01_fit.py의 refs와 같은 방식)."""
    kind, g = model.split("_", 1); l5 = lambda m: str(Y/"annot"/f"L5_{g}_{m}"/f"L5_{g}_{m}.")
    if kind == "T3all": return [l5(m) for m in ("CAGE", "DNASE", "H3K27ac")]
    if kind == "BM": return [str(E3/"annot"/f"BM_{g}"/f"BM_{g}.")]
    if kind == "BMp": return [str(E3/"annot"/f"BMp_{g}"/f"BMp_{g}.")]
    if kind == "A5": return [str(L3/"annot"/f"A5_{g}"/f"A5_{g}.")]
    if kind == "H34": return [l5("H3K4me3"), l5("H3K4me1")]
    if kind == "H34K": return [l5("H3K4me3"), l5("H3K4me1"), l5("H3K27ac")]
    raise ValueError(model)

# ---------- 14형질 (e22 w01_fit.py의 SS, OWN과 같다) ----------
PASS = DATA/"exp3b"/"sumstats"
SS = {"EA": PASS/"PASS_Years_of_Education2.sumstats", "NEURO": PASS/"PASS_Neuroticism.sumstats", "IBD": PASS/"PASS_IBD.sumstats", "RA": PASS/"PASS_Rheumatoid_Arthritis.sumstats",
      "MONO": DATA/"exp3b"/"monocyte_count.sumstats.gz", "BMD": F3/"sumstats"/"BMD.sumstats.gz", "NEUT": F3/"sumstats"/"NEUT.sumstats.gz", "TC": F3/"sumstats"/"TC.sumstats.gz",
      "N_HEIGHT": N3/"sumstats"/"HEIGHT.sumstats.gz", "N_BMI": N3/"sumstats"/"BMI.sumstats.gz", "N_SCZ": N3/"sumstats"/"SCZ.sumstats.gz", "N_BIP": N3/"sumstats"/"BIP.sumstats.gz",
      "N_LDL": N3/"sumstats"/"LDL.sumstats.gz", "N_AD": R3/"sumstats"/"N_AD.sumstats.gz"}
OWN = {"EA": "CNS_tissue", "N_SCZ": "CNS_tissue", "N_BIP": "CNS_tissue", "NEURO": "CNS_tissue", "N_BMI": "CNS_tissue", "N_AD": "myeloid", "MONO": "myeloid", "NEUT": "myeloid",
       "IBD": "lymphoid", "RA": "lymphoid", "N_LDL": "liver", "TC": "liver", "N_HEIGHT": "stromal", "BMD": "stromal"}
B14 = list(OWN); NEW6 = [t for t in B14 if t.startswith("N_")]; KEEP8 = [t for t in B14 if not t.startswith("N_")]; assert len(B14) == 14 and len(NEW6) == 6 and set(B14) == set(SS)

# ---------- 쌍 ----------
def pairs():
    """농축된 GWAS–조직 묶음 쌍 288개 (조직 묶음 모형 τ* > 0, 단측 P < 0.05/12; e22 wlib_panel.py와 같다)."""
    u = pd.read_csv(U3/"results"/"u02_lineage.csv", encoding="utf-8-sig"); e = u[(u.p1 < .05 / 12) & (u.tau > 0)]; assert len(e) == 288
    return e
def panel_ss(i): return U/"sumstats"/f"{i}.sumstats.gz"
def neg_source():
    """음성 대조와 재현 확인 (다)에 쓰는 GWAS: stromal에 농축된 쌍 가운데 조직 묶음 모형의 P가 가장 작은 것."""
    e = pairs(); s = e[e.lineage == "stromal"].sort_values(["p1", "id"]); return s.id.iloc[0]
NEG = XX/"neg"/"NEG.sumstats.gz"

def fit_path(key, cons, g):
    """적합 파일의 자리. 패널: E는 exp3u, 나머지는 exp3x. 14형질: E와 A, B의 여덟 형질은 기존 적합(e22 w04_bench.py의 p_t3all과 같은 자리)."""
    m = f"{KIND[cons]}_{g}"
    if key in OWN:
        if cons == "E": return W/"runs"/f"{key}__T3all_{g}.npz" if key in NEW6 else J3/"runs"/f"{key}__T3all.npz"
        if cons == "A": return W/"runs"/f"{key}__BM_{g}.npz"
        if cons == "B" and key in KEEP8: return L3/"runs"/f"{key}__A.npz"
        return RUN/f"{key}__{m}.npz"
    return U/"runs"/f"{key}__{m}.npz" if cons == "E" else RUN/f"{key}__{m}.npz"

# ---------- 실행기 (e22 w01_fit.py와 같다) ----------
class EmptyBlock(Exception): pass
def runner():
    """ldsc(ldsc_bv)의 main()을 부르고 jackknife 블록 경계만 e09 정렬 경계로 바꾼 run(sumstats, model, out)을 돌려준다."""
    sys.path.insert(0, str(BV))
    import ldscore.ldsc as LD
    from ldscore import sumstats as S, jackknife as jk, parse as ps
    BOUNDS = np.load(J3/"blocks.npz")["bounds"]; NB = len(BOUNDS) + 1
    KEY = pd.read_parquet(J3/"snp_key.parquet").drop_duplicates("SNP").set_index("SNP").key
    ST = dict(sep=None, names=None, hsq=None); _ld = ps.ldscore; CACHE = {}
    def ld_cached(fh, num=None):
        if "baselineLD_v2.2" in fh or "weights.hm3" in fh:
            if (fh, num) not in CACHE: CACHE[(fh, num)] = _ld(fh, num)
            return CACHE[(fh, num)].copy()
        return _ld(fh, num)
    ps.ldscore = ld_cached
    def separators(snps):
        k = KEY.reindex(snps).to_numpy(); assert not np.isnan(k).any() and (np.diff(k) >= 0).all()
        c = np.bincount(np.searchsorted(BOUNDS, k.astype(np.int64), side="right"), minlength=NB); assert len(c) == NB
        if not (c > 0).all(): raise EmptyBlock(f"빈 블록 {int((c == 0).sum())}개")
        return np.concatenate([[0], np.cumsum(c)]).astype(int)
    _rls = S._read_ld_sumstats
    def rls(args, lg, fh, alleles=False, dropna=True):
        out = _rls(args, lg, fh, alleles=alleles, dropna=dropna); ss = out[3]; ST["names"] = list(out[2])
        cm = max(0.001 * ss.N.max(), 80); ST["sep"] = separators(ss.SNP.to_numpy()[np.ravel(ss.Z ** 2 < cm)]); return out
    S._read_ld_sumstats = rls
    _LJF = jk.LstsqJackknifeFast
    class LJF(_LJF):
        def __init__(self, x, y, n_blocks=None, separators=None):
            separators = list(ST["sep"]); assert separators[-1] == x.shape[0]; _LJF.__init__(self, x, y, None, separators)
    jk.LstsqJackknifeFast = LJF
    _eh = S.estimate_h2
    def eh(args, lg): r = _eh(args, lg); ST["hsq"] = r; return r
    S.estimate_h2 = eh
    LOGS = []; _li = LD.Logger.__init__
    def li(self, fh): _li(self, fh); LOGS.append(self)
    LD.Logger.__init__ = li
    def run(sumstats, model, out):
        if Path(f"{out}.npz").exists(): return dict(np.load(f"{out}.npz", allow_pickle=False))
        ST.update(sep=None, names=None, hsq=None)
        sys.argv = ["ldsc", "--h2", str(sumstats), "--ref-ld-chr", ",".join([str(BL/"baselineLD_v2.2"/"baselineLD.")] + refs(model)), "--w-ld-chr", str(BL/"weights"/"weights.hm3_noMHC."), "--out", str(out)]
        try:
            with contextlib.redirect_stdout(io.StringIO()): LD.main()
        finally:
            for l in LOGS: l.log_fh.close()
            LOGS.clear()
        h = ST["hsq"]; txt = open(f"{out}.log", encoding="utf-8").read(); h2 = float(re.search(r"Total Observed scale h2: ([\d.eE+-]+)", txt).group(1))
        r = dict(names=np.array(ST["names"]), coef=np.asarray(h.coef).ravel(), part_delete=np.asarray(h.part_delete_values), tot=float(np.asarray(h.tot).ravel()[0]),
                 intercept=float(np.asarray(h.intercept).ravel()[0]), h2_log=h2, n_snp=int(ST["sep"][-1]), sep=np.asarray(ST["sep"]))
        assert r["part_delete"].shape == (NB, len(r["coef"])); np.savez(f"{out}.npz", **r); return r
    return run
def rel(a, b): return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))

# ---------- τ*와 균형 (e22 wlib_panel.py와 같다) ----------
strip = lambda n: re.sub(r"L2_\d+$", "", n)
def jse(v): v = np.asarray(v, float); B = len(v); return float(np.sqrt((B - 1) / B * np.sum((v - v.mean()) ** 2)))
def jcov(Z): Z = np.asarray(Z, float); B = Z.shape[0]; z = Z - Z.mean(0); return (B - 1) / B * z.T @ z
_C = {}
def m_tot():
    if "M" not in _C: _C["M"] = sum(float(open(BL/"baselineLD_v2.2"/f"baselineLD.{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23))
    return _C["M"]
def sd_common():
    """주석의 공통 SNP 표준편차: 예측 효과(exp3d), 실측(exp3e), 예측 활성(exp3l)."""
    if "SD" not in _C:
        s = pd.concat([pd.read_csv(p, index_col=0).sd_common for p in (Y/"annot_sd_common.csv", E3/"measured_sd_common.csv", L3/"annot_sd_common.csv")]); assert not s.index.duplicated().any(); _C["SD"] = s
    return _C["SD"]
def load_tau(path):
    """주석 이름 → (τ*, delete 값 200개). τ* = 계수 × sd(공통 SNP) × M_5_50 / h²(로그의 값)."""
    z = np.load(path); h2 = float(z["h2_log"]); SD = sd_common(); M = m_tot(); d = {}
    for k, n in enumerate([strip(n) for n in z["names"]]):
        if n in SD.index: f = SD[n] * M / h2; d[n] = (float(z["coef"][k] * f), z["part_delete"][:, k] * f)
    return d
def two(d, cons):
    """구성의 앞·뒤 층위의 (τ*, delete 값). 이름 끝의 층위로 고른다(층위마다 주석 하나여야 한다)."""
    out = []
    for m in PAIR[cons]:
        ks = [n for n in d if n.endswith("_" + m)]; assert len(ks) == 1, (m, cons, list(d)); out.append(d[ks[0]])
    return out
def angle(c, d):
    """(앞 τ*, delete), (뒤 τ*, delete) → 균형. delete 값의 각도는 추정값 둘레 ±180° 안에 놓는다. 합이 0 이하면 정의하지 않는다(ok = False)."""
    e = float(np.degrees(np.arctan2(d[0], c[0]))); dv = np.degrees(np.arctan2(d[1], c[1])); dv = e + (dv - e + 180) % 360 - 180
    return dict(e=e, dv=dv, ok=bool(c[0] + d[0] > 0), c=float(c[0]), d=float(d[0]), cdv=np.asarray(c[1]), ddv=np.asarray(d[1]))
def ivw(items):
    w = np.array([1 / jse(d) ** 2 for _, d in items]); w = w / w.sum(); return float(sum(wi * e for wi, (e, _) in zip(w, items))), sum(wi * d for wi, (_, d) in zip(w, items))

def build(cons, keys):
    """keys = [(GWAS 또는 형질, 묶음)] → {(key, 묶음): angle(...)}. 적합 파일이 없는 쌍은 건너뛰고 그 목록을 함께 돌려준다."""
    D = {}; missing = []
    for i, g in keys:
        p = fit_path(i, cons, g)
        if not p.exists(): missing.append((i, g)); continue
        D[(i, g)] = angle(*two(load_tau(p), cons))
    return D, missing
def save_D(DD, path):
    out = {}
    for cons, D in DD.items():
        ks = sorted(D); out[f"{cons}|id"] = np.array([i for i, _ in ks]); out[f"{cons}|group"] = np.array([g for _, g in ks])
        for f in ("c", "d"): out[f"{cons}|{f}"] = np.array([D[k][f] for k in ks])
        for f in ("cdv", "ddv"): out[f"{cons}|{f}"] = np.array([D[k][f] for k in ks]).reshape(len(ks), -1)
    np.savez(path, **out)
def load_D(path, conses=CONS):
    z = np.load(path, allow_pickle=False); DD = {}
    for cons in conses:
        DD[cons] = {(str(i), str(g)): angle((float(c), cdv), (float(d), ddv)) for i, g, c, d, cdv, ddv in zip(z[f"{cons}|id"], z[f"{cons}|group"], z[f"{cons}|c"], z[f"{cons}|d"], z[f"{cons}|cdv"], z[f"{cons}|ddv"])}
    return DD
def valid(D, groups): return sorted(k for k, r in D.items() if k[1] in groups and r["ok"])

# ---------- 가중 모형 (e22 w09_weighted.py의 Model; 형질 범주 항은 없다) ----------
PG = [0.0]                                                                      # 맞춘 모형들의 투영 기울기 가운데 가장 큰 값(수렴 확인용)
class Model:
    """y_ig = μ_g + u_i + v_ig + e_ig;  Var(u_i) = τ², Var(v_ig) = σ², Cov(e_i) = S_i(같은 GWAS의 쌍 사이의 jackknife 공분산, 알려진 값). REML, τ² ≥ 0, σ² ≥ 0."""
    def __init__(self, D, groups, pairs=None):
        v = valid(D, groups) if pairs is None else sorted(pairs)
        self.pairs = v; self.groups = [g for g in groups if any(gg == g for _, gg in v)]; self.ids = sorted({i for i, _ in v}); self.cols = list(self.groups)
        self.X = np.zeros((len(v), len(self.cols)))
        for r, (i, g) in enumerate(v): self.X[r, self.cols.index(g)] = 1
        self.y = np.array([D[k]["e"] for k in v]); self.DV = np.column_stack([D[k]["dv"] for k in v])
        self.idx = [np.array([r for r, (j, _) in enumerate(v) if j == i]) for i in self.ids]; self.S = [np.atleast_2d(jcov(self.DV[:, ix])) for ix in self.idx]
    def parts(self, t2, s2, y, grad=False):
        A = 0; b = 0; ld = 0; Vi = []
        for ix, S in zip(self.idx, self.S):
            V = S + t2 + s2 * np.eye(len(ix)); L = np.linalg.cholesky(V); ld += 2 * np.log(np.diag(L)).sum(); W_ = np.linalg.inv(V); Vi.append(W_); Xi = self.X[ix]; A = A + Xi.T @ W_ @ Xi; b = b + Xi.T @ W_ @ y[ix]
        beta = np.linalg.solve(A, b); R = [y[ix] - self.X[ix] @ beta for ix in self.idx]; q = sum(float(r @ W_ @ r) for r, W_ in zip(R, Vi)); ll = -0.5 * (ld + np.linalg.slogdet(A)[1] + q)
        if not grad: return ll, beta, A
        Ai = np.linalg.inv(A); g = np.zeros(2)                                  # REML 로그우도의 기울기: ∂V/∂τ² = 11', ∂V/∂σ² = I
        for ix, W_, r in zip(self.idx, Vi, R):
            XW = self.X[ix].T @ W_; w1 = W_.sum(1); x1 = XW.sum(1); Wr = W_ @ r
            g[0] += w1.sum() - x1 @ Ai @ x1 - Wr.sum() ** 2; g[1] += np.trace(W_) - np.trace(Ai @ (XW @ XW.T)) - Wr @ Wr
        return ll, beta, A, -0.5 * g
    def fit(self, y=None, start=None):
        y = self.y if y is None else y
        def nll(p): ll, _, _, g = self.parts(float(p[0]), float(p[1]), y, grad=True); return -ll, -g
        starts = [start] if start is not None else [[1.0, 1.0], [100.0, 100.0], [400.0, 400.0], [400.0, 1.0], [1.0, 400.0]]
        best = None
        for s0 in starts:
            r = optimize.minimize(nll, s0, jac=True, method="L-BFGS-B", bounds=[(0, 1e5)] * 2, options=dict(ftol=1e-15, gtol=1e-11, maxiter=5000, maxls=60))
            if best is None or r.fun < best.fun: best = r
        x = np.where(np.asarray(best.x) < 1e-9, 0.0, best.x); t2, s2 = float(x[0]), float(x[1]); ll, beta, A, g = self.parts(t2, s2, y, grad=True); gn = -g      # 경계에 닿은 분산(1e-9 아래)은 0으로 둔다
        pg = float(np.max(np.abs(np.where(x <= 0, np.minimum(gn, 0), gn)))); PG[0] = max(PG[0], pg); assert pg < 1e-6, ("수렴하지 않음", t2, s2, pg)       # 경계에서는 안쪽으로 향하는 성분만 센다
        return dict(ll=ll, t2=t2, s2=s2, beta=beta, A=A)
def fitjk(M):
    """추정과 블록 jackknife: delete 값으로 y를 바꿔 다시 추정한 μ (블록 × 묶음)."""
    f = M.fit(); dl = [M.fit(y=M.DV[b], start=[max(f["t2"], 1.0), max(f["s2"], 1.0)]) for b in range(M.DV.shape[0])]; return f, np.array([x["beta"] for x in dl])
def cvec(M, plus, minus):
    """대비 벡터: plus 묶음 − minus 묶음들의 평균."""
    c = np.zeros(len(M.cols)); c[M.cols.index(plus)] = 1
    for g in minus: c[M.cols.index(g)] = -1 / len(minus)
    return c

# ---------- 같은 GWAS 안의 차이 (e22 w07_central.py (나)의 마지막 계산과 같다) ----------
def within(D, groups=FIVE):
    """stromal과 다른 묶음에 함께 농축된 GWAS마다 (stromal − 그 GWAS의 다른 묶음 평균) → 역분산 가중 평균, 공동 jackknife. (GWAS 수, 평균, s.e.)"""
    v = valid(D, groups); items = []
    for i in sorted({i for i, g in v if g == "stromal"}):
        oth = [g for j, g in v if j == i and g != "stromal"]
        if oth: items.append((D[(i, "stromal")]["e"] - np.mean([D[(i, g)]["e"] for g in oth]), D[(i, "stromal")]["dv"] - np.mean([D[(i, g)]["dv"] for g in oth], axis=0)))
    if len(items) < 3: return len(items), np.nan, np.nan
    m, dv = ivw(items); return len(items), m, jse(dv)

# ---------- 묶음 단위로 합친 각도 ----------
def pooled(D, groups=FIVE):
    """묶음마다 모든 쌍(균형이 정의되지 않는 쌍 포함)의 두 τ*를 같은 가중치 w = 1/(s.e.₁² + s.e.₂²)로 평균한 벡터의 각도. {묶음: (각도, delete 각도, 쌍 수)}"""
    out = {}
    for g in groups:
        ks = [k for k in sorted(D) if k[1] == g]
        if not ks: continue
        w = np.array([1 / (jse(D[k]["cdv"]) ** 2 + jse(D[k]["ddv"]) ** 2) for k in ks]); w = w / w.sum()
        c = (float(sum(wi * D[k]["c"] for wi, k in zip(w, ks))), sum(wi * D[k]["cdv"] for wi, k in zip(w, ks))); d = (float(sum(wi * D[k]["d"] for wi, k in zip(w, ks))), sum(wi * D[k]["ddv"] for wi, k in zip(w, ks)))
        a = angle(c, d); out[g] = (a["e"], a["dv"], len(ks))
    return out
