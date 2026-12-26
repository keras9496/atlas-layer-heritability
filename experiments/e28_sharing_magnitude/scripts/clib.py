"""e28 공용: DNase 효과 주석의 갈래(Sp, Md, Sh)를 예측 효과의 크기로 다시 나눈 모형 SPx (탐색 분석; 미리 정한 평가가 아니다).
 기존 스크립트는 import하지 않는다. e26 alib.py와 같고 아래만 다르다(c03 check가 기존 SPb 적합을, c04 main이 기존 SPb 값을 다시 내는지 확인한다).
   데이터 폴더 exp4c, 모형 SPx_<g>, 주석의 표준편차 표(exp4c 포함).
 모형 (baselineLD v2.2에 더하는 주석; <g> = 조직 묶음):
   SPx_<g> = L5_<g>_CAGE + L5_<g>_H3K27ac + SX6_<g>(Sp, Md, Sh 각각을 자기 묶음의 효과 백분위 R_e 0.95–0.975(lo)와 0.975 이상(hi)으로 나눈 여섯 칸) + AB_<g>
   SPb_<g> = L5_<g>_CAGE + L5_<g>_H3K27ac + SP3_<g>(Sp, Md, Sh) + AB_<g>   (e26의 기존 적합, exp4a)
"""
import sys as _sys; from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[3])); from config import DATA   # repository root; DATA = data root (env AGA_DATA)
import re, io, sys, contextlib
import numpy as np, pandas as pd
from pathlib import Path
from scipy import optimize, stats

EXP = Path(__file__).resolve().parents[1]; RES = EXP/"results"; RES.mkdir(exist_ok=True); DATA = Path(DATA)
X = DATA/"exp3"; BL = X/"GRCh38"; Y = DATA/"exp3d"; F3 = DATA/"exp3f"; J3 = DATA/"exp3j"; N3 = DATA/"exp3n"; Q3 = DATA/"exp3q"; R3 = DATA/"exp3r"
U = DATA/"exp3u"; W = DATA/"exp3w"; YY = DATA/"exp3y"; ZZ = DATA/"exp3z"; AA = DATA/"exp4a"; CC = DATA/"exp4c"; B3 = DATA/"exp3b"; BV = DATA/"tools"/"ldsc_bv"; RUN = CC/"runs"
U3 = EXP.parent/"e20_gwas_panel"; E24 = EXP.parent/"e24_activity_panel"
FIVE = ["CNS_tissue", "liver", "lymphoid", "myeloid", "stromal"]; LAY = ["CAGE", "DNASE", "H3K27ac"]
SEVEN = ["GI", "adipose", "cardiovascular", "epithelial_barrier", "neural_cells", "reproductive_endocrine", "skeletal_muscle"]; ALL12 = FIVE + SEVEN
KO = {"CNS_tissue": "뇌 조직", "myeloid": "myeloid", "lymphoid": "lymphoid", "liver": "간", "stromal": "stromal", "GI": "GI", "adipose": "adipose", "cardiovascular": "cardiovascular",
      "epithelial_barrier": "epithelial", "neural_cells": "neural_cells", "reproductive_endocrine": "reproductive", "skeletal_muscle": "skeletal_muscle"}
QS = [f"{a}_{m}" for a in ("y", "y0", "d") for m in LAY] + ["sum", "sum0"]          # 쌍마다 두는 값
SEED = 20261227; NMIN = 8
CLS = ["Sp", "Md", "Sh"]; HALF = ["lo", "hi"]; CUT = .975; CELLS = [f"{k}_{h}" for k in ["Sp", "Md", "Sh"] for h in ["lo", "hi"]]; CMAX = {"Sp": (1, 3), "Md": (4, 7), "Sh": (8, 12)}; LO = {"ABlo1": (.60, .80), "ABlo2": (.40, .60), "ABlo3": (.20, .40)}
OWN = {"EA": "CNS_tissue", "N_SCZ": "CNS_tissue", "N_BIP": "CNS_tissue", "NEURO": "CNS_tissue", "N_BMI": "CNS_tissue", "N_AD": "myeloid", "MONO": "myeloid", "NEUT": "myeloid",
       "IBD": "lymphoid", "RA": "lymphoid", "N_LDL": "liver", "TC": "liver", "N_HEIGHT": "stromal", "BMD": "stromal"}          # e22 w01_fit.py
B14 = list(OWN)
EN = {"EA": "Educational attainment", "N_SCZ": "Schizophrenia", "N_BIP": "Bipolar disorder", "NEURO": "Neuroticism", "N_BMI": "BMI", "N_AD": "Alzheimer's disease", "MONO": "Monocyte count",
      "NEUT": "Neutrophil count", "IBD": "IBD", "RA": "Rheumatoid arthritis", "N_LDL": "LDL cholesterol", "TC": "Total cholesterol", "N_HEIGHT": "Height", "BMD": "Bone mineral density"}
_PASS = B3/"sumstats"
SS14 = {"EA": _PASS/"PASS_Years_of_Education2.sumstats", "NEURO": _PASS/"PASS_Neuroticism.sumstats", "IBD": _PASS/"PASS_IBD.sumstats", "RA": _PASS/"PASS_Rheumatoid_Arthritis.sumstats",
        "MONO": B3/"monocyte_count.sumstats.gz", "BMD": F3/"sumstats"/"BMD.sumstats.gz", "NEUT": F3/"sumstats"/"NEUT.sumstats.gz", "TC": F3/"sumstats"/"TC.sumstats.gz",
        "N_HEIGHT": N3/"sumstats"/"HEIGHT.sumstats.gz", "N_BMI": N3/"sumstats"/"BMI.sumstats.gz", "N_SCZ": N3/"sumstats"/"SCZ.sumstats.gz", "N_BIP": N3/"sumstats"/"BIP.sumstats.gz",
        "N_LDL": N3/"sumstats"/"LDL.sumstats.gz", "N_AD": R3/"sumstats"/"N_AD.sumstats.gz"}                                      # e22 w01_fit.py
def ss_of(t): return SS14[t] if t in SS14 else (NEG if t == "NEG" else panel_ss(t))

def refs(model):
    kind, g = model.split("_", 1); l5 = [str(Y/"annot"/f"L5_{g}_{m}"/f"L5_{g}_{m}.") for m in LAY]
    if kind == "T3all": return l5
    if kind == "EAb": return l5 + [str((W if g in FIVE else ZZ)/"annot"/f"AB_{g}"/f"AB_{g}.")]
    if kind == "HL10": return [str((Q3 if g in FIVE else ZZ)/"annot"/f"HL10_{g}"/f"HL10_{g}.")]
    ab = str((W if g in FIVE else ZZ)/"annot"/f"AB_{g}"/f"AB_{g}.")
    if kind == "SPb": return [l5[0], l5[2], str(AA/"annot"/f"SP3_{g}"/f"SP3_{g}."), ab]
    if kind == "SPx": return [l5[0], l5[2], str(CC/"annot"/f"SX6_{g}"/f"SX6_{g}."), ab]
    if kind == "EAbL": return l5 + [ab, str(AA/"annot"/f"ABlo_{g}"/f"ABlo_{g}.")]
    raise ValueError(model)

# ---------- 쌍, 제외, 최상위 묶음 ----------
def lineage(): return pd.read_csv(U3/"results"/"u02_lineage.csv", encoding="utf-8-sig")
def traits(): t = pd.read_csv(U3/"traits_exp3u.csv"); return t[t.include].set_index("id")
def pairs(groups):
    """농축된 GWAS–조직 묶음 쌍 (조직 묶음 모형 τ* > 0, 단측 P < 0.05/12; e23, e24와 같다). 일곱 묶음 171개, 다섯 묶음 117개."""
    u = lineage(); e = u[(u.p1 < .05 / 12) & (u.tau > 0)]; assert len(e) == 288; e = e[e.lineage.isin(groups)]
    return sorted(zip(e.id, e.lineage))
def pairs7(): p = pairs(SEVEN); assert len(p) == 171; return p
def pairs5(): p = pairs(FIVE); assert len(p) == 117; return p
def excluded():
    """주 분석에서 빼는 GWAS: e20 형질 표에서 status가 discovery인 것(14형질과 같은 형질) 13개."""
    t = traits(); x = sorted(t.index[t.status == "discovery"]); assert len(x) == 13; return x
def top_group():
    """GWAS마다 조직 묶음 모형의 τ*가 12묶음 가운데 가장 큰 묶음."""
    u = lineage(); return u.loc[u.groupby("id").tau.idxmax()].set_index("id").lineage.to_dict()
def panel_ss(i): return U/"sumstats"/f"{i}.sumstats.gz"
NEGG = "adipose"                                                               # 음성 대조의 묶음(쌍이 가장 많은 묶음)
def neg_source():
    u = lineage(); e = u[(u.p1 < .05 / 12) & (u.tau > 0) & (u.lineage == NEGG)].sort_values(["p1", "id"]); return e.id.iloc[0]
NEG = AA/"neg"/"NEG.sumstats.gz"

def pair_paths(i, g):
    """일곱 묶음의 쌍은 e25의 적합(exp3z), 다섯 묶음의 쌍은 e24의 적합(exp3y). T3all은 모두 기존 적합(exp3u)."""
    r = ZZ/"runs" if g in SEVEN else YY/"runs"; return dict(EAb=r/f"{i}__EAb_{g}.npz", T3all=U/"runs"/f"{i}__T3all_{g}.npz", HL10=r/f"{i}__HL10_{g}.npz")

# ---------- 실행기 (e22 w01_fit.py, e23 xlib.py와 같다) ----------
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

# ---------- τ* (e22 wlib_panel.py와 같다) ----------
strip = lambda n: re.sub(r"L2_\d+$", "", n)
def jse(v): v = np.asarray(v, float); B = len(v); return float(np.sqrt((B - 1) / B * np.sum((v - v.mean()) ** 2)))
def jcov(Z): Z = np.asarray(Z, float); B = Z.shape[0]; z = Z - Z.mean(0); return (B - 1) / B * z.T @ z
_C = {}
def m_tot():
    if "M" not in _C: _C["M"] = sum(float(open(BL/"baselineLD_v2.2"/f"baselineLD.{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23))
    return _C["M"]
def sd_common():
    """주석의 공통 SNP 표준편차: 예측 효과(exp3d), 활성 구간(exp3w), 활성을 맞춘 반분(exp3q), 일곱 묶음의 활성 구간과 반분(exp3z)."""
    if "SD" not in _C:
        s = pd.concat([pd.read_csv(p/"annot_sd_common.csv", index_col=0).sd_common for p in (Y, W, Q3, ZZ, AA, CC) if (p/"annot_sd_common.csv").exists()]); assert not s.index.duplicated().any(); _C["SD"] = s
    return _C["SD"]
def load_tau(path):
    """주석 이름 → (τ*, delete 값 200개). τ* = 계수 × sd(공통 SNP) × M_5_50 / h²(로그의 값)."""
    z = np.load(path); h2 = float(z["h2_log"]); SD = sd_common(); M = m_tot(); d = {}
    for k, n in enumerate([strip(n) for n in z["names"]]):
        if n in SD.index: f = SD[n] * M / h2; d[n] = (float(z["coef"][k] * f), z["part_delete"][:, k] * f)
    return d
def values(paths, g):
    """한 쌍의 값들: {이름: (값, delete 값)}. 세 적합 파일이 모두 있어야 한다."""
    e = load_tau(paths["EAb"]); t = load_tau(paths["T3all"]); h = load_tau(paths["HL10"]); assert len(e) == 15 and len(h) == 6 and len(t) == 3, (len(e), len(t), len(h))
    L = lambda d, l: d[f"L5_{g}_{l}"]; v = {}
    for l in LAY: v[f"y_{l}"] = L(e, l); v[f"y0_{l}"] = L(t, l); hi, lo = h[f"H10_{g}_{l}"], h[f"Lo10_{g}_{l}"]; v[f"d_{l}"] = (hi[0] - lo[0], hi[1] - lo[1])
    v["sum"] = (sum(L(e, l)[0] for l in LAY), sum(L(e, l)[1] for l in LAY)); v["sum0"] = (sum(L(t, l)[0] for l in LAY), sum(L(t, l)[1] for l in LAY))
    return v
def ivw(items):
    w = np.array([1 / jse(d) ** 2 for _, d in items]); w = w / w.sum(); return float(sum(wi * e for wi, (e, _) in zip(w, items))), sum(wi * d for wi, (_, d) in zip(w, items))
def save_V(V, path):
    ks = sorted(V); out = dict(id=np.array([i for i, _ in ks]), group=np.array([g for _, g in ks]))
    for q in QS: out[f"{q}|v"] = np.array([V[k][q][0] for k in ks]); out[f"{q}|dv"] = np.array([V[k][q][1] for k in ks])
    np.savez(path, **out)
def load_V(path):
    z = np.load(path, allow_pickle=False); ks = [(str(i), str(g)) for i, g in zip(z["id"], z["group"])]
    return {k: {q: (float(z[f"{q}|v"][r]), z[f"{q}|dv"][r]) for q in QS} for r, k in enumerate(ks)}

# ---------- 가중 모형 (e22 w09_weighted.py의 Model; 값에 k를 곱해 맞춘다) ----------
PG = [0.0]                                                                      # 맞춘 모형들의 투영 기울기 가운데 가장 큰 값(수렴 확인용)
class Model:
    """y_ig = μ_g + u_i + v_ig + e_ig;  Var(u_i) = τ², Var(v_ig) = σ², Cov(e_i) = S_i(같은 GWAS의 쌍 사이의 jackknife 공분산, 알려진 값). REML, τ² ≥ 0, σ² ≥ 0.
    vals = {(GWAS, 묶음): (값, delete 값)}. 값과 delete 값에 k를 곱해 맞추고, 돌려주는 추정값은 k로 나눈 원래 단위다. k를 주지 않으면 20 / (값의 표준편차)."""
    def __init__(self, vals, groups, pairs, k=None, extra=None):
        v = sorted(pairs); self.pairs = v; self.groups = [g for g in groups if any(gg == g for _, gg in v)]; self.ids = sorted({i for i, _ in v}); self.cols = list(self.groups)
        self.X = np.zeros((len(v), len(self.cols)))
        for r, (i, g) in enumerate(v): self.X[r, self.cols.index(g)] = 1
        if extra is not None: self.X = np.column_stack([self.X, np.array([float(extra[p]) for p in v])]); self.cols = self.cols + ["extra"]   # 고정 효과 한 열(예: 농축 여부)
        y = np.array([vals[p][0] for p in v]); self.k = 20 / float(np.std(y, ddof=1)) if k is None else float(k)
        self.y = y * self.k; self.DV = np.column_stack([vals[p][1] for p in v]) * self.k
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
def gm(vals, pairs, groups, k=None, extra=None):
    """묶음 평균과 블록 jackknife(delete 값으로 다시 추정). 원래 단위로 돌려준다: mu(묶음), B(블록 × 묶음), tau, sigma(표준편차), n(묶음마다 쌍 수)."""
    M = Model(vals, groups, pairs, k, extra); f = M.fit(); dl = [M.fit(y=M.DV[b], start=[max(f["t2"], 1.0), max(f["s2"], 1.0)]) for b in range(M.DV.shape[0])]
    return dict(groups=M.cols, mu=f["beta"] / M.k, B=np.array([x["beta"] for x in dl]) / M.k, tau=float(np.sqrt(f["t2"])) / M.k, sigma=float(np.sqrt(f["s2"])) / M.k,
                n=[sum(g == gg for _, gg in M.pairs) for g in M.cols], n_gwas=len(M.ids), k=M.k)
def cvec(groups, plus, minus):
    c = np.zeros(len(groups)); c[groups.index(plus)] = 1
    for g in minus: c[groups.index(g)] = -1 / len(minus)
    return c
def wald(mu, B):
    """묶음 평균이 모두 같다는 Wald 검정(공동 jackknife 공분산). (통계량, 자유도, χ²의 P, F 근사의 P)"""
    G = len(mu); C = np.hstack([-np.ones((G - 1, 1)), np.eye(G - 1)]); d = C @ np.asarray(mu); V = jcov(np.asarray(B) @ C.T); Wd = float(d @ np.linalg.solve(V, d)); p = G - 1; nu = len(B) - 1
    return Wd, p, float(stats.chi2.sf(Wd, p)), float(stats.f.sf(Wd * (nu - p + 1) / (nu * p), p, nu - p + 1))

def one_mean(vals, pairs, k=None):
    """평균 하나를 두는 같은 가중 모형: y_ig = M + u_i + v_ig + e_ig. 돌려주는 것: (값, delete 값 배열, GWAS 수)"""
    M = Model(vals, sorted({g for _, g in pairs}), pairs, k); M.X = np.ones((len(M.pairs), 1)); M.cols = ["mean"]
    f = M.fit(); dl = [M.fit(y=M.DV[b], start=[max(f["t2"], 1.0), max(f["s2"], 1.0)]) for b in range(M.DV.shape[0])]
    return float(f["beta"][0] / M.k), np.array([x["beta"][0] for x in dl]) / M.k, len(M.ids)

# ---------- 14형질의 기존 적합, 농축된 쌍과 격자, 값의 저장 ----------
NEW6 = ["N_HEIGHT", "N_BMI", "N_SCZ", "N_BIP", "N_LDL", "N_AD"]
def bench_paths(t):
    """14형질의 자기 조직 묶음의 기존 적합 (e22 w04_bench.py의 경로 규칙)."""
    g = OWN[t]; return dict(EAb=W/"runs"/f"{t}__EAb_{g}.npz", T3all=(W/"runs"/f"{t}__T3all_{g}.npz" if t in NEW6 else J3/"runs"/f"{t}__T3all.npz"), HL10=(R3 if t == "N_AD" else Q3)/"runs"/f"{t}__HL10.npz")
def enriched():
    """농축된 쌍 가운데 발견 GWAS 13개를 뺀 253쌍(GWAS 66개)."""
    x = set(excluded()); p = [(i, g) for i, g in pairs(ALL12) if i not in x]; assert len(p) == 253 and len({i for i, _ in p}) == 66; return p
def grid(): ids = sorted({i for i, _ in enriched()}); return [(i, g) for i in ids for g in ALL12]
def save_Q(V, path):
    """{(GWAS, 묶음): {이름: (값, delete 값)}} 저장. 쌍마다 이름의 집합이 같아야 한다."""
    ks = sorted(V); qs = sorted(V[ks[0]]); assert all(sorted(V[k]) == qs for k in ks); out = dict(id=np.array([i for i, _ in ks]), group=np.array([g for _, g in ks]), qs=np.array(qs))
    for q in qs: out[f"{q}|v"] = np.array([V[k][q][0] for k in ks]); out[f"{q}|dv"] = np.array([V[k][q][1] for k in ks])
    np.savez(path, **out)
def load_Q(path):
    z = np.load(path, allow_pickle=False); ks = [(str(i), str(g)) for i, g in zip(z["id"], z["group"])]; qs = [str(q) for q in z["qs"]]
    return {k: {q: (float(z[f"{q}|v"][r]), z[f"{q}|dv"][r]) for q in qs} for r, k in enumerate(ks)}
