"""e27 b02: 외부 독립 GWAS에서 지도의 특성 R1–R3을 본다.
 쓰는 GWAS: QC(b01)의 SNP 수·h2_z·rg² 기준을 채운 MVP GWAS 16개. 표본 겹침은 설계로 판단해 컨소시엄 GWAS 5개는 쓰지 않는다.
 모형: 16 × 12 = 192쌍에 M1_<g>와 SPb_<g>; 농축된 쌍(그 GWAS의 M1 τ* > 0, 단측 P < 0.05/12)에 T3all_<g>, EAb_<g>, HL10_<g>.
 단계 (python -I -X utf8 b02_fit_test.py check | fix <문서> | fit1 <k> <K> | select | fit2 <k> <K> | test):
   check  = 패널 GWAS만 쓴다. T064의 기존 적합 다섯(M1·T3all은 e20, EAb·HL10은 e24, SPb는 e26; 모두 stromal)을 이 코드로 다시 돌려 계수와 delete 값이 같아야 한다(상대 차이 < 1e-9).
            패널의 M1 τ*·표준오차·P(u02_lineage.csv)와 e26의 쌍 값(a04_spb.csv, a04_old.csv의 T064)을 이 코드의 함수로 다시 낸다(차이 < 1e-9). 다르면 멈춘다.
   fix    = R1–R3의 명제와 기준을 적은 문서를 기록한다. exp4b/runs에 __BASE 말고 다른 적합이 하나도 없어야 한다. 그 문서의 SHA-256, 시각, 쓰는 GWAS를 results/b02_fixed.txt에 적는다. 한 번만 돈다.
   fit1   = M1과 SPb (384개)의 k번째 조각.  select = 농축된 쌍을 정한다.  fit2 = 농축된 쌍 × (T3all, EAb, HL10)의 k번째 조각. fix가 없으면 돌지 않는다. 재실행 안전.
   test   = 값 추출과 R1–R3.
     R1·R2: 농축된 쌍 전체에 평균 하나를 두는 가중 모형(blib.one_mean)의 N(T3all), M(EAb), R = M / N, Δ(HL10의 H10 − Lo10). 표준오차는 200블록 jackknife.
     R3a: d_i(Sp) = 예상 조직 묶음의 q_Sp 평균 − 나머지 묶음의 평균; 예상 조직이 myeloid가 아닌 GWAS의 단순 평균(공동 jackknife).  R3b: s_i = 열두 묶음의 q_Sh 평균; 16개의 단순 평균.
 출력: results/b02_check.txt, b02_fixed.txt, b02_select.csv, b02_spb.csv, b02_old.csv, b02_tests.csv, b02_r3_gwas.csv, b02_summary.txt | exp4b/runs/<key>__<모형>.npz, exp4b/b02_{spb,old}.npz
"""
import sys, re, time, hashlib, datetime
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from scipy import stats
from blib import *
STAGE = sys.argv[1]; RUN.mkdir(parents=True, exist_ok=True); Z95 = 1.959963984540054; FIXED = RES/"b02_fixed.txt"; E26 = EXP.parent/"e26_tissue_specificity"; GM = AA/"gmat"
EXT = external(); QC = pd.read_csv(RES/"b01_qc.csv").set_index("key")
KEYS = [k for k in EXT.index if EXT.source[k] == "MVP"]; assert len(KEYS) == 16 and all(bool(QC.ok_snp[k]) and bool(QC.ok_h2[k]) and bool(QC.ok_rg[k]) for k in KEYS)
EXPD = {k: list(EXT.expected[k]) for k in KEYS}; assert all(g in ALL12 for v in EXPD.values() for g in v)
PRIM = [k for k in KEYS if "myeloid" not in EXPD[k]]; assert len(PRIM) == 15
NAME = EXT.trait.to_dict()
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
SDC3 = pd.read_csv(C3/"annot_sd_common.csv", index_col=0).sd_common
def tau1(path, g):
    """조직 묶음 모형의 τ*, jackknife 표준오차, h² (e20 u02_lineage.py의 tau1과 같다)."""
    z = np.load(path); h2 = float(z["h2_log"]); names = [strip(str(n)) for n in z["names"]]; k = names.index(f"L5_{g}"); f = SDC3[f"L5_{g}"] * m_tot() / h2
    return float(z["coef"][k] * f), jse(z["part_delete"][:, k] * f), h2
# ---------- 교차곱(e26 a04_values.py gmat의 출력)과 값 (a04_values.py와 같은 식) ----------
def load_G():
    Z = [np.load(GM/f"chr{c}.npz") for c in range(1, 23)]; BN = [str(x) for x in Z[0]["base_names"]]; assert all([str(x) for x in z["base_names"]] == BN for z in Z)
    BM = sum(z["base_M"] for z in Z); MT = int(sum(int(z["M_tot"]) for z in Z)); assert MT == round(m_tot())
    return BN, BM, MT, {g: dict(names=[str(x) for x in Z[0][f"{g}|names"]], G=sum(z[f"{g}|G"] for z in Z), M=sum(z[f"{g}|M"] for z in Z)) for g in ALL12}
def setup_values():
    global BN, BM, MT, GG, SDc, Mb
    BN, BM, MT, GG = load_G(); SDc = sd_common(); Mb = m_tot()
def prop(g, cols, coef, rows):
    N = GG[g]["names"]; allc = BN + N; ix = [allc.index(c) for c in cols]; Mv = np.concatenate([BM, GG[g]["M"]])[ix]; coef = np.asarray(coef, float); tot = coef @ Mv; out = {}
    for r in rows: ph = (coef @ GG[g]["G"][N.index(r)][ix]) / tot; out[r] = (ph, ph / (GG[g]["M"][N.index(r)] / MT))
    return out
def read(path):
    z = np.load(path); return [strip(str(n)) for n in z["names"]], z["coef"], z["part_delete"], float(z["h2_log"])
def spb_values(path, g):
    cols, coef, pd_, h2 = read(path); assert len(cols) == 114 and cols[:97] == BN, (len(cols), path); v = {}; rows = [f"{k}_{g}" for k in CLS]; p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for k, r in zip(CLS, rows):
        j = cols.index(r); f = Mb / h2; v[f"q_{k}"] = (float(coef[j] * f), pd_[:, j] * f); v[f"tau_{k}"] = (float(coef[j] * f * SDc[r]), pd_[:, j] * f * SDc[r]); v[f"ph_{k}"] = (float(p0[r][0]), p1[r][0]); v[f"en_{k}"] = (float(p0[r][1]), p1[r][1])
    for m in ("CAGE", "H3K27ac"): j = cols.index(f"L5_{g}_{m}"); f = SDc[f"L5_{g}_{m}"] * Mb / h2; v[f"tau_{m}"] = (float(coef[j] * f), pd_[:, j] * f)
    Mk = np.array([GG[g]["M"][GG[g]["names"].index(r)] for r in rows]); v["ph_L5"] = (sum(v[f"ph_{k}"][0] for k in CLS), sum(v[f"ph_{k}"][1] for k in CLS)); v["en_L5"] = (v["ph_L5"][0] / (Mk.sum() / MT), v["ph_L5"][1] / (Mk.sum() / MT))
    v["q_L5"] = (float(sum(w * v[f"q_{k}"][0] for w, k in zip(Mk / Mk.sum(), CLS))), sum(w * v[f"q_{k}"][1] for w, k in zip(Mk / Mk.sum(), CLS)))
    return v, h2
def old_values(paths, g):
    v = values(paths, g); cols, coef, pd_, h2 = read(paths["HL10"]); rows = [f"{h}_{g}_{m}" for m in LAY for h in ("H10", "Lo10")]; assert cols[:97] == BN and set(rows) == set(cols[97:]), cols[97:]
    p0 = prop(g, cols, coef, rows); p1 = prop(g, cols, pd_, rows)
    for m in LAY:
        for h in ("H10", "Lo10"): r = f"{h}_{g}_{m}"; v[f"en{h}_{m}"] = (float(p0[r][1]), p1[r][1])
        v[f"enD_{m}"] = (v[f"enH10_{m}"][0] - v[f"enLo10_{m}"][0], v[f"enH10_{m}"][1] - v[f"enLo10_{m}"][1])
    return v
def ext_paths(k, g): return dict(EAb=RUN/f"{k}__EAb_{g}.npz", T3all=RUN/f"{k}__T3all_{g}.npz", HL10=RUN/f"{k}__HL10_{g}.npz")
def table(V, extra):
    rows = []
    for (i, g), v in sorted(V.items()):
        r = dict(key=i, group=g, **extra(i, g))
        for q in sorted(v): r[q] = v[q][0]; r[q + "_se"] = jse(v[q][1])
        rows.append(r)
    return pd.DataFrame(rows)
# =====================================================================================================================
if STAGE == "check":
    run = runner(); T = BB/"test"; T.mkdir(parents=True, exist_ok=True); worst = 0.0
    for model, old in (("M1_stromal", U), ("T3all_stromal", U), ("EAb_stromal", YY), ("HL10_stromal", YY), ("SPb_stromal", AA)):
        a = run(panel_ss("T064"), model, T/f"CHECK_T064__{model}"); b = np.load(old/"runs"/f"T064__{model}.npz"); assert list(a["names"]) == list(b["names"])
        d1, d2 = rel(a["coef"], b["coef"]), rel(a["part_delete"], b["part_delete"]); worst = max(worst, d1, d2); P(f"확인: T064 {model} — 계수 상대 차이 {d1:.1e}, delete 값 {d2:.1e}")
    assert worst < 1e-9, "재현 실패 — 멈춘다"
    u = lineage(); u = u[u.fit == "ok"]; w = 0.0
    for r in u.itertuples(): t, s, h2 = tau1(U/"runs"/f"{r.id}__M1_{r.lineage}.npz", r.lineage); w = max(w, abs(t - r.tau), abs(s - r.se), abs(float(stats.norm.sf(t / s)) - r.p1))
    P(f"확인: 패널 {len(u)}쌍의 조직 묶음 모형 τ*·표준오차·단측 P를 다시 냄 — u02_lineage.csv와 가장 큰 차이 {w:.1e}"); assert w < 1e-9
    setup_values(); S = pd.read_csv(E26/"results"/"a04_spb.csv").set_index(["id", "group"]); O = pd.read_csv(E26/"results"/"a04_old.csv").set_index(["id", "group"]); w2 = 0.0
    for g in ALL12:
        v, _ = spb_values(AA/"runs"/f"T064__SPb_{g}.npz", g)
        for q in v: w2 = max(w2, abs(v[q][0] - S.loc[("T064", g), q]), abs(jse(v[q][1]) - S.loc[("T064", g), q + "_se"]))
    v = old_values(pair_paths("T064", "stromal"), "stromal")
    for q in v: w2 = max(w2, abs(v[q][0] - O.loc[("T064", "stromal"), q]), abs(jse(v[q][1]) - O.loc[("T064", "stromal"), q + "_se"]))
    P(f"확인: T064의 SPb 값(열두 묶음)과 기존 적합의 값(stromal)을 다시 냄 — 4a의 표와 가장 큰 차이 {w2:.1e}"); assert w2 < 1e-9
    P("통과"); (RES/"b02_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
if STAGE == "fix":
    doc = Path(sys.argv[2]); assert doc.exists(), doc; assert not FIXED.exists(), "이미 고정했다 — 고정은 한 번뿐이다"
    other = sorted(p.name for p in RUN.glob("*.npz") if "__BASE" not in p.name); assert not other, ("서열 모델 주석을 넣은 적합이 이미 있다", other[:5])
    sha = hashlib.sha256(doc.read_bytes()).hexdigest(); now = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    P(f"고정 문서: {doc.name}"); P(f"SHA-256: {sha}"); P(f"고정 시각: {now}"); P(f"exp4b/runs의 적합: __BASE {len(list(RUN.glob('*__BASE.npz')))}개, 그 밖 0개")
    P(f"쓰는 외부 GWAS {len(KEYS)}개: " + ", ".join(KEYS)); P("쓰지 않는 것: " + ", ".join(k for k in EXT.index if k not in KEYS)); P(f"R3a의 주 통계량에 쓰는 GWAS {len(PRIM)}개 (예상 조직이 myeloid인 {', '.join(k for k in KEYS if k not in PRIM)}을 뺀다)")
    for k in KEYS: P(f"  {k} {NAME[k]}: {', '.join(EXPD[k])}")
    FIXED.write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
SEL = RES/"b02_select.csv"
def jobs1(): return [(k, f"M1_{g}") for k in KEYS for g in ALL12] + [(k, f"SPb_{g}") for k in KEYS for g in ALL12]
def jobs2(): s = pd.read_csv(SEL); return [(r.key, f"{m}_{r.group}") for r in s[s.cls == "enriched"].itertuples() for m in ("T3all", "EAb", "HL10")]
if STAGE in ("fit1", "fit2"):
    assert FIXED.exists(), "고정을 먼저 기록한다 (b02_fit_test.py fix <고정 문서>)"
    k, K = int(sys.argv[2]), int(sys.argv[3]); jobs = (jobs1() if STAGE == "fit1" else jobs2())[k::K]; run = runner(); t0 = time.time(); nf = 0; new = 0
    for i, (t, m) in enumerate(jobs):
        out = RUN/f"{t}__{m}"; fail = Path(f"{out}.FAILED.txt")
        if fail.exists(): nf += 1; continue
        new += not Path(f"{out}.npz").exists()
        try: run(ext_ss(t), m, out)
        except EmptyBlock as e: fail.write_text(str(e), encoding="utf-8"); nf += 1
        if (i + 1) % 5 == 0 or i + 1 == len(jobs): (BB/f"STATUS_b02_{STAGE}_{k}of{K}.txt").write_text(f"[{i + 1}/{len(jobs)}] {t} {m} ({(time.time() - t0) / 60:.1f}분, 실패 {nf})", encoding="utf-8")
    print(f"{STAGE} 조각 {k}/{K}: {len(jobs)}개 끝(새로 적합 {new}개), 실패 {nf}개, {(time.time() - t0) / 60:.1f}분", flush=True); sys.exit(0)
if STAGE == "select":
    assert FIXED.exists(); rows = []
    for k in KEYS:
        for g in ALL12:
            p = RUN/f"{k}__M1_{g}.npz"; assert p.exists(), f"없는 적합 {p.name} — fit1을 먼저 돌린다"; t, s, h2 = tau1(p, g); z = t / s; p1 = float(stats.norm.sf(z))
            rows.append(dict(key=k, trait=NAME[k], group=g, expected=g in EXPD[k], tau=t, se=s, z=z, p1=p1, h2=h2, cls="enriched" if (t > 0 and p1 < .05 / 12) else ("non-enriched" if p1 >= .05 else "between")))
    S = pd.DataFrame(rows); S.to_csv(SEL, index=False); e = S[S.cls == "enriched"]
    P(f"== 농축된 쌍 (외부 GWAS 자신의 M1_<g>: τ* > 0, 단측 P < 0.05/12): {len(e)}쌍 / 192, GWAS {e.key.nunique()}개; 농축되지 않은 쌍 {int((S.cls == 'non-enriched').sum())}, 사이 {int((S.cls == 'between').sum())}")
    P(f"   농축된 쌍 가운데 예상 조직 묶음인 것 {int(e.expected.sum())}쌍; 예상 조직 쌍 {int(S.expected.sum())}개 가운데 농축된 것 {int((S.expected & (S.cls == 'enriched')).sum())}개")
    for k in KEYS:
        d = S[S.key == k].sort_values("z", ascending=False); P(f"   {k} {NAME[k]:32s} 예상 {','.join(KO[g] for g in EXPD[k]):24s} | 농축: " + (", ".join(f"{KO[r.group]}{'*' if r.expected else ''} (z {r.z:+.1f})" for r in d[d.cls == "enriched"].itertuples()) or "없음") + f" | 가장 큰 묶음 {KO[d.group.iloc[0]]}")
    P("   묶음마다 농축된 쌍 수: " + ", ".join(f"{KO[g]} {int((e.group == g).sum())}" for g in ALL12)); P(f"   다음 적합: {len(e) * 3}개 (T3all, EAb, HL10)")
    (RES/"b02_select.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
# =====================================================================================================================
assert STAGE == "test" and FIXED.exists()
setup_values(); S = pd.read_csv(SEL); cl = {(r.key, r.group): r.cls for r in S.itertuples()}; EN_ = sorted(p for p, c in cl.items() if c == "enriched"); NE = sorted(p for p, c in cl.items() if c == "non-enriched"); ALLP = sorted(cl); assert len(ALLP) == 192
miss = [f"{k}__SPb_{g}" for k, g in ALLP if not (RUN/f"{k}__SPb_{g}.npz").exists()] + [p.name for k, g in EN_ for p in ext_paths(k, g).values() if not p.exists()]; assert not miss, ("끝나지 않은 적합", miss[:8])
VS = {}; H2 = {}
for k, g in ALLP: VS[(k, g)], H2[(k, g)] = spb_values(RUN/f"{k}__SPb_{g}.npz", g)
VO = {(k, g): old_values(ext_paths(k, g), g) for k, g in EN_}
ex = lambda k, g: dict(trait=NAME[k], expected=g in EXPD[k], cls=cl[(k, g)])
table(VS, lambda k, g: dict(ex(k, g), h2=H2[(k, g)])).to_csv(RES/"b02_spb.csv", index=False); save_Q(VS, BB/"b02_spb.npz")
if VO: table(VO, ex).to_csv(RES/"b02_old.csv", index=False); save_Q(VO, BB/"b02_old.npz")
rows = []
def rec(**kw):
    if "estimate" in kw and "se" in kw and kw["se"] == kw["se"] and kw["se"] > 0: kw["ci_lo"], kw["ci_hi"] = kw["estimate"] - Z95 * kw["se"], kw["estimate"] + Z95 * kw["se"]; kw["z"] = kw["estimate"] / kw["se"]; kw["p_one_sided"] = float(stats.norm.sf(kw["z"]))
    rows.append(kw); return kw
def fmt(k, d=2): return f"{k['estimate']:+.{d}f} ± {k['se']:.{d}f}"
def fp(k, d=2): return f"{fmt(k, d)} (z {k['z']:+.2f}, 단측 P = {k['p_one_sided']:.1e})"
VERDICT = {}
# ---------- R1, R2 ----------
P(f"== 실험 4b: 외부 GWAS {len(KEYS)}개 (모두 MVP) × 12묶음 = {len(ALLP)}쌍. 농축된 쌍 {len(EN_)}개(GWAS {len({k for k, _ in EN_})}개), 농축되지 않은 쌍 {len(NE)}개")
P("   고정: " + FIXED.read_text(encoding="utf-8").splitlines()[1] + "; " + FIXED.read_text(encoding="utf-8").splitlines()[2])
def layers(tag, pairs, title):
    """평균 하나를 두는 가중 모형으로 세 층위의 N, M, R, Δ와 층위 사이의 차이."""
    if len(pairs) < 3 or len({k for k, _ in pairs}) < 2: P(f"\n-- {title}: 쌍 {len(pairs)}개 — 너무 적어 내지 않는다"); return None
    P(f"\n-- {title}: 쌍 {len(pairs)}개, GWAS {len({k for k, _ in pairs})}개"); o = {}
    for l in LAY:
        M = one_mean({p: VO[p][f"y_{l}"] for p in pairs}, pairs); N = one_mean({p: VO[p][f"y0_{l}"] for p in pairs}, pairs); D = one_mean({p: VO[p][f"d_{l}"] for p in pairs}, pairs)
        o[l] = dict(N=N[:2], M=M[:2], R=(M[0] / N[0], M[1] / N[1]), D=D[:2]); k = {s: rec(test="R1R2", set=tag, layer=l, stat=s, n_pairs=len(pairs), n_gwas=M[2], estimate=float(o[l][s][0]), se=jse(o[l][s][1])) for s in ("N", "M", "R", "D")}
        eh = {h: one_mean({p: VO[p][f"en{h}_{l}"] for p in pairs}, pairs) for h in ("H10", "Lo10")}; ke = {h: rec(test="R1R2", set=tag, layer=l, stat=f"en_{h}", n_pairs=len(pairs), estimate=eh[h][0], se=jse(eh[h][1])) for h in eh}
        P(f"   {l:8s} N(효과만) {fmt(k['N'])} | M(활성 통제 뒤) {fp(k['M'])} | R = M/N {k['R']['estimate']:+.2f} ({k['R']['ci_lo']:+.2f}–{k['R']['ci_hi']:+.2f}) | Δ(반분 차이) {fp(k['D'])} | 농축 배수 H10 {fmt(ke['H10'], 1)}, Lo10 {fmt(ke['Lo10'], 1)}")
    dR = rec(test="R1R2", set=tag, layer="DNASE − CAGE", stat="R difference", estimate=float(o["DNASE"]["R"][0] - o["CAGE"]["R"][0]), se=jse(o["DNASE"]["R"][1] - o["CAGE"]["R"][1]))
    dD = rec(test="R1R2", set=tag, layer="DNASE − CAGE", stat="D difference", estimate=float(o["DNASE"]["D"][0] - o["CAGE"]["D"][0]), se=jse(o["DNASE"]["D"][1] - o["CAGE"]["D"][1]))
    P(f"   R_DNASE − R_CAGE = {fp(dR)};  Δ_DNASE − Δ_CAGE = {fp(dD)}"); return dict(M=rows[[i for i, r in enumerate(rows) if r.get("set") == tag and r.get("layer") == "DNASE" and r.get("stat") == "M"][-1]], D=rows[[i for i, r in enumerate(rows) if r.get("set") == tag and r.get("layer") == "DNASE" and r.get("stat") == "D"][-1]], dR=dR, dD=dD)
P("\n===== R1·R2 (농축된 쌍; 평균 하나를 두는 가중 모형) =====")
ngw = len({k for k, _ in EN_}); main = layers("all enriched (primary)", EN_, "주 통계량: 농축된 쌍 전체 (myeloid 쌍 포함)")
if ngw < 10 or main is None:
    P(f"\n   농축된 쌍이 있는 외부 GWAS {ngw}개 < 10 — R1·R2는 판정하지 않는다(값만 적는다)."); VERDICT["R1"] = VERDICT["R2"] = "판정하지 않음 (농축된 쌍이 있는 GWAS 10개 미만)"
else:
    r1 = main["M"]["estimate"] > 0 and main["M"]["p_one_sided"] < .01 and main["D"]["estimate"] > 0 and main["D"]["p_one_sided"] < .01
    r2 = main["dR"]["estimate"] > 0 and main["dR"]["p_one_sided"] < .01 and main["dD"]["estimate"] > 0 and main["dD"]["p_one_sided"] < .05
    VERDICT["R1"] = ("재현" if r1 else "재현되지 않음") + f" — M_DNASE {fp(main['M'])} [기준 P < 0.01]; Δ_DNASE {fp(main['D'])} [기준 P < 0.01]"
    VERDICT["R2"] = ("재현" if r2 else "재현되지 않음") + f" — R_DNASE − R_CAGE {fp(main['dR'])} [기준 P < 0.01]; Δ_DNASE − Δ_CAGE {fp(main['dD'])} [기준 P < 0.05]"
P("\n   (아래는 판정에 쓰지 않는다)")
layers("non-myeloid pairs", [p for p in EN_ if p[1] != "myeloid"], "myeloid 쌍을 뺀 것"); layers("expected-tissue pairs", [p for p in EN_ if p[1] in EXPD[p[0]]], "예상 조직 묶음의 쌍만"); layers("other pairs", [p for p in EN_ if p[1] not in EXPD[p[0]]], "예상 조직이 아닌 묶음의 쌍만")
if VO:
    P("\n   농축된 쌍마다 (DNase: N → M, Δ; CAGE: N → M, Δ)")
    for k, g in EN_:
        v = VO[(k, g)]; P(f"   {k} {NAME[k]:30s} {KO[g]:16s}{'*' if g in EXPD[k] else ' '} DNase {v['y0_DNASE'][0]:+.2f} → {v['y_DNASE'][0]:+.2f}±{jse(v['y_DNASE'][1]):.2f}, Δ {v['d_DNASE'][0]:+.2f}±{jse(v['d_DNASE'][1]):.2f} | CAGE {v['y0_CAGE'][0]:+.2f} → {v['y_CAGE'][0]:+.2f}±{jse(v['y_CAGE'][1]):.2f}, Δ {v['d_CAGE'][0]:+.2f}±{jse(v['d_CAGE'][1]):.2f}")
    for g in ALL12:
        pp = [p for p in EN_ if p[1] == g]
        if len(pp) >= 2: a = ivw([VO[p]["y_DNASE"] for p in pp]); b = ivw([VO[p]["d_DNASE"] for p in pp]); ka = rec(test="R1R2", set="group ivw", layer="DNASE", stat="M", group=g, n_pairs=len(pp), estimate=a[0], se=jse(a[1])); kb = rec(test="R1R2", set="group ivw", layer="DNASE", stat="D", group=g, n_pairs=len(pp), estimate=b[0], se=jse(b[1])); P(f"   묶음 {KO[g]:16s} (쌍 {len(pp)}) 역분산 가중 평균 DNase M {fmt(ka)}, Δ {fmt(kb)}")
# ---------- R3 ----------
P("\n===== R3 (SPb; 16 GWAS × 열두 묶음 모두, 조직은 미리 적은 예상 조직) =====")
QN = ("q_Sp", "q_Md", "q_Sh", "q_L5", "tau_Sp", "tau_Md", "tau_Sh", "en_Sp", "en_Md", "en_Sh")
def d_of(q, k): e = EXPD[k]; o = [g for g in ALL12 if g not in e]; return (float(np.mean([VS[(k, g)][q][0] for g in e]) - np.mean([VS[(k, g)][q][0] for g in o])), np.mean([VS[(k, g)][q][1] for g in e], 0) - np.mean([VS[(k, g)][q][1] for g in o], 0))
def s_of(q, k, gs=ALL12): return (float(np.mean([VS[(k, g)][q][0] for g in gs])), np.mean([VS[(k, g)][q][1] for g in gs], 0))
def avg(items): return float(np.mean([x[0] for x in items])), np.mean([x[1] for x in items], 0)
DT = {(q, k): d_of(q, k) for q in QN for k in KEYS}; ST_ = {(q, k): s_of(q, k) for q in QN for k in KEYS}; gw = []
for k in KEYS:
    r = dict(key=k, trait=NAME[k], expected=",".join(EXPD[k]), in_primary=k in PRIM, n_enriched=sum(p[0] == k for p in EN_), top_q_Sp_group=max(ALL12, key=lambda g: VS[(k, g)]["q_Sp"][0]))
    r["top_is_expected"] = r["top_q_Sp_group"] in EXPD[k]
    for q in QN: r[f"d_{q}"] = DT[(q, k)][0]; r[f"d_{q}_se"] = jse(DT[(q, k)][1]); r[f"mean12_{q}"] = ST_[(q, k)][0]; r[f"mean12_{q}_se"] = jse(ST_[(q, k)][1]); r[f"expected_{q}"] = s_of(q, k, EXPD[k])[0]; r[f"expected_{q}_se"] = jse(s_of(q, k, EXPD[k])[1])
    gw.append(r)
GWT = pd.DataFrame(gw); GWT.to_csv(RES/"b02_r3_gwas.csv", index=False)
P("\n-- GWAS마다: 예상 조직의 q_Sp 평균, d(Sp) = 예상 조직 − 나머지, 열두 묶음의 q_Sh 평균 s, d(Sh)")
for r in GWT.itertuples():
    P(f"   {r.key} {r.trait:30s} 예상 {','.join(KO[g] for g in EXPD[r.key]):22s} q_Sp(예상) {r.expected_q_Sp:+6.2f}±{r.expected_q_Sp_se:.2f} | d(Sp) {r.d_q_Sp:+6.2f}±{r.d_q_Sp_se:.2f} (z {r.d_q_Sp / r.d_q_Sp_se:+.1f}) | s(Sh) {r.mean12_q_Sh:+6.2f}±{r.mean12_q_Sh_se:.2f} (z {r.mean12_q_Sh / r.mean12_q_Sh_se:+.1f}) | d(Sh) {r.d_q_Sh:+6.2f}±{r.d_q_Sh_se:.2f} | q_Sp가 가장 큰 묶음 {KO[r.top_q_Sp_group]}{'*' if r.top_is_expected else ''}{'' if r.in_primary else '  [주 통계량에서 뺌]'}")
SETS = {"primary: 15 non-myeloid": PRIM, "all 16": KEYS}
P("\n-- GWAS에 걸친 단순 평균 (공동 jackknife)")
RES3 = {}
for q in QN:
    for name, ks in SETS.items():
        a = avg([DT[(q, k)] for k in ks]); kk = rec(test="R3", set=name, stat=f"d({q})", n_gwas=len(ks), estimate=a[0], se=jse(a[1]), n_positive=int(sum(DT[(q, k)][0] > 0 for k in ks))); RES3[("d", q, name)] = (kk, a)
        b = avg([ST_[(q, k)] for k in ks]); k2 = rec(test="R3", set=name, stat=f"mean12({q})", n_gwas=len(ks), estimate=b[0], se=jse(b[1]), n_positive=int(sum(ST_[(q, k)][0] > 0 for k in ks))); RES3[("s", q, name)] = (k2, b)
        c = avg([s_of(q, k, EXPD[k]) for k in ks]); k3 = rec(test="R3", set=name, stat=f"expected({q})", n_gwas=len(ks), estimate=c[0], se=jse(c[1]), n_positive=int(sum(s_of(q, k, EXPD[k])[0] > 0 for k in ks)))
        P(f"   {q:7s} [{name:24s}] 예상 조직 − 나머지 d = {fp(kk)}, 양수 {kk['n_positive']}/{len(ks)} | 예상 조직의 평균 {fmt(k3)} | 열두 묶음의 평균 {fp(k2)}, 양수 {k2['n_positive']}/{len(ks)}")
for m in ("q", "tau", "en"):
    for name, ks in SETS.items():
        a, b = RES3[("d", f"{m}_Sp", name)][1], RES3[("d", f"{m}_Sh", name)][1]; kk = rec(test="R3", set=name, stat=f"d({m}_Sp) − d({m}_Sh)", n_gwas=len(ks), estimate=a[0] - b[0], se=jse(a[1] - b[1])); P(f"   d(Sp) − d(Sh) [{m}; {name}]: {fp(kk)}")
P(f"   q_Sp가 가장 큰 묶음이 예상 조직인 GWAS: {int(GWT.top_is_expected.sum())}/16 (주 통계량의 15개 가운데 {int(GWT[GWT.in_primary].top_is_expected.sum())}); 우연이면 GWAS마다 (예상 묶음 수)/12")
a = RES3[("d", "q_Sp", "primary: 15 non-myeloid")][0]; b = RES3[("s", "q_Sh", "all 16")][0]
VERDICT["R3a"] = ("재현" if (a["estimate"] > 0 and a["p_one_sided"] < .05) else "재현되지 않음") + f" — 15개 GWAS의 d(q_Sp) 평균 {fp(a)}, 양수 {a['n_positive']}/15 [기준 P < 0.05]"
VERDICT["R3b"] = ("재현" if (b["estimate"] > 0 and b["p_one_sided"] < .05) else "재현되지 않음") + f" — 16개 GWAS의 열두 묶음 q_Sh 평균 {fp(b)}, 양수 {b['n_positive']}/16 [기준 P < 0.05]"
x20 = [k for k in KEYS if k not in PRIM][0]; P(f"   따로: {x20} {NAME[x20]} (예상 myeloid) d(q_Sp) = {DT[('q_Sp', x20)][0]:+.2f} ± {jse(DT[('q_Sp', x20)][1]):.2f}")
P("\n-- 묶음마다: 그 묶음이 예상 조직인 GWAS의 q_Sp 평균과 아닌 GWAS의 q_Sp 평균 (16개 모두)")
for g in ALL12:
    ins = [k for k in KEYS if g in EXPD[k]]; outs = [k for k in KEYS if g not in EXPD[k]]; o = avg([VS[(k, g)]["q_Sp"] for k in outs]); s = avg([VS[(k, g)]["q_Sh"] for k in KEYS]); ko = rec(test="R3", set="by group", group=g, stat="q_Sp, not expected", n_gwas=len(outs), estimate=o[0], se=jse(o[1])); ks_ = rec(test="R3", set="by group", group=g, stat="q_Sh, all", n_gwas=16, estimate=s[0], se=jse(s[1]))
    if ins: i = avg([VS[(k, g)]["q_Sp"] for k in ins]); ki = rec(test="R3", set="by group", group=g, stat="q_Sp, expected", n_gwas=len(ins), estimate=i[0], se=jse(i[1]))
    P(f"   {KO[g]:16s} 예상인 GWAS {len(ins)}개: q_Sp " + (fmt(ki) if ins else "   —   ") + f" | 아닌 GWAS {len(outs)}개: q_Sp {fmt(ko)} | q_Sh(16개) {fmt(ks_)}")
P("\n-- 보조: M1_<g>로 고른 농축된 쌍과 농축되지 않은 쌍 (선택이 들어간다)")
for tag, pp in (("enriched", EN_), ("non-enriched", NE)):
    if len(pp) >= 3:
        for q in ("tau_Sp", "tau_Md", "tau_Sh", "q_Sp", "q_Sh", "en_Sp", "en_Sh"):
            try: m = one_mean({p: VS[p][q] for p in pp}, pp); kk = rec(test="R3 aux", set=tag, stat=q, n_pairs=len(pp), n_gwas=m[2], estimate=m[0], se=jse(m[1])); P(f"   [{tag:12s}; 쌍 {len(pp)}] {q:7s} 평균 하나 모형 {fmt(kk)}")
            except AssertionError as e: P(f"   [{tag}] {q}: 수렴하지 않아 내지 않음")
P("\n===== 판정 =====")
for r in ("R1", "R2", "R3a", "R3b"): P(f"   {r}: {VERDICT[r]}"); rows.append(dict(test="verdict", stat=r, verdict=VERDICT[r]))
pd.DataFrame(rows).to_csv(RES/"b02_tests.csv", index=False); (RES/"b02_summary.txt").write_text("\n".join(log), encoding="utf-8"); print(f"가장 큰 투영 기울기 {PG[0]:.1e}", file=sys.stderr)
