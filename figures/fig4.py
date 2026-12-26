# -*- coding: utf-8 -*-
"""Figure 4 — 예측 활성을 모형에 넣었을 때의 CAGE 효과 주석과 DNase 효과 주석 (14형질과 106개 GWAS의 패널).
 a 14형질(예상 조직 묶음): 가로 = 효과 주석만 넣은 τ*(T3all의 ν), 세로 = 활성 네 구간을 함께 넣은 τ*(EAb의 μ), 세로 구간 = 95% CI. 실선 = y = x와 y = 0.
   마름모 = 14형질의 역분산 가중 평균.
 b 패널의 농축된 쌍(열두 묶음 모형): 묶음별 활성 구간을 넣은 τ* — CAGE(EAb), DNase(EAb), DNase(활성 일곱 구간 EAbL). 맨 아래 = 11개 묶음을 합친 값.
 c 같은 줄 순서: 활성 상위 10% 안에서 활성을 맞춘 두 절반의 차이 Δτ*(HL10의 δ) — CAGE, DNase.
 d 활성 상위 10% 안 DNase 효과가 큰 절반(H10)과 작은 절반(Lo10)의 유전체 성질: 12개 묶음의 중앙값(점)과 사분위 범위(선).
   줄 순서: DHS, 전사인자 결합 자리, TSS 2 kb 안, 보존 요소, 인핸서.
 b와 c는 한 모형(열두 묶음 모형)의 값이다: b = a05_axis5.csv, c = z05_supplementary.csv(set == "twelve"). 두 파일의 μ가 같은지 확인한다.
 자료: e26_tissue_specificity/results/a05_axis3_bench.csv, a05_axis5.csv, a01_annot_props.csv; e25_layer_generality/results/z05_supplementary.csv.
 결과 파일만 읽는다. 새 적합 없음(a의 가중 평균과 d의 중앙값·사분위수만 여기서 낸다).
실행: python figures/fig4.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/fig4.png, fig4.pdf, numbers_fig4.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from panels import *

BN = pd.read_csv(E26 / "a05_axis3_bench.csv"); AX = pd.read_csv(E26 / "a05_axis5.csv"); ZS = pd.read_csv(E25 / "z05_supplementary.csv"); PR = pd.read_csv(E26 / "a01_annot_props.csv")
ZT = ZS[ZS.set == "twelve"]
LAYS = ["CAGE", "DNASE"]; LAB = {"CAGE": "CAGE", "DNASE": "DNase"}

# ------------------------------------------------------------------ 자료
A = {l: BN[BN.layer == l].set_index("trait").loc[B14] for l in LAYS}
def ivw(x, se): w = 1 / se ** 2; return float((w * x).sum() / w.sum())
IV = {l: dict(nu=ivw(A[l].nu, A[l].nu_se), mu=ivw(A[l].mu, A[l].mu_se)) for l in LAYS}
assert [round(IV[l][k], 2) for l in LAYS for k in ("nu", "mu")] == [1.18, 0.12, 0.54, 0.49], IV
def ax5(l, g, s): r = one(AX, layer=l, group=g, stat=s); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), n=(None if pd.isna(r.n) else int(r.n)))
def zt(l, g, s): r = one(ZT, layer=l, group=g, stat=s); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi))
B = {g: {"CAGE": ax5("CAGE", g, "mu"), "DNASE": ax5("DNASE", g, "mu"), "DNASE_L": ax5("DNASE", g, "mu_L")} for g in LIN12}
B["pooled"] = {"CAGE": ax5("CAGE", "pooled", "M"), "DNASE": ax5("DNASE", "pooled", "M"), "DNASE_L": ax5("DNASE", "pooled", "M_L")}
C = {g: {l: zt(l, g, "delta") for l in LAYS} for g in LIN12}
C["pooled"] = {l: zt(l, None, "Delta") for l in LAYS}
for g in LIN12:                                                                                           # b와 c가 같은 모형인지: 두 파일의 μ가 같다
    for l in LAYS: assert abs(B[g][l]["est"] - zt(l, g, "mu")["est"]) < 1e-6, (g, l)
for l in LAYS: assert abs(B["pooled"][l]["est"] - zt(l, None, "M")["est"]) < 1e-6
NP = {g: B[g]["DNASE"]["n"] for g in LIN12}; assert sum(NP[g] for g in G11) == 246 and NP["neural_cells"] == 7
NPMIN, NPMAX = min(NP[g] for g in G11), max(NP[g] for g in G11); assert (NPMIN, NPMAX) == (14, 31)
assert [round(C["pooled"][l]["est"], 2) for l in LAYS] == [-0.01, 0.68] and [round(B["pooled"][k]["est"], 2) for k in ("CAGE", "DNASE", "DNASE_L")] == [0.10, 0.51, 0.52]
PROPS = [("DHS_Trynka", "Measured DHS"), ("TFBS_ENCODE", "TF binding site"), ("tss_within_2kb", "Within 2 kb of a TSS"), ("Conserved_LindbladToh", "Conserved element"), ("Enhancer_Hoffman", "Enhancer")]
D = {}
for col, lab in PROPS:
    D[col] = {}
    for s in ("H10", "Lo10"):
        v = 100 * PR[PR.set == s].set_index("group").loc[LIN12, col].to_numpy(); assert len(v) == 12
        D[col][s] = dict(median=float(np.median(v)), q1=float(np.percentile(v, 25)), q3=float(np.percentile(v, 75)), min=float(v.min()), max=float(v.max()))
assert [round(D[c][s]["median"], 1) for c in ("tss_within_2kb", "Conserved_LindbladToh", "TFBS_ENCODE") for s in ("H10", "Lo10")] == [21.6, 34.2, 7.5, 5.5, 58.4, 51.1]

# ------------------------------------------------------------------ 배치 (인치)
H = 5.45
TOP = H - .62                                              # 모든 축의 위 끝
fig, ov = new_fig(H)
# ---- a
AX0, AW, AH = .50, 2.12, 2.40; AY0 = TOP - AH
XL, YL = (-.75, 4.15), (-2.75, 5.40)
ax = add_ax(fig, H, AX0, AY0, AW, AH)
ax.axvline(0, color=GRID, lw=.6, zorder=.5); ax.axhline(0, color=MUTED, lw=.6, zorder=1)
ax.plot([XL[0], XL[1]], [XL[0], XL[1]], color=MUTED, lw=.6, zorder=1, solid_capstyle="butt")
for l in LAYS:
    for t in B14:
        r = A[l].loc[t]; lo, hi = r.mu - Z * r.mu_se, r.mu + Z * r.mu_se; assert XL[0] < r.nu < XL[1] and YL[0] < lo and hi < YL[1], (l, t)
        ci_v(ax, r.nu, lo, hi, tint(COL[l], .55), lw=.8)
for l in LAYS: ax.plot(A[l].nu, A[l].mu, zorder=3, **MK_F(COL[l]))
MEAN = lambda c: dict(marker="D", ms=4.6, mfc=c, mec=INK, mew=.8, ls="none")                # 14형질의 역분산 가중 평균(그림 6b의 평균 마름모와 같은 기호)
for l in LAYS: ax.plot([IV[l]["nu"]], [IV[l]["mu"]], zorder=5, **MEAN(COL[l]))
ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([0, 1, 2, 3, 4]); ax.set_yticks([-2, 0, 2, 4])
dot_axis(ax, zero=False, left=True)
ax.set_xlabel(TAU + " with effect annotations only", fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans")
ax.set_ylabel(TAU + " with activity bins", fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans")
LBL = [("CAGE", "N_LDL", -.12, 0, "right"), ("CAGE", "TC", -.02, None, "center"), ("DNASE", "BMD", .13, .22, "left")]      # dy None = 구간 위
for l, t, dx, dy, ha in LBL:
    r = A[l].loc[t]; s = "Height, BMD" if t == "BMD" else ABB[bare(t)]
    ax.text(r.nu + dx, r.mu + (Z * r.mu_se + .27 if dy is None else dy), s, fontsize=FSS, color=INK, ha=ha, va="center")
letter(ov, AX0 - .44, H - .04, "a")
x = AX0; yk = H - .47
for l in LAYS: x = key(ov, fig, x, yk, MK_F(COL[l]), LAB[l])
key(ov, fig, x, yk, dict(marker="D", ms=4.0, mfc="white", mec=INK, mew=.8, ls="none"), "mean of 14 traits")

# ---- b, c (줄을 같이 쓴다)
ROWS = [(g, i) for i, g in enumerate(G11)] + [("neural_cells", 11.6), ("pooled", 13.2)]
YLIM = (13.85, -.65); PH = TOP - .46; PY0 = .46
BX0, PW, GAP = 4.20, 1.40, .16; CX0 = BX0 + PW + GAP
RL = {**LN, "neural_cells": "Neural cells (n = 7)", "pooled": "Mean of 11 groups"}
def style(g, c, shape="o"):
    if g == "neural_cells": return MK_O(c, ms=2.9 if shape == "o" else 2.7, marker=shape)                 # 쌍 7개: 빈 기호(합친 값에 들어가지 않는다)
    if g == "pooled": return MK_F(c, ms=5.0 if shape == "o" else 4.6, marker=shape)
    return MK_F(c, ms=3.8 if shape == "o" else 3.5, marker=shape)
def rows_axis(ax, xlim, ticks, xlabel):
    for y in (10.8, 12.4): ax.axhline(y, color=GRID, lw=.6, zorder=.5)
    ax.set_xlim(*xlim); ax.set_ylim(*YLIM); ax.set_xticks(ticks); dot_axis(ax, xlabel)
# b
axb = add_ax(fig, H, BX0, PY0, PW, PH); BXL = (-.62, 1.28)
SER_B = [("CAGE", "CAGE", "o", -.27), ("DNASE", "DNASE", "o", 0.0), ("DNASE_L", "DNASE", "D", .27)]
for g, y in ROWS:
    for k, l, shp, dy in SER_B:
        p = B[g][k]; assert BXL[0] < p["lo"] and p["hi"] < BXL[1], (g, k)
        ci_h(axb, p["lo"], p["hi"], y + dy, COL[l]); axb.plot([p["est"]], [y + dy], zorder=3, **style(g, COL[l], shp))
    axb.text(-.045, y, RL[g], transform=axb.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
rows_axis(axb, BXL, [-.5, 0, .5, 1], TAU + " with activity bins")
letter(ov, BX0 - 1.28, H - .04, "b")
for j, (s, sty) in enumerate([("CAGE, four activity bins", MK_F(COL["CAGE"])), ("DNase, four activity bins", MK_F(COL["DNASE"])), ("DNase, seven activity bins", MK_F(COL["DNASE"], ms=3.5, marker="D"))]):
    key(ov, fig, BX0 - .02, H - .17 - j * .15, sty, s)
# c
axc = add_ax(fig, H, CX0, PY0, PW, PH); CXL = (-.72, 1.83)
SER_C = [("CAGE", -.15), ("DNASE", .15)]
for g, y in ROWS:
    for l, dy in SER_C:
        p = C[g][l]; assert CXL[0] < p["lo"] and p["hi"] < CXL[1], (g, l)
        ci_h(axc, p["lo"], p["hi"], y + dy, COL[l]); axc.plot([p["est"]], [y + dy], zorder=3, **style(g, COL[l]))
rows_axis(axc, CXL, [-.5, 0, .5, 1, 1.5], DTAU + " between matched halves")
letter(ov, CX0 - .10, H - .04, "c")
for j, l in enumerate(LAYS): key(ov, fig, CX0 + .08, H - .32 - j * .15, MK_F(COL[l]), LAB[l])

# ---- d
DX0, DW, DPITCH = 1.42, 1.20, .215; DH = len(PROPS) * DPITCH; DY0 = .46
axd = add_ax(fig, H, DX0, DY0, DW, DH); cD = COL["DNASE"]
for i, (col, lab) in enumerate(PROPS):
    for s, sty, dy in (("H10", MK_F(cD), -.19), ("Lo10", MK_O(cD), .19)):
        p = D[col][s]; ci_h(axd, p["q1"], p["q3"], i + dy, cD); axd.plot([p["median"]], [i + dy], zorder=3, **sty)
    axd.text(-.05, i, lab, transform=axd.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
axd.set_xlim(0, 90); axd.set_ylim(len(PROPS) - .5, -.5); axd.set_xticks([0, 20, 40, 60, 80]); dot_axis(axd, "SNPs in category (%)", zero=False)
axd.spines["left"].set_visible(True); axd.spines["left"].set_color(MUTED); axd.spines["left"].set_linewidth(.6)
DTOP = DY0 + DH
letter(ov, AX0 - .44, DTOP + .52, "d")
key(ov, fig, DX0 - .02, DTOP + .29, MK_F(cD), "larger-effect half"); key(ov, fig, DX0 - .02, DTOP + .14, MK_O(cD), "smaller-effect half")

check_save(fig, "fig4")

# ------------------------------------------------------------------ 그림에 그린 값
NUM = {"sources": {"a": "e26_tissue_specificity/results/a05_axis3_bench.csv (nu = effects only, T3all; mu = with four activity bins per layer, EAb)",
                   "b": "e26_tissue_specificity/results/a05_axis5.csv (twelve-group model; mu = EAb, mu_L = EAbL; pooled = M, M_L over 11 groups, 246 pairs)",
                   "c": "e25_layer_generality/results/z05_supplementary.csv, set == 'twelve' (delta per group; Delta pooled over 11 groups, 246 pairs)",
                   "d": "e26_tissue_specificity/results/a01_annot_props.csv (sets H10 and Lo10; median and quartiles across the 12 tissue groups, computed here)"},
       "a": {l: {t: dict(name=NAME[t], nu=float(A[l].nu[t]), nu_se=float(A[l].nu_se[t]), mu=float(A[l].mu[t]), mu_se=float(A[l].mu_se[t])) for t in B14} for l in LAYS},
       "a_ivw_mean": IV, "a_labelled": ["LDL cholesterol (CAGE)", "Total cholesterol (CAGE)", "Height and Bone mineral density (DNase)"],
       "a_n_mu_above_half_nu": {l: int((A[l].mu > .5 * A[l].nu).sum()) for l in LAYS},
       "row_order": [RL[g] for g, _ in ROWS], "pairs_per_group": NP, "b": B, "c": C, "d": {lab: D[col] for col, lab in PROPS},
       "colours": {"CAGE": COL["CAGE"], "DNase": COL["DNASE"]}}
save_numbers("fig4", NUM)
print(f"saved {OUT / 'fig4.png'} ({W} x {H:.2f} in)"); print("IVW", IV)
print("pooled b", {k: round(v["est"], 3) for k, v in B["pooled"].items()}, "c", {k: round(v["est"], 3) for k, v in C["pooled"].items()})
print("d", {lab: {s: round(D[col][s]["median"], 1) for s in ("H10", "Lo10")} for col, lab in PROPS})
