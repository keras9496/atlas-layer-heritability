# -*- coding: utf-8 -*-
"""Figure 5 — DNase 효과 주석의 SNP을 그 효과가 상위 5%에 드는 조직 묶음 수로 가른 세 갈래: 1–3개(Sp), 4–7개(Md), 8–12개(Sh).
 a 12개 조직 묶음의 갈래 구성(쌓은 막대)과 갈래별 성질 두 가지(자기 묶음의 예측 DNase 활성 백분위 중앙값, ENCODE 전사인자 결합 자리와 겹치는 비율). 줄을 같이 쓴다.
 b 패널: 농축된 쌍(채운 점)과 농축되지 않은 쌍(빈 점)의 갈래별 τ*(묶음 평균의 평균, 95% CI).
 c 14형질 × 다섯 묶음의 q: 왼쪽 1–3개 갈래, 오른쪽 8–12개 갈래. 같은 색 눈금(−13 ~ +13). 테두리 = 예상 조직 묶음.
 d 예상 묶음 − 나머지 묶음의 q 대비(95% CI): 14형질, 예상 묶음이 myeloid가 아닌 11형질, myeloid인 3형질, 패널에서 예상 묶음을 정한 28개 GWAS.
 자료: e26_tissue_specificity/results/a01_annot_props.csv, a05_axis1_pooled.csv, a05_axis2_matrix.csv, a05_axis2_contrast.csv.
 결과 파일만 읽는다. 새 적합 없음(a의 구성 비율은 a01_annot_props.csv의 n을 나눈 것이다).
실행: python figures/fig5.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/fig5.png, fig5.pdf, numbers_fig5.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from panels import *
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize

PR = pd.read_csv(E26 / "a01_annot_props.csv"); P1 = pd.read_csv(E26 / "a05_axis1_pooled.csv"); MX = pd.read_csv(E26 / "a05_axis2_matrix.csv"); CT = pd.read_csv(E26 / "a05_axis2_contrast.csv")
# 가운데 갈래의 밝은 회색을 더 어둡게 하면 색각 이상(적록)에서 청록과 구별되지 않는다(ΔE 1.6–6.9).
# 그래서 점에 가는 진회색 테두리를 두르고, 범위선을 더 옅게 그린다(점이 선에 묻히지 않게).
MD_EDGE = "#8c8680"; RANGE = "#e6e6e6"
def MKC(c, ms=3.8): return dict(MK_F(CLS[c], ms=ms - (.9 if c == "Md" else 0)), **(dict(mec=MD_EDGE, mew=.6) if c == "Md" else {}))      # 갈래의 채운 기호(테두리를 두른 만큼 작게 그려 보이는 크기를 맞춘다)
def EDGE(c): return MD_EDGE if c == "Md" else CLS[c]                                                         # 구간선·빈 기호의 색
CL = ["Sp", "Md", "Sh"]; CLAB = {"Sp": "1–3 groups", "Md": "4–7 groups", "Sh": "8–12 groups"}; CTICK = {"Sp": "1–3", "Md": "4–7", "Sh": "8–12"}

# ------------------------------------------------------------------ 자료
PA = {}
for g in LIN12:
    r = {c: one(PR, group=g, set=c) for c in CL}; tot = sum(int(r[c].n) for c in CL)
    PA[g] = {c: dict(n=int(r[c].n), share=100 * int(r[c].n) / tot, activity=float(r[c].Ra_DNASE_median), tfbs=100 * float(r[c].TFBS_ENCODE)) for c in CL}
MED = {k: {c: float(np.median([PA[g][c][k] for g in LIN12])) for c in CL} for k in ("share", "activity", "tfbs")}
assert [round(MED["activity"][c], 2) for c in CL] == [0.82, 0.77, 0.69] and [round(MED["tfbs"][c], 1) for c in CL] == [23.4, 27.2, 30.1], MED
assert round(PA["myeloid"]["Sp"]["share"], 1) == 59.2 and round(min(PA[g]["Sh"]["share"] for g in LIN12 if g != "myeloid"), 1) == 41.7
def p1(s, c): r = one(P1[(P1.measure == "tau") & (P1.stat == "M")], set=s, cls=c); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), n_groups=int(r.n_groups), n_pairs=int(r.n_pairs))
PB = {s: {c: p1(s, c) for c in CL} for s in ("enriched", "non-enriched")}
assert [round(PB[s][c]["est"], 2) for s in PB for c in CL] == [0.17, 0.16, 0.43, -0.22, -0.06, 0.33]
Q = {c: MX.pivot(index="trait", columns="group", values=f"q_{c}").loc[B14, G5] for c in ("Sp", "Sh")}
OWN = MX[MX.own.astype(bool)].set_index("trait").group.loc[B14]; assert list(OWN) == [g for g, k in B14_GROUPS for _ in range(k)]
VM = 13.0; assert max(abs(Q[c].to_numpy()).max() for c in Q) < VM
def ct(contrast, quantity, trait): r = one(CT, contrast=contrast, quantity=quantity, trait=trait); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), n_positive=int(r.n_positive), n=int(r.n))
C1, C2 = "own − mean of other four", "concordant − other groups (panel)"
BLOCKS = [("14 traits", C1, "mean: 14 traits"), ("11 non-myeloid traits", C1, "mean: 11 non-myeloid traits"), ("3 myeloid traits", C1, "mean: 3 myeloid traits"), ("28 panel GWAS", C2, "mean: all classified")]
PD_ = {lab: {c: ct(con, f"q_{c}", tr) for c in ("Sp", "Sh")} for lab, con, tr in BLOCKS}
assert [round(PD_[lab][c]["est"], 2) for lab, _, _ in BLOCKS for c in ("Sp", "Sh")] == [7.07, 0.41, 8.86, 1.42, 0.54, -3.30, 3.89, 0.16]

# ------------------------------------------------------------------ 배치 (인치)
PA_PITCH, PC_PITCH = .19, .18
ROW12 = G11 + ["neural_cells"]                               # 그림 4b·c와 같은 줄 순서
CY0 = .98; CH = 14 * PC_PITCH; CTOP = CY0 + CH
AY0 = CTOP + 1.02; AH = 12 * PA_PITCH; ATOP = AY0 + AH
H = ATOP + .50
fig, ov = new_fig(H)

# ---- a
LX = 1.42                                                   # 줄 이름의 오른쪽 끝
BX0, BW = 1.48, 1.58; SX0, SW, SG = BX0 + BW + .30, .90, .22
axa = add_ax(fig, H, BX0, AY0, BW, AH)
for i, g in enumerate(ROW12):
    left = 0.0
    for c in CL:
        w = PA[g][c]["share"]; axa.barh(i, w, left=left, height=.64, color=CLS[c], ec="white", lw=.8, zorder=2); left += w
    axa.text(-.03, i, LN[g], transform=axa.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
axa.set_xlim(0, 100); axa.set_ylim(11.5, -.5); axa.set_xticks([0, 25, 50, 75, 100]); dot_axis(axa, "Share of effect SNPs (%)", zero=False)
def strip(x0, key_, xlim, ticks, xlabel):
    ax = add_ax(fig, H, x0, AY0, SW, AH)
    for i, g in enumerate(ROW12):
        v = [PA[g][c][key_] for c in CL]; ax.plot([min(v), max(v)], [i, i], color=RANGE, lw=.9, zorder=1, solid_capstyle="butt")
        for c in CL: ax.plot([PA[g][c][key_]], [i], zorder=3, **MKC(c, ms=3.6))
    ax.set_xlim(*xlim); ax.set_ylim(11.5, -.5); ax.set_xticks(ticks); ax.set_xticklabels([f"{v:g}" for v in ticks]); dot_axis(ax, xlabel, zero=False)
    ax.spines["left"].set_visible(True); ax.spines["left"].set_color(GRID); ax.spines["left"].set_linewidth(.6)
    return ax
strip(SX0, "activity", (0, 1.0), [0, .5, 1], "Predicted activity\n(median percentile)")
strip(SX0 + SW + SG, "tfbs", (0, 60), [0, 20, 40, 60], "SNPs in TF binding\nsites (%)")
letter(ov, .06, H - .04, "a")
yk = ATOP + .18
t_ = ov.text(BX0, yk, "Top-5% DNase effect in", fontsize=FSS, color=MUTED, ha="left", va="center")
fig.canvas.draw(); x = BX0 + t_.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + .10
for c in CL: x = key(ov, fig, x, yk, dict(marker="s", ms=4.4, mfc=CLS[c], mec="white", mew=.5, ls="none"), CLAB[c])

# ---- b
B0 = 6.02; BWb = 1.10
axb = add_ax(fig, H, B0, AY0, BWb, AH)
axb.axhline(0, color=MUTED, lw=.6, zorder=1)
for j, c in enumerate(CL):
    for s, sty, dx in (("enriched", MKC(c), -.15), ("non-enriched", MK_O(EDGE(c)), .15)):
        p = PB[s][c]; ci_v(axb, j + dx, p["lo"], p["hi"], EDGE(c)); axb.plot([j + dx], [p["est"]], zorder=3, **sty)
axb.set_xlim(-.6, 2.6); axb.set_ylim(-.42, .70); axb.set_xticks([0, 1, 2]); axb.set_xticklabels([CTICK[c] for c in CL]); axb.set_yticks([-.4, -.2, 0, .2, .4, .6])
dot_axis(axb, zero=False, left=True)
axb.set_xlabel("Tissue groups sharing\nthe effect SNP", fontsize=FS, color=INK, labelpad=2); axb.set_ylabel(TAU + " (95% CI)", fontsize=FS, color=INK, labelpad=1, math_fontfamily="stixsans")
letter(ov, B0 - .50, H - .04, "b")
key(ov, fig, B0 - .02, ATOP + .33, MK_F(INK), "enriched pairs"); key(ov, fig, B0 - .02, ATOP + .18, MK_O(INK), "non-enriched pairs")

# ---- c
CW = 5 * .30; M0, M1 = 1.48, 1.48 + CW + .18
NORM = Normalize(-VM, VM)
edges = np.cumsum([k for _, k in B14_GROUPS])[:-1] - .5
for x0, c, title in ((M0, "Sp", "Effect SNPs in 1–3 groups"), (M1, "Sh", "Effect SNPs in 8–12 groups")):
    ax = add_ax(fig, H, x0, CY0, CW, CH)
    ax.imshow(Q[c].to_numpy(), cmap=TAUMAP, norm=NORM, aspect="auto", extent=(-.5, 4.5, 13.5, -.5), interpolation="nearest")
    for x in np.arange(.5, 4.5): ax.axvline(x, color="white", lw=.7)
    for y in np.arange(.5, 13.5): ax.axhline(y, color="white", lw=.7)
    for y in edges: ax.axhline(y, color="white", lw=2.4)
    for i, t in enumerate(B14): ax.add_patch(Rectangle((G5.index(OWN[t]) - .5 + .04, i - .5 + .06), .92, .88, fc="none", ec=INK, lw=.9, zorder=4))
    ax.set_xlim(-.5, 4.5); ax.set_ylim(13.5, -.5)
    ax.set_xticks(range(5)); ax.set_xticklabels([LN[g] for g in G5], rotation=40, ha="right", rotation_mode="anchor", fontsize=FS, color=INK)
    ax.set_yticks([]); ax.tick_params(length=0, pad=3); [sp.set_visible(False) for sp in ax.spines.values()]
    if c == "Sp":
        for i, t in enumerate(B14): ax.text(-.03, i, NAME[t], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
    ov.text(x0, CTOP + .07, title, fontsize=FS, color=INK, ha="left", va="bottom")
CBX, CBW, CBH = M1 + CW + .14, .085, 1.45
cb = add_ax(fig, H, CBX, CTOP - CBH, CBW, CBH)
cb.imshow(TAUMAP(NORM(np.linspace(-VM, VM, 512)))[::-1, None, :3], aspect="auto", extent=(0, 1, -VM, VM))
cb.set_xticks([]); cb.yaxis.tick_right(); cb.set_yticks([-10, -5, 0, 5, 10]); cb.set_ylim(-VM, VM)
cb.set_yticklabels([(f"{v:+d}".replace("-", "−") if v else "0") for v in (-10, -5, 0, 5, 10)], fontsize=FS, color=INK)
cb.tick_params(axis="y", length=2, width=.5, color=MUTED, pad=2); [sp.set_visible(False) for sp in cb.spines.values()]
ov.text(CBX + CBW / 2, CTOP + .07, "$q$", fontsize=FS, color=INK, ha="center", va="bottom", math_fontfamily="stixsans")
letter(ov, .06, CTOP + .42, "c")

# ---- d
D0, DWd = 5.52, 1.60
axd = add_ax(fig, H, D0, CY0, DWd, CH)
DXL = (-11.0, 13.5); yy = 0.0; YT = []
for lab, _, _ in BLOCKS:
    axd.text(DXL[0] + .3, yy, lab, fontsize=FS, color=INK, ha="left", va="center"); YT.append(yy)
    for k, c in enumerate(("Sp", "Sh")):
        p = PD_[lab][c]; y = yy + .95 + k * .85; assert DXL[0] < p["lo"] and p["hi"] < DXL[1], (lab, c)
        ci_h(axd, p["lo"], p["hi"], y, CLS[c]); axd.plot([p["est"]], [y], zorder=3, **MK_F(CLS[c]))
    axd.plot([0, 0], [yy + .50, yy + 2.25], color=MUTED, lw=.6, zorder=1, solid_capstyle="butt")
    yy += 3.25
axd.set_xlim(*DXL); axd.set_ylim(yy - .55, -.6); axd.set_xticks([-10, -5, 0, 5, 10]); dot_axis(axd, "Expected − other tissue groups ($q$)", zero=False)
letter(ov, D0 - .12, CTOP + .42, "d")
x = D0 - .02
for c in ("Sp", "Sh"): x = key(ov, fig, x, CTOP + .14, MK_F(CLS[c]), CLAB[c])

check_save(fig, "fig5")

# ------------------------------------------------------------------ 그림에 그린 값
npos = {c: int((Q[c].to_numpy() > 0).sum()) for c in Q}
NUM = {"sources": {"a": "e26_tissue_specificity/results/a01_annot_props.csv (sets Sp, Md, Sh: n, Ra_DNASE_median, TFBS_ENCODE; shares = n / sum of the three n)",
                   "b": "e26_tissue_specificity/results/a05_axis1_pooled.csv (measure tau; sets enriched and non-enriched; stat M)",
                   "c": "e26_tissue_specificity/results/a05_axis2_matrix.csv (q_Sp, q_Sh; own = expected tissue group)",
                   "d": "e26_tissue_specificity/results/a05_axis2_contrast.csv ('own − mean of other four' for the 14 traits; 'concordant − other groups (panel)', mean: all classified)"},
       "classes": {"Sp": "top-5% DNase effect in 1–3 of the 12 tissue groups", "Md": "in 4–7", "Sh": "in 8–12"}, "colours": CLS, "intermediate_marker_edge": MD_EDGE, "range_line": RANGE,
       "a_myeloid_activity": {c: PA["myeloid"][c]["activity"] for c in CL},
       "a_row_order": [LN[g] for g in ROW12], "a": {LN[g]: PA[g] for g in ROW12}, "a_median_of_12_groups": MED, "b": PB,
       "c": {c: {NAME[t]: {LN[g]: float(Q[c].loc[t, g]) for g in G5} for t in B14} for c in Q}, "c_expected": {NAME[t]: LN[OWN[t]] for t in B14},
       "c_colour_range": [-VM, VM], "c_value_range": [float(min(Q[c].to_numpy().min() for c in Q)), float(max(Q[c].to_numpy().max() for c in Q))], "c_n_positive_of_70": npos,
       "c_expected_cells": {c: {NAME[t]: float(Q[c].loc[t, OWN[t]]) for t in B14} for c in Q}, "d": PD_}
save_numbers("fig5", NUM)
print(f"saved {OUT / 'fig5.png'} ({W} x {H:.2f} in)"); print("medians", MED); print("positive cells", npos)
