# -*- coding: utf-8 -*-
"""Supplementary Figure S4 — 14형질의 예상 조직 묶음에서 세 층위를 함께 적합한 값.
 a 형질마다 예상 조직 묶음에서 세 층위(CAGE, DNase, H3K27ac)를 함께 적합한 τ* ± 95% CI. 층위당 세 단위, 재추출 20회 평균(w04_layers.csv).
 b 형질마다 CAGE − DNase 대비 ± 95% CI: 채운 점 = 층위당 세 단위(a와 같은 적합), 빈 점 = 세포형을 맞춘 층위(w04_controls.csv, model == matched).
 c 같은 대비를 TSS에서 1 kb 밖의 SNP(채운 점, model == distal)와 1 kb 안의 SNP(빈 점, model == proximal)에서.
   b와 c는 줄(형질)과 가로 눈금이 같다. 옅은 띠 = 같은 조직 묶음의 형질(하나 걸러). 같은 적합의 CAGE–DNase 균형은 그림 3b에 있다.
 자료: e22_benchmark14/results/w04_layers.csv, w04_controls.csv. 결과 파일만 읽는다. 새 적합 없음.
실행: python figures/figS4.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/figS4.png, figS4.pdf, numbers_figS4.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from panels import *
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

LY = pd.read_csv(E22 / "w04_layers.csv").set_index("trait"); assert set(LY.index) == set(B14) and LY.index.is_unique
CT = pd.read_csv(E22 / "w04_controls.csv"); assert len(CT) == 42 and set(CT.model) == {"matched", "distal", "proximal"} and CT.groupby(["trait", "model"]).size().max() == 1
CTL = {m: CT[CT.model == m].set_index("trait").loc[B14] for m in ("matched", "distal", "proximal")}
n = len(B14); LAY = ["CAGE", "DNASE", "H3K27ac"]; KEY = {"CAGE": "cage", "DNASE": "dnase", "H3K27ac": "h3k27ac"}; SHORT = {"CAGE": "CAGE", "DNASE": "DNase", "H3K27ac": "H3K27ac"}
for t in B14:
    r = LY.loc[t]; assert abs(r.c1 - (r.cage - r.dnase)) < 1e-9 and [m for m in LAY if r[KEY[m]] == max(r.cage, r.dnase, r.h3k27ac)][0] == r.top, t
def chk(x, target, nd=2): assert abs(float(x) - target) <= .5 * 10 ** -nd + 1e-9, (x, target)
h, b_ = LY.loc["N_HEIGHT"], LY.loc["BMD"]                                                          # w04_summary.txt에 적힌 값과 대조
chk(h.cage, .88); chk(h.dnase, 1.48); chk(h.c1, -.61); chk(h.c1_se, .38); chk(b_.c1, -1.21); chk(b_.c1_se, .45); chk(LY.c1["N_AD"], 3.76); chk(LY.c1_se["N_AD"], 1.37)
chk(CTL["matched"].c1["N_HEIGHT"], -1.03); chk(CTL["matched"].c1["BMD"], -2.23); chk(CTL["distal"].c1["N_HEIGHT"], -1.47); chk(CTL["proximal"].c1["N_HEIGHT"], -.37)
assert [t for t in B14 if LY.top[t] == "DNASE"] == ["N_HEIGHT", "BMD"] and all(LY.top[t] == "CAGE" for t in B14 if t not in ("N_HEIGHT", "BMD"))
SAME = {m: int(sum((CTL[m].c1[t] > 0) == (LY.c1[t] > 0) for t in B14)) for m in CTL}; assert SAME == {"matched": 14, "distal": 14, "proximal": 12}
assert [g for g, k in B14_GROUPS for _ in range(k)] == LY.loc[B14, "group"].tolist()
groups = []; i0 = 0
for g, k in B14_GROUPS: groups.append((g, i0, i0 + k - 1)); i0 += k

# ------------------------------------------------------------------ 배치 (인치): 위 a, 아래 b와 c
A_TOP, A_H, A_BELOW = .30, 1.85, .80               # a 위(패널 글자·범례), 축 높이, 축 아래(기울인 눈금 글자, 묶음 괄호와 이름)
ROWH, C_TOP, C_BELOW = .17, .40, .42               # 아래 블록: 줄 높이, 축 위(패널 글자·풀이), 축 아래(눈금·축 이름)
HBOT = C_TOP + n * ROWH + C_BELOW; H = HBOT + A_TOP + A_H + A_BELOW
fig, ov = new_fig(H); RD = fig.canvas.get_renderer()
def clean(a): a.spines[["top", "right"]].set_visible(False); a.tick_params(length=2.5, color=MUTED, width=.6, labelsize=FSS, labelcolor=INK, pad=2)
def frame(a):
    for s_ in ("left", "bottom"): a.spines[s_].set_color(MUTED); a.spines[s_].set_linewidth(.6)

# ---- a: 세 층위의 τ*
X0, X1 = .44, W - .12
aA = add_ax(fig, H, X0, HBOT + A_BELOW, X1 - X0, A_H)
xs = np.arange(n); off = {"CAGE": -.26, "DNASE": 0, "H3K27ac": .26}
for m_ in LAY:
    aA.errorbar(xs + off[m_], LY.loc[B14, KEY[m_]], yerr=Z * LY.loc[B14, KEY[m_] + "_se"], fmt="o", ms=3.3, color=COL[m_], mec="white", mew=.45, ecolor=COL[m_], elinewidth=.85, capsize=0, zorder=3)
aA.axhline(0, color=MUTED, lw=.6, zorder=1)
for g, a0, a1 in groups[1:]: aA.axvline(a0 - .5, color=GRID, lw=.6, zorder=0)
aA.set_xlim(-.6, n - .4); aA.set_xticks(xs); aA.set_xticklabels([ABB[bare(t)] for t in B14], fontsize=FSS, rotation=40, ha="right", rotation_mode="anchor")
_lo = min((LY.loc[B14, KEY[m_]] - Z * LY.loc[B14, KEY[m_] + "_se"]).min() for m_ in LAY); _hi = max((LY.loc[B14, KEY[m_]] + Z * LY.loc[B14, KEY[m_] + "_se"]).max() for m_ in LAY)
YLIM_A = (-2.3, 6.0); aA.set_ylim(*YLIM_A); aA.set_yticks([-2, 0, 2, 4, 6]); assert YLIM_A[0] < _lo and _hi < YLIM_A[1], (_lo, _hi)      # 모든 95% CI가 축 안
tr = aA.get_xaxis_transform(); BY = -.43 / A_H                                                  # 묶음 괄호: 축 아래 0.43 in (기울인 눈금 글자 밑)
for g, a0, a1 in groups:                                                                        # 이름은 괄호의 왼쪽 끝에 맞춘다
    aA.plot([a0 - .42, a1 + .42], [BY, BY], color=MUTED, lw=.6, transform=tr, clip_on=False)
    aA.text(a0 - .42, BY - .045 / A_H, LN[g], ha="left", va="top", fontsize=FSS, color=MUTED, transform=tr)
aA.text(-.66, BY - .045 / A_H, "tissue\ngroup:", ha="right", va="top", fontsize=FSS, color=MUTED, transform=tr, linespacing=1.15)
aA.set_ylabel(TAU + " (± 95% CI)", fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans"); clean(aA); frame(aA); aA.tick_params(axis="x", length=0, pad=2)
hs = [Line2D([], [], marker="o", ms=3.3, color=COL[m_], mec="white", mew=.45, ls="none") for m_ in LAY]
aA.legend(hs, [SHORT[m_] for m_ in LAY], loc="lower right", bbox_to_anchor=(1, 1.02), ncol=3, frameon=False, fontsize=FSS, handlelength=.9, handletextpad=.3, columnspacing=1.2, borderaxespad=0, borderpad=0, labelcolor=INK)

# ---- b, c: CAGE − DNase 대비 (줄 = 형질, a와 같은 순서로 위에서 아래)
CX0, CW, CGAP = 1.40, 2.66, .34; DX0 = CX0 + CW + CGAP; assert DX0 + CW < W - .08; CY0 = C_BELOW
PAN = {"b": dict(x0=CX0, sets=[("three units", LY.loc[B14], True, "Three units per layer"), ("matched", CTL["matched"], False, "Cell-type-matched")]),
       "c": dict(x0=DX0, sets=[("distal", CTL["distal"], True, "> 1 kb from TSS"), ("proximal", CTL["proximal"], False, "≤ 1 kb from TSS")])}
allv = [(float(df.c1[t] - Z * df.c1_se[t]), float(df.c1[t] + Z * df.c1_se[t])) for p in PAN.values() for _, df, _, _ in p["sets"] for t in B14]
XLIM_C = (-4.0, 7.4); assert XLIM_C[0] < min(a for a, _ in allv) and max(b for _, b in allv) < XLIM_C[1]
DY = .20                                           # 한 줄 안에서 두 표지의 세로 간격의 절반(줄 단위)
FILLc = dict(marker="o", ms=3.9, mfc=INK, mec="white", mew=.5, ls="none"); OPENc = dict(marker="o", ms=3.1, mfc="white", mec=INK, mew=.8, ls="none")
CAX = {}
for name, p in PAN.items():
    a = add_ax(fig, H, p["x0"], CY0, CW, n * ROWH); CAX[name] = a
    for k, (g, a0, a1) in enumerate(groups):                                                   # 조직 묶음 하나 걸러 옅은 띠
        if k % 2 == 0: a.add_patch(Rectangle((XLIM_C[0], a0 - .5), XLIM_C[1] - XLIM_C[0], a1 - a0 + 1, fc=BAND, ec="none", zorder=0))
    a.axvline(0, color=MUTED, lw=.6, zorder=1)
    for (key_, df, filled, lab), sgn in zip(p["sets"], (-1, 1)):
        for i, t in enumerate(B14):
            v, se = float(df.c1[t]), float(df.c1_se[t]); yy = i + sgn * DY
            a.plot([v - Z * se, v + Z * se], [yy, yy], color=INK, lw=.85, zorder=2, solid_capstyle="butt"); a.plot([v], [yy], zorder=3, **(FILLc if filled else OPENc))
    a.set_xlim(*XLIM_C); a.set_ylim(n - .5, -.5); a.set_xticks([-4, -2, 0, 2, 4, 6]); a.set_xticklabels(["−4", "−2", "0", "+2", "+4", "+6"]); a.set_yticks([])
    clean(a); frame(a); a.spines["left"].set_visible(False)
    a.set_xlabel("CAGE − DNase (" + TAU + ")", fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans")
    kx = p["x0"] + .04; ky = CY0 + n * ROWH + .12                                                # 풀이: 축 위 한 줄
    for (key_, df, filled, lab) in p["sets"]:
        ov.plot([kx + .03], [ky], clip_on=False, zorder=3, **(FILLc if filled else OPENc)); tx = ov.text(kx + .11, ky, lab, fontsize=FSS, color=INK, ha="left", va="center")
        kx += .11 + tx.get_window_extent(RD).width / fig.dpi + .22
for i, t in enumerate(B14): ov.text(CX0 - .08, CY0 + (n - i - .5) * ROWH, NAME[t], fontsize=FS, color=INK, ha="right", va="center")
def marker_overlaps():
    """한 줄의 두 표지가 서로 겹치는지(가운데 사이 거리 < 지름)."""
    out = []
    for name, p in PAN.items():
        for i, t in enumerate(B14):
            (x0_, y0_), (x1_, y1_) = [CAX[name].transData.transform((float(df.c1[t]), i + sg * DY)) for (_, df, _, _), sg in zip(p["sets"], (-1, 1))]
            if math.hypot(x0_ - x1_, y0_ - y1_) * 72 / fig.dpi < FILLc["ms"] + .2: out.append((name, t))
    return out
fig.canvas.draw(); assert not marker_overlaps(), marker_overlaps()
letter(ov, .02, H - .05, "a"); letter(ov, .02, HBOT - .03, "b"); letter(ov, DX0 - .22, HBOT - .03, "c")
check_save(fig, "figS4")

# ------------------------------------------------------------------ 그림에 그린 값
NUM = {"sources": {"a": "e22_benchmark14/results/w04_layers.csv (three layers fitted jointly in the expected tissue group; at most three units per layer, 20 resamples averaged)",
                   "b_c": "e22_benchmark14/results/w04_controls.csv (model = matched | distal | proximal); filled circles of b = w04_layers.csv (same fits as a)"},
       "order": [NAME[t] for t in B14], "bands": [dict(tissue_group=LN[g], traits=[NAME[t] for t in B14[a0:a1 + 1]], shaded=(k % 2 == 0)) for k, (g, a0, a1) in enumerate(groups)],
       "a": {NAME[t]: {m_: dict(tau=float(LY.loc[t, KEY[m_]]), se=float(LY.loc[t, KEY[m_] + "_se"])) for m_ in LAY} | {"tissue_group": LN[LY.group[t]], "largest_tau_layer": LY.top[t]} for t in B14},
       "b": {NAME[t]: {"three_units": dict(c1=float(LY.c1[t]), se=float(LY.c1_se[t])), "cell_type_matched": dict(c1=float(CTL["matched"].c1[t]), se=float(CTL["matched"].c1_se[t]))} for t in B14},
       "c": {NAME[t]: {"distal_gt_1kb_from_TSS": dict(c1=float(CTL["distal"].c1[t]), se=float(CTL["distal"].c1_se[t])), "proximal_le_1kb_from_TSS": dict(c1=float(CTL["proximal"].c1[t]), se=float(CTL["proximal"].c1_se[t]))} for t in B14},
       "b_c_xlim": list(XLIM_C), "b_c_same_sign_as_three_units_of_14": SAME, "figure_size_in": [W, H]}
save_numbers("figS4", NUM)
print(f"saved {OUT / 'figS4.png'} ({W} x {H:.2f} in)")
