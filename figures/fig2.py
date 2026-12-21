# -*- coding: utf-8 -*-
"""Figure 2 — 조직 묶음 × 조절 층위 지도와 신호의 유형 (벤치마크 14형질 + 106개 GWAS).
 a 대표 형질 다섯의 띠(조현병, AD, 단핵구 수, LDL, 키). 띠 안에서 열 = 조직 묶음 12개(그림 1b와 같은 순서), 줄 = 조절 층위 6개.
   칸 색 = τ*(주석 하나를 baselineLD v2.2와 함께 넣은 모형), 점 = FDR < 0.05(14형질 × 72주석 = 1,008칸에 걸친 BH). 왼쪽 끝의 세로 글자와 선 = 유형.
   자료: e22_benchmark14/results/w04_map72.csv, 유형은 w04_types.csv와 대조한다.
 b 유형 지도: 가로 = 유의한 주석이 있는 조직 묶음의 수 T, 세로 = 조직 묶음 하나에 유의한 층위의 평균 수 L = K / T. 원 = 106개 GWAS(e21_panel_single_layer_map/results/v02_gwas106.csv; 7,632칸에 걸친 FDR),
   넓이 ∝ 그 자리의 GWAS 수. 유의한 주석이 없는 GWAS 14개는 그리지 않는다. 마름모 = 패널 a의 다섯 형질의 자리(벤치마크 GWAS, 1,008칸 FDR). 키의 자리(6, 3.0)에는 106개 GWAS의 원이 없어 마름모로만 보인다.
   마름모 없는 이름 = 조직·층위 모두 넓은 유형의 보기 넷. 점선 = 유형의 경계. 가로 점선은 L = 3 바로 아래(2.95)에 그린다: L = 3인 GWAS는 위쪽 유형이고, 그 아래 가장 큰 값은 2.91이다.
 c 형질 범주별 유형의 구성(106개 GWAS). 막대 안의 숫자 = GWAS 수. 범주 = v02_gwas106.csv의 group, 범주의 이름은 figures/panel_names.json.
 유형의 색은 층위 색(파랑·주황·초록)과 열지도 색(올리브·남색)에 없는 계열이다: focal 회색, layer-spanning 황토, tissue-spanning 자홍, 둘 다 넓은 유형 보라.
 그림 안에는 결과와 이름표만 둔다(읽는 법·기준은 그림 설명). 기존 결과 파일만 읽는다. 새 통계 없음.
실행: python figures/fig2.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/fig2.png, fig2.pdf, numbers_fig2.json
"""
import sys, json
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import numpy as np, pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches
from matplotlib.colors import TwoSlopeNorm, to_hex
from matplotlib.lines import Line2D
import common as c
from common import INK, MUTED, LIN12, LN, COL
from taumap import TAUMAP, wcag

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK, "axes.edgecolor": INK,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.bfit": "Arial:italic:bold",
                     "pdf.fonttype": 42, "axes.unicode_minus": True})
OUT = HERE / "out"; OUT.mkdir(parents=True, exist_ok=True)
FS, FSS, FS_LET = 7.0, 6.5, 9
ORD = ["EA", "N_SCZ", "N_BIP", "NEURO", "N_BMI", "N_AD", "MONO", "NEUT", "IBD", "RA", "N_LDL", "TC", "N_HEIGHT", "BMD"]      # 벤치마크 14형질
TN = {"EA": "Educational attainment", "N_SCZ": "Schizophrenia", "N_BIP": "Bipolar disorder", "NEURO": "Neuroticism", "N_BMI": "BMI", "N_AD": "Alzheimer's disease", "MONO": "Monocyte count",
      "NEUT": "Neutrophil count", "IBD": "IBD", "RA": "Rheumatoid arthritis", "N_LDL": "LDL cholesterol", "TC": "Total cholesterol", "N_HEIGHT": "Height", "BMD": "Bone mineral density"}
EX = ["N_SCZ", "N_AD", "MONO", "N_LDL", "N_HEIGHT"]              # 대표 형질 (벤치마크 GWAS)
MODS6 = ["CAGE", "DNASE", "H3K27ac", "H3K4me1", "H3K4me3", "RNA"]
LAB6 = {"CAGE": "CAGE", "DNASE": "DNase", "H3K27ac": "H3K27ac", "H3K4me1": "H3K4me1", "H3K4me3": "H3K4me3", "RNA": "RNA-seq"}
T_CUT, L_CUT = 3, 3.0                                             # e21_panel_single_layer_map v02_types.py와 같은 기준
# 유형의 색 (머리말 참고): 층위 색(CAGE 파랑, DNase 주황, H3K27ac 초록)과 열지도 색(올리브, 남색)에 없는 계열
TYPE_COL = {"focal": "#555555", "layer-spanning": "#C4A000", "tissue-spanning": "#D1478F", "tissue- and layer-spanning": "#6A2C91"}
RESERVED = {"CAGE": COL["CAGE"], "DNase": COL["DNASE"], "H3K27ac": COL["H3K27ac"], "tau* > 0 pole": "#757b10", "tau* < 0 pole": "#797ec7"}
TYPE_EN = {"focal": "Focal", "layer-spanning": "Layer-spanning", "tissue-spanning": "Tissue-spanning", "tissue- and layer-spanning": "Tissue- and layer-spanning"}

# ------------------------------------------------------------------ 자료
W4 = c.R / "e22_benchmark14" / "results"
D1 = pd.read_csv(W4 / "w04_map72.csv")
assert len(D1) == 1008 and D1.groupby(["trait", "group", "layer"]).size().max() == 1
assert set(D1.group) == set(LIN12) and set(D1.layer) == set(MODS6) and set(D1.trait) == set(ORD)
N_SIG = int((D1.q < .05).sum()); assert N_SIG == 107, N_SIG                                                # w04_summary.txt: 유의 107칸
N_RNA = int(((D1.q < .05) & (D1.layer == "RNA")).sum()); assert N_RNA == 2
def grid(t, col):
    return D1[D1.trait == t].pivot(index="layer", columns="group", values=col).reindex(index=MODS6, columns=LIN12)
TAUS = {t: grid(t, "tau") for t in EX}; QS = {t: grid(t, "q") for t in EX}
assert all(g.shape == (6, 12) and not g.isna().any().any() for g in TAUS.values())
VMIN, VMAX = -2.5, 4.5
assert all(VMIN <= g.values.min() and g.values.max() <= VMAX for g in TAUS.values()), {t: (g.values.min(), g.values.max()) for t, g in TAUS.items()}
NORM = TwoSlopeNorm(vmin=VMIN, vcenter=0, vmax=VMAX)
def typ(K, T, L):
    if K == 0: return "none"
    return ("tissue- and layer-spanning" if L >= L_CUT else "tissue-spanning") if T >= T_CUT else ("layer-spanning" if L >= L_CUT else "focal")
IDX = {}
for t in ORD:
    d = D1[(D1.trait == t) & (D1.q < .05)]; K = len(d); T = d.group.nunique(); L = K / T if T else float("nan"); IDX[t] = dict(K=K, T=T, L=L, type=typ(K, T, L))
V3 = pd.read_csv(W4 / "w04_types.csv", index_col=0)                                                        # w04_bench.py의 표와 대조
assert all(IDX[t]["K"] == V3.K[t] and IDX[t]["T"] == V3["T"][t] and IDX[t]["type"] == V3.type[t] for t in ORD)
TYPE_OF = {t: IDX[t]["type"] for t in EX}
assert [TYPE_OF[t] for t in EX] == ["focal", "focal", "layer-spanning", "tissue-spanning", "tissue- and layer-spanning"]
assert (IDX["N_SCZ"]["T"], IDX["N_SCZ"]["L"]) == (IDX["N_AD"]["T"], IDX["N_AD"]["L"]) == (2, 2.5) and (IDX["N_HEIGHT"]["T"], IDX["N_HEIGHT"]["L"]) == (6, 3.0)
NTYPE14 = {ty: sum(IDX[t]["type"] == ty for t in ORD) for ty in list(TYPE_COL) + ["none"]}
assert NTYPE14 == {"focal": 7, "layer-spanning": 2, "tissue-spanning": 3, "tissue- and layer-spanning": 2, "none": 0}

# ------------------------------------------------------------------ 배치 (인치)
W = 7.2
HX0, HW = 2.08, 4.40                                              # 그림 1b의 히트맵 왼쪽 끝과 폭
RH, GAPB = 0.105, 0.11
BAND = 6 * RH
BH_, BGAP = 2.30, 0.26                                            # 패널 b의 축 높이, a의 열 이름과 b 사이
MB = 0.80                                                         # b 아래(축 이름)
YB = MB + BH_ + BGAP + 0.98                                       # a의 마지막 띠 아래 끝(돌린 열 이름 0.98)
MT = 0.22
H = YB + len(EX) * BAND + (len(EX) - 1) * GAPB + MT
fig = plt.figure(figsize=(W, H))
def axin(l, b, w, h): return fig.add_axes([l / W, b / H, w / W, h / H])
ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.axis("off"); ov.set_zorder(5)
n_dots = 0; DOTS = {}; Y0 = {}
for k, t in enumerate(EX):
    y0 = YB + (len(EX) - 1 - k) * (BAND + GAPB); Y0[t] = y0
    ax = axin(HX0, y0, HW, BAND)
    ax.imshow(TAUS[t].values, cmap=TAUMAP, norm=NORM, aspect="auto", extent=(-.5, 11.5, 5.5, -.5), interpolation="nearest")
    for x in np.arange(.5, 11.5): ax.axvline(x, color="white", lw=.7)
    for y in np.arange(.5, 5.5): ax.axhline(y, color="white", lw=.45)
    ii, jj = np.where(QS[t].values < .05); n_dots += len(ii)
    DOTS[t] = [f"{LIN12[j]}|{MODS6[i]}" for i, j in zip(ii, jj)]; assert len(ii) == IDX[t]["K"]
    assert all(wcag(INK, TAUMAP(NORM(TAUS[t].values[i, j]))) >= 3.0 for i, j in zip(ii, jj))
    ax.plot(jj, ii, ls="none", marker="o", ms=2.8, mfc=INK, mec="white", mew=.5, zorder=4)
    ax.set_xlim(-.5, 11.5); ax.set_ylim(5.5, -.5)
    ax.set_yticks(range(6)); ax.set_yticklabels([LAB6[m] for m in MODS6], fontsize=FSS, color=MUTED)
    ax.tick_params(length=0, pad=3); [sp.set_visible(False) for sp in ax.spines.values()]
    if k == len(EX) - 1:
        ax.set_xticks(range(12)); ax.set_xticklabels([LN[l] for l in LIN12], rotation=40, ha="right", rotation_mode="anchor", fontsize=FS, color=INK)
    else: ax.set_xticks([])
    ov.text(HX0 - .62, y0 + BAND / 2, TN[t].replace("Alzheimer's disease", "Alzheimer's\ndisease").replace("LDL cholesterol", "LDL\ncholesterol").replace("Monocyte count", "Monocyte\ncount"),
            fontsize=FS, color=INK, ha="right", va="center", linespacing=1.1)
# 유형 이름(세로)과 묶는 선
TYPE_LAB = []
for ty in ["focal", "layer-spanning", "tissue-spanning", "tissue- and layer-spanning"]:
    ts_ = [t for t in EX if TYPE_OF[t] == ty]; lo = Y0[ts_[-1]]; hi = Y0[ts_[0]] + BAND
    ov.plot([.40, .40], [lo, hi], color=TYPE_COL[ty], lw=2.2, solid_capstyle="butt")
    two = ty == "tissue- and layer-spanning"                         # 띠 하나보다 긴 이름은 두 줄로
    TYPE_LAB.append(ov.text(.23 if two else .29, (lo + hi) / 2, "Tissue- and\nlayer-spanning" if two else TYPE_EN[ty], rotation=90, ha="center", va="center", fontsize=FSS, color=INK, linespacing=1.1))
# 색 막대
CBX, CBW, CBH = 6.70, 0.085, 1.45; ytop = H - MT
cb = axin(CBX, ytop - CBH, CBW, CBH); v = np.linspace(VMIN, VMAX, 512)
cb.imshow(TAUMAP(NORM(v))[::-1, None, :3], aspect="auto", extent=(0, 1, VMIN, VMAX))
cb.set_xticks([]); cb.yaxis.tick_right(); cb.set_yticks(range(-2, 5)); cb.set_yticklabels([("0" if q == 0 else f"{q:+d}".replace("-", "−")) for q in range(-2, 5)], fontsize=FS, color=INK)
cb.tick_params(axis="y", length=2, width=.5, color=MUTED, pad=2); [sp.set_visible(False) for sp in cb.spines.values()]; cb.set_ylim(VMIN, VMAX)
ov.text(CBX + CBW / 2, ytop + .05, r"$\tau$*", fontsize=FS, color=INK, ha="center", va="bottom", math_fontfamily="stixsans")
ky = ytop - CBH - .22
ov.plot([CBX - .03], [ky], ls="none", marker="o", ms=2.8, mfc=INK, mec="white", mew=.5)
ov.text(CBX + .05, ky, "FDR\n< 0.05", fontsize=FSS, color=MUTED, ha="left", va="center", linespacing=1.15)
ov.text(.04, H - .04, "a", fontsize=FS_LET, fontweight="bold", ha="left", va="top", color=INK)

# ------------------------------------------------------------------ 자료 (b, c)
G6 = pd.read_csv(c.R / "e21_panel_single_layer_map/results/v02_gwas106.csv", index_col=0); assert len(G6) == 106
assert all(typ(int(r.K), int(r.T), r.L) == r.type for r in G6.itertuples())
TYS = list(TYPE_COL); NTYPE = {ty: int((G6.type == ty).sum()) for ty in TYS + ["none"]}
assert NTYPE == {"focal": 38, "layer-spanning": 5, "tissue-spanning": 36, "tissue- and layer-spanning": 13, "none": 14}      # 본문의 수
GROUP = json.loads((HERE / "panel_names.json").read_text(encoding="utf-8"))["GROUP"]; CAT = G6["group"].map(GROUP); assert CAT.notna().all()              # 형질 범주
CATS5 = ["Brain and behaviour", "Blood and immune", "Lipid", "Skeletal", "Other"]; assert set(CAT) == set(CATS5)
CT = pd.crosstab(CAT, G6.type).reindex(index=CATS5, columns=TYS + ["none"]).fillna(0).astype(int); assert CT.values.sum() == 106
assert CT.loc["Brain and behaviour", "focal"] == 20 and CT.loc["Brain and behaviour", TYS].sum() == 21                        # "20 of the 21 … were focal"
assert CT.loc["Blood and immune", "layer-spanning"] == 5 == NTYPE["layer-spanning"]                                            # "all five layer-spanning GWAS were of blood or immune traits"
assert all(CT.loc[k, ["tissue-spanning", "tissue- and layer-spanning"]].sum() == n == CT.loc[k].sum() for k, n in (("Lipid", 3), ("Skeletal", 5)))
TXT = {"focal": "#444444", "layer-spanning": "#7A6300", "tissue-spanning": "#A62C6C", "tissue- and layer-spanning": "#5A2280"}   # 영역 이름의 글자색 = 유형 색을 어둡게

# ------------------------------------------------------------------ b 유형 지도
BX0, BW = 0.62, 3.78; XC, YC = T_CUT - .5, L_CUT - .05
XMAX = int(G6["T"].max()); assert XMAX == 11 and G6.L[G6.L < 3].max() < YC
XLIM, YLIM = (.22, XMAX + .62), (.32, 5.42)
bx = axin(BX0, MB, BW, BH_)
REG = {"focal": (XLIM[0], XC, YLIM[0], YC), "layer-spanning": (XLIM[0], XC, YC, YLIM[1]), "tissue-spanning": (XC, XLIM[1], YLIM[0], YC), "tissue- and layer-spanning": (XC, XLIM[1], YC, YLIM[1])}
for ty, (a0, a1, b0, b1) in REG.items():
    bx.add_patch(matplotlib.patches.Rectangle((a0, b0), a1 - a0, b1 - b0, facecolor=TYPE_COL[ty], alpha=.09, edgecolor="none", zorder=0))
bx.plot([XC, XC], YLIM, color=MUTED, lw=.7, ls=(0, (4, 3)), zorder=.5); bx.plot(XLIM, [YC, YC], color=MUTED, lw=.7, ls=(0, (4, 3)), zorder=.5)
def area_c(n): return 11.0 * n                                    # 원의 넓이(pt²) ∝ GWAS 수
PC = G6[G6.K > 0].groupby(["T", "L"]).agg(n=("K", "size"), type=("type", "first")).reset_index(); assert PC.n.sum() == 92
for r in PC.sort_values("n", ascending=False).itertuples():
    bx.scatter([r.T], [r.L], s=area_c(r.n), facecolor=TYPE_COL[r.type], edgecolor="white", linewidth=.5, zorder=3)
DMS = 6.4                                                         # 마름모의 변(pt): 안쪽에 드는 원(지름 = 변)이 (2, 2.5)의 원 셋짜리(5.7 pt)보다 크다
DPOS = sorted({(IDX[t]["T"], IDX[t]["L"]) for t in EX}); assert len(DPOS) == 4
for T_, L_ in DPOS: bx.plot([T_], [L_], ls="none", marker="D", ms=DMS, mfc="none", mec=INK, mew=.8, zorder=4)
QN = {}
for ty, x, y, ha, va, s in [("focal", XLIM[0] + .10, YLIM[0] + .09, "left", "bottom", "Focal (n = 38)"), ("layer-spanning", XLIM[0] + .10, YLIM[1] - .08, "left", "top", "Layer-spanning\n(n = 5)"),
                            ("tissue-spanning", (XC + XLIM[1]) / 2, YLIM[0] + .09, "center", "bottom", "Tissue-spanning (n = 36)"), ("tissue- and layer-spanning", (XC + XLIM[1]) / 2, YLIM[1] - .08, "center", "top", "Tissue- and layer-spanning (n = 13)")]:
    assert f"n = {NTYPE[ty]})" in s
    QN[ty] = bx.text(x, y, s.replace("n =", "$\\mathbfit{n}$ ="), fontsize=FSS, fontweight="bold", color=TXT[ty], ha=ha, va=va, linespacing=1.12, zorder=6)
PEX = {"T063": "Total protein", "T005": "COPD", "T004": "Knee osteoarthritis", "T070": "Heel BMD"}; assert all(G6.type[i] == "tissue- and layer-spanning" for i in PEX)
P_ = lambda i: (float(G6["T"][i]), float(G6.L[i])); Q_ = lambda t: (float(IDX[t]["T"]), float(IDX[t]["L"]))
LAB = {}; LEAD = []
def name(key, s, xy, dx, dy, ha, va, lead=False):                  # dx, dy = 표지 중심에서 이름까지(pt)
    LAB[key] = bx.annotate(s, xy, xytext=(dx, dy), textcoords="offset points", fontsize=FS, color=INK, ha=ha, va=va, linespacing=1.1, zorder=6,
                           arrowprops=dict(arrowstyle="-", lw=.5, color=MUTED, shrinkA=0, shrinkB=2.2, relpos=(1 if ha == "right" else .5, .5)) if lead else None)
assert Q_("N_SCZ") == Q_("N_AD") == (2, 2.5)
name("N_SCZ", "SCZ, AD", Q_("N_SCZ"), -6.5, 0, "right", "center"); name("MONO", "Monocyte\ncount", Q_("MONO"), -6.0, -1.0, "right", "center")
name("N_LDL", "LDL cholesterol", Q_("N_LDL"), 0, -6.0, "center", "top"); name("N_HEIGHT", "Height", Q_("N_HEIGHT"), -5.5, 5.5, "right", "center")
name("T063", PEX["T063"], P_("T063"), 0, 3.6, "center", "bottom"); name("T005", PEX["T005"], P_("T005"), 0, 3.4, "center", "bottom")
name("T004", PEX["T004"], P_("T004"), -10, 6.5, "right", "center", True); name("T070", PEX["T070"], P_("T070"), -10, -.5, "right", "center", True)
bx.set_xlim(*XLIM); bx.set_ylim(*YLIM); bx.set_xticks(range(1, XMAX + 1)); bx.set_yticks(range(1, 6))
def style(ax):
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"): ax.spines[s_].set_color(MUTED); ax.spines[s_].set_linewidth(.6)
    ax.tick_params(labelsize=FS, length=2.5, width=.6, color=MUTED, labelcolor=INK, pad=2)
style(bx)
bx.set_xlabel("Tissue groups with a significant annotation", fontsize=FS, color=INK, labelpad=3)
bx.set_ylabel("Significant layers\nper tissue group", fontsize=FS, color=INK, labelpad=4, linespacing=1.15)

# ------------------------------------------------------------------ c 형질 분류별 유형의 구성
CX0, CW = 5.42, 1.62
cx = axin(CX0, MB, CW, BH_); NONE_FC = "#f3f3f3"; NTXT = []
for k, cat in enumerate(CATS5):
    tot = int(CT.loc[cat].sum()); left = 0.0
    for ty in TYS + ["none"]:
        n = int(CT.loc[cat, ty]); w = 100 * n / tot
        if n == 0: continue
        cx.barh([k], [w], left=left, height=.60, color=NONE_FC if ty == "none" else TYPE_COL[ty], edgecolor=MUTED if ty == "none" else "white", linewidth=.5, zorder=2)
        NTXT.append(cx.text(left + w / 2, k, str(n), fontsize=FSS, ha="center", va="center", zorder=4, color=MUTED if ty == "none" else (INK if ty == "layer-spanning" else "white")))
        left += w
    assert abs(left - 100) < 1e-9
cx.set_xlim(0, 100); cx.set_ylim(4.55, -.55); cx.set_xticks([0, 25, 50, 75, 100]); cx.set_yticks(range(5))
cx.set_yticklabels([f"{k}\n($\\it{{n}}$ = {int(CT.loc[k].sum())})" for k in CATS5], fontsize=FS, color=INK, linespacing=1.12)
style(cx); cx.tick_params(axis="y", length=0, pad=4); cx.set_xlabel("Percentage of GWAS", fontsize=FS, color=INK, labelpad=3)

# ------------------------------------------------------------------ 풀이
fig.canvas.draw(); rd0 = fig.canvas.get_renderer()
def tw(s): t_ = ov.text(0, 0, s, fontsize=FSS); w_ = t_.get_window_extent(rd0).width / fig.dpi; t_.remove(); return w_
KYB = .20; sz = [(v, np.sqrt(area_c(v))) for v in (1, 5, 20)]; hd, dn = "Number of GWAS", "Trait shown in a"
wt = tw(hd) + .12 + sum(d / 72 + .04 + tw(str(v)) + .12 for v, d in sz) + .10 + .13 + .05 + tw(dn); kx = BX0 + BW / 2 - wt / 2
ov.text(kx, KYB, hd, fontsize=FSS, color=MUTED, ha="left", va="center"); kx += tw(hd) + .12
for v, d in sz:
    ov.plot([kx + d / 144], [KYB], ls="none", marker="o", ms=d, mfc="white", mec=INK, mew=.7, clip_on=False)
    ov.text(kx + d / 72 + .04, KYB, str(v), fontsize=FSS, color=MUTED, ha="left", va="center"); kx += d / 72 + .04 + tw(str(v)) + .12
kx += .10; ov.plot([kx + .065], [KYB], ls="none", marker="D", ms=DMS, mfc="none", mec=INK, mew=.8); ov.text(kx + .18, KYB, dn, fontsize=FSS, color=MUTED, ha="left", va="center")
def row(y, tys):
    lab = [TYPE_EN.get(t, "No significant annotation") for t in tys]; g = .13; w = sum(.12 + tw(s) for s in lab) + g * (len(lab) - 1); x = min(CX0 + CW / 2 - w / 2 - .30, W - .05 - w)
    for t, s in zip(tys, lab):
        ov.add_patch(matplotlib.patches.Rectangle((x, y - .04), .08, .08, facecolor=NONE_FC if t == "none" else TYPE_COL[t], edgecolor=MUTED if t == "none" else "none", linewidth=.5))
        ov.text(x + .12, y, s, fontsize=FSS, color=INK, ha="left", va="center"); x += .12 + tw(s) + g
row(.285, TYS[:3]); row(.125, [TYS[3], "none"])
yl = MB + BH_ + .17; CLX = 4.52
for x, l in ((.04, "b"), (CLX, "c")):
    ov.text(x, yl, l, fontsize=FS_LET, fontweight="bold", ha="left", va="top", color=INK)

# ------------------------------------------------------------------ 점검 후 저장
fig.canvas.draw(); rd = fig.canvas.get_renderer(); fb = fig.bbox
ts = [t_ for t_ in fig.findobj(matplotlib.text.Text) if t_.get_visible() and t_.get_text().strip()]
ext = [(t_, t_.get_window_extent(rd)) for t_ in ts]
def bb(t_): return matplotlib.text.Text.get_window_extent(t_, rd)   # 지시선을 뺀 글자 상자
clipped = [t_.get_text() for t_ in ts if (lambda e: e.x0 < fb.x0 or e.x1 > fb.x1 or e.y0 < fb.y0 or e.y1 > fb.y1)(bb(t_))]; assert not clipped, clipped
assert all(6.5 <= t_.get_fontsize() <= 7.5 or t_.get_fontsize() == FS_LET for t_ in ts)
flat = [(t_, bb(t_)) for t_ in ts if t_.get_rotation() % 90 == 0]
ov_ = [(a.get_text(), b.get_text()) for i, (a, x) in enumerate(flat) for b, y in flat[i + 1:] if x.overlaps(y)]; assert not ov_, ov_
pt = 72 / fig.dpi; xc = bx.transData.transform((XC, 0))[0]; yc = bx.transData.transform((0, YC))[1]; axb = bx.get_window_extent(rd); GAPS = {}
for key, an in list(LAB.items()) + list(QN.items()):
    e = bb(an); assert axb.x0 <= e.x0 and e.x1 <= axb.x1 and axb.y0 <= e.y0 and e.y1 <= axb.y1, ("축 밖", key)
    assert (e.x1 < xc or e.x0 > xc) and (e.y1 < yc or e.y0 > yc), ("경계선에 걸림", key)
    def gap(T_, L_, r_):
        px, py = bx.transData.transform((T_, L_)); return np.hypot(max(e.x0 - px, 0, px - e.x1), max(e.y0 - py, 0, py - e.y1)) * pt - r_
    g = [gap(r_.T, r_.L, np.sqrt(area_c(r_.n)) / 2) for r_ in PC.itertuples()] + [gap(T_, L_, DMS / 2) for T_, L_ in DPOS]
    assert min(g) > .6, ("원과 겹침", key, min(g)); GAPS[key] = round(float(min(g)), 1)
BARS = [p_.get_window_extent(rd) for p_ in cx.patches]; assert len(BARS) == len(NTXT)
for t_, e in zip(NTXT, BARS): assert e.x0 <= bb(t_).x0 and bb(t_).x1 <= e.x1, ("c의 숫자가 막대 조각 밖", t_.get_text())
fig.savefig(OUT / "fig2.png", dpi=300); fig.savefig(OUT / "fig2.pdf"); plt.close(fig)

clean = lambda d: {k: (None if isinstance(v, float) and v != v else v) for k, v in d.items()}
NUM = {"source": "e22_benchmark14/results/w04_map72.csv: tau, q (BH over the 1,008 cells of the 14 benchmark traits x 72 annotations; one-sided tau* > 0); types by the rule of e21_panel_single_layer_map v02_types.py (checked against w04_types.csv)",
       "a_traits": EX, "a_trait_names": {t: TN[t] for t in EX}, "a_types": TYPE_OF, "rows": MODS6, "columns": LIN12, "colour_scale": {"vmin": VMIN, "vcenter": 0, "vmax": VMAX},
       "n_cells": 1008, "n_significant_all_14_traits": N_SIG, "n_significant_RNA_seq": N_RNA, "a_n_dots": n_dots, "a_dots": DOTS,
       "a_tau_star": {t: {l: {m: round(float(TAUS[t].loc[m, l]), 3) for m in MODS6} for l in LIN12} for t in EX},
       "b_rule": {"T": "tissue groups with >= 1 significant annotation", "L": "significant annotations / T", "cuts": {"T": ">= 3", "L": ">= 3"}, "dashed_lines_drawn_at": {"T": XC, "L": YC}},
       "b_distribution": {"source": "e21_panel_single_layer_map/results/v02_gwas106.csv (106 GWAS; BH across the 7,632 models)", "type_counts": NTYPE, "positions": int(len(PC)), "gwas_in_circles": int(PC.n.sum()), "largest_circle": int(PC.n.max()),
                          "circle_area": "proportional to the number of GWAS at the position (11 pt^2 each)", "not_shown": f"{NTYPE['none']} GWAS without a significant annotation"},
       "b_diamonds_traits_of_a": {t: clean(IDX[t]) for t in EX},
       "b_diamonds_source": "benchmark GWAS (w04_map72.csv; BH across the 1,008 cells): positions counted from the significant annotations shown in panel a; schizophrenia and Alzheimer's disease share one position; no circle of the 106 GWAS lies at the position of height",
       "b_names_tissue_and_layer_spanning_examples": {i: dict(name=s_, file=str(G6.file[i]), K=int(G6.K[i]), T=int(G6["T"][i]), L=float(G6.L[i])) for i, s_ in PEX.items()},
       "c_types_by_category": {k: {ty: int(CT.loc[k, ty]) for ty in CT.columns} for k in CATS5}, "c_source": "category = group of v02_gwas106.csv, names of the categories in figures/panel_names.json",
       "benchmark14": {t: clean(IDX[t]) | {"name": TN[t]} for t in ORD}, "benchmark14_type_counts": NTYPE14,
       "type_colours": TYPE_COL, "name_to_marker_gaps_pt": GAPS}
(OUT / "numbers_fig2.json").write_text(json.dumps(NUM, indent=1, ensure_ascii=False), encoding="utf-8")
print(f"saved {OUT / 'fig2.png'} ({W} x {H:.2f} in); a dots {n_dots}; b: 106 GWAS {NTYPE}"); print(CT.to_string())
