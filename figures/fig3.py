# -*- coding: utf-8 -*-
"""Figure 3 — 예측 효과 주석과 실측 피크·세포형 eQTL, 그리고 CAGE–DNase 균형 (14형질과 106개 GWAS의 패널).
 a 14형질(예상 조직 묶음, τ*가 가장 큰 층위의 예측 효과 주석): 가로 = 조건화 전 τ*, 세로 = 조건화 후 τ*, 세로 구간 = 95% CI. 실선 = y = x, 점선 = 14형질 유지율의 중앙값.
   왼쪽: 예측 주석 하나만 → 같은 조직 묶음의 실측 CAGE·DNase·H3K27ac 피크 주석과 함께.  오른쪽: 세 층위 결합 모형 → 세포형 eQTL 주석 다섯을 더함.
   두 칸은 가로·세로 눈금 간격이 같고(y = x 선이 45°), 아래 끝이 4분원의 가로축 높이다. 점마다 이름을 붙이지 않는다(형질별 값은 numbers_fig3.json).
   오른쪽 칸의 값과 단측 P(τ*/se), 14형질에 걸친 Benjamini–Hochberg 보정값은 eqtl14.csv에 적는다.
 b 4분원: 각도 = CAGE–DNase 균형 = atan2(DNase τ*, CAGE τ*) (w04_layers.csv의 phiD, phiD_se). 0° = CAGE만(가로축, 파랑), 90° = DNase만(세로축, 주황), 45° 점선 = 같음.
   고리 하나 = 형질 하나(안쪽부터 B14 순서). 옅은 띠 = 같은 조직 묶음의 형질(하나 걸러). 중심에서의 거리는 값이 아니다. 점과 호 = 추정값과 95% CI(±1.96 s.e.).
   균형의 이질성 검정값은 w04_summary.txt의 줄을 읽어 numbers 파일에만 적는다.
 c 패널의 농축된 쌍(열두 묶음 모형): 묶음별 CAGE–DNase 균형의 혼합모형 평균과 95% CI.
 d 다섯 묶음 × 네 구성(예측 효과, 예측 활성 상위 5%, 히스톤 표지 쌍 H3K4me3–H3K4me1, 실측 피크): 다섯 묶음 모형의 평균과 95% CI.
 자료: e22_benchmark14/results/w04_measured.csv, w04_map72.csv, w04_layers.csv, w04_summary.txt, w10_means.csv; e18_cell_type_eqtl/results/s03_values.csv;
       e23_stromal_checks/results/x04_means.csv, x04_contrasts.csv, x04_within.csv.
 결과 파일만 읽는다. 새 적합 없음(유지율의 중앙값과 a 오른쪽의 P·보정값만 여기서 낸다).
실행: python figures/fig3.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/fig3.png, fig3.pdf, numbers_fig3.json, eqtl14.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))      # -I 로 실행하면 스크립트 폴더가 sys.path에 없다
from panels import *
from panels import _box as text_box
import math, re
from scipy import stats
from matplotlib.patches import Polygon, Wedge

ME = pd.read_csv(E22 / "w04_measured.csv").set_index("trait").loc[B14]; M72 = pd.read_csv(E22 / "w04_map72.csv")
SV = pd.read_csv(E18 / "s03_values.csv"); W10 = pd.read_csv(E22 / "w10_means.csv")
XMEAN = pd.read_csv(E23 / "x04_means.csv"); XC = pd.read_csv(E23 / "x04_contrasts.csv"); XW = pd.read_csv(E23 / "x04_within.csv").set_index("construction")

# ------------------------------------------------------------------ 자료
LAYER = {t: ME.layer[t] for t in B14}                                                    # 형질마다 τ*가 가장 큰 예측 주석
assert [t for t in B14 if LAYER[t] == "DNASE"] == ["N_HEIGHT", "BMD"] and sum(v == "CAGE" for v in LAYER.values()) == 12
PA = {}
for t in B14:
    r = M72[(M72.trait == t) & (M72.annot == f"L5_{ME.group[t]}_{LAYER[t]}")]; assert len(r) == 1 and abs(r.tau.iat[0] - ME.alone[t]) < 1e-9, t
    PA[t] = dict(name=NAME[t], layer=LAYER[t], group=ME.group[t], x=float(ME.alone[t]), x_se=float(r.se.iat[0]), y=float(ME.cond[t]), y_se=float(ME.cond_se[t]), retained=float(ME.retained[t]), q=float(ME.q[t]))
def sv(t, model): r = one(SV, trait=t, model=model, kind="E", layer=LAYER[t]); return float(r.tau), float(r.se)
PB = {}
for t in B14:
    (e, e_se), (q, q_se) = sv(t, "E"), sv(t, "EQ")
    PB[t] = dict(name=NAME[t], layer=LAYER[t], group=ME.group[t], x=e, x_se=e_se, y=q, y_se=q_se, retained=q / e)
RA_ = np.array([PA[t]["retained"] for t in B14]); RB_ = np.array([PB[t]["retained"] for t in B14])
MED = {"measured": float(np.median(RA_)), "eqtl": float(np.median(RB_))}
assert round(MED["measured"], 2) == 0.70 and all(PA[t]["q"] < .05 for t in B14)                                   # 14형질 모두 FDR < 0.05, 유지율의 중앙값 70%
assert (round(100 * RB_.min()), round(100 * RB_.max()), round(100 * MED["eqtl"])) == (85, 101, 95)               # 유지율 85–101%, 중앙값 95%
assert all(PB[t]["y"] / PB[t]["y_se"] > 1.645 for t in B14)
def bh(p):
    """Benjamini–Hochberg 보정값."""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); m = 1.0
    for r in range(n - 1, -1, -1): m = min(m, p[o[r]] * n / (r + 1)); q[o[r]] = m
    return q
EQ = pd.DataFrame([dict(trait=t, name=NAME[t], group=ME.group[t], layer=LAYER[t], E=PB[t]["x"], E_se=PB[t]["x_se"], EQ=PB[t]["y"], EQ_se=PB[t]["y_se"]) for t in B14]).set_index("trait")
EQ["retention"] = EQ.EQ / EQ.E; EQ["p1"] = stats.norm.sf(EQ.EQ / EQ.EQ_se); EQ["q"] = bh(EQ.p1); EQ.to_csv(OUT / "eqtl14.csv")

LY = pd.read_csv(E22 / "w04_layers.csv").set_index("trait").loc[B14]                      # 세 층위 결합 모형(층위당 세 단위, 재추출 20회 평균)
PL = {}
for t in B14:
    r = LY.loc[t]; assert abs(r.phiD - math.degrees(math.atan2(r.dnase, r.cage))) < 1e-6 and bool(r.phiD_valid) and r.top == LAYER[t] and r.group == ME.group[t], t
    PL[t] = dict(name=NAME[t], layer=LAYER[t], group=r.group, cage=float(r.cage), cage_se=float(r.cage_se), dnase=float(r.dnase), dnase_se=float(r.dnase_se),
                 angle=float(r.phiD), angle_se=float(r.phiD_se), lo=float(r.phiD - Z * r.phiD_se), hi=float(r.phiD + Z * r.phiD_se))
assert [(round(PL[t]["angle"], 1), round(PL[t]["angle_se"], 1)) for t in ("N_HEIGHT", "BMD")] == [(59.4, 9.2), (69.6, 8.0)]                    # w04_summary.txt
A12 = [PL[t]["angle"] for t in B14 if LAYER[t] == "CAGE"]; assert (round(min(A12), 1), round(max(A12), 1)) == (-8.3, 27.2)
GRP = [PL[t]["group"] for t in B14]; assert [g for g, n in B14_GROUPS for _ in range(n)] == GRP                      # 고리 순서 = 조직 묶음 순서
SUMTXT = (E22 / "w04_summary.txt").read_text(encoding="utf-8")                                                       # numbers 파일에 적을 검정값(그림에는 넣지 않는다)
def grab(label):
    m = re.search(r"이질성 \[" + label + r"; φD\]: Q = ([\d.]+), 자유도 (\d+), P = ([\d.e+-]+) \(F 근사 ([\d.e+-]+)\)", SUMTXT); assert m, label
    return dict(Q=float(m[1]), df=int(m[2]), P=float(m[3]), P_F=float(m[4]))
HET = {"14_traits": grab("14형질"), "12_traits_without_height_BMD": grab("골격 둘을 뺀 12형질")}
assert (HET["14_traits"]["Q"], HET["14_traits"]["df"], HET["14_traits"]["P"]) == (107.3, 13, 6.3e-17) and (HET["12_traits_without_height_BMD"]["df"], HET["12_traits_without_height_BMD"]["P"]) == (11, .25)

M12 = W10[(W10.set == "twelve") & (W10.construction == "all")].set_index("group").loc[LIN12]
XE12 = XMEAN[(XMEAN.construction == "E") & (XMEAN.model == "twelve")].set_index("group").loc[LIN12]
assert np.allclose(M12.model_mean, XE12["mean"]) and np.allclose(M12.se_jackknife, XE12.se_jackknife) and int(M12.n_pairs.sum()) == 285   # e22 w10(전체 트랙)과 e23의 구성 E는 같은 값이다
def ci(m, se): return dict(mean=float(m), se=float(se), lo=float(m - Z * se), hi=float(m + Z * se))
B = {g: {**ci(M12.model_mean[g], M12.se_jackknife[g]), "n": int(M12.n_pairs[g])} for g in LIN12}
assert [round(B[g]["mean"], 1) for g in ("stromal", "reproductive_endocrine", "myeloid")] == [46.2, 62.3, 12.1]

CONS = [("E", "Predicted effects", "CAGE", "DNase"), ("B", "Predicted activity", "CAGE", "DNase"),
        ("C", "Histone-mark effects", "H3K4me3", "H3K4me1"), ("A", "Measured peaks", "CAGE", "DNase")]                # 칸의 순서: e23의 구성 기호, 이름, 0°와 90°의 주석
C = {}; CON = {}
for k, *_ in CONS:
    d = XMEAN[(XMEAN.construction == k) & (XMEAN.model == "five")].set_index("group").loc[G5]
    C[k] = {g: {**ci(d["mean"][g], d.se_jackknife[g]), "n": int(d.n_pairs[g])} for g in G5}
    r = one(XC, construction=k, model="five", contrast="stromal − mean of four")
    CON[k] = dict(estimate=float(r.estimate), se=float(r.se_jackknife), lo=float(r.ci_lo), hi=float(r.ci_hi), n_stromal=int(r.n_stromal), n_other=int(r.n_other),
                  within=float(XW.estimate[k]), within_se=float(XW.se_jackknife[k]), within_n_gwas=int(XW.n_gwas[k]))
assert [(round(CON[k]["estimate"], 1), round(CON[k]["se"], 1)) for k in "EBCA"] == [(40.0, 4.9), (-8.2, 4.6), (-41.4, 5.6), (25.5, 8.1)]        # x05_summary.txt
assert [(round(CON[k]["within"], 1), round(CON[k]["within_se"], 1), CON[k]["within_n_gwas"]) for k in "EBCA"] == [(21.0, 6.8, 21), (-4.8, 5.3, 21), (-50.7, 6.8, 21), (-6.7, 12.3, 5)]
assert [round(C["E"][g]["mean"], 1) for g in G5] == [22.4, 6.5, 23.6, 13.5, 56.5] and [round(C["B"][g]["mean"], 1) for g in G5] == [67.1, 74.1, 67.0, 46.6, 55.4]
NC = [C[k][g]["n"] for k in "EBCA" for g in G5]; NCMIN, NCMAX = min(NC), max(NC); assert (NCMIN, NCMAX) == (15, 32)

# ------------------------------------------------------------------ 배치 (인치)
# 아래 줄(c, d)은 높이가 정해져 있고, 위 줄의 높이는 4분원(b)이 정한다
CY0 = .50; PITCH_C = .155; CH12 = len(LIN12) * PITCH_C + .06; YLET = CY0 + CH12 + .33      # c 축의 아래 끝, 줄 간격, 축 높이, 아래 줄 패널 글자의 높이
RQ, RIN = 2.00, .40                                                                        # b: 4분원 반지름, 가장 안쪽 고리의 안쪽 끝
LWQ = (RQ - RIN) / len(B14); RC = {t: RIN + (i + .5) * LWQ for i, t in enumerate(B14)}     # 고리 하나의 폭, 고리의 가운데 반지름
YM = max(-RC[t] * math.sin(math.radians(PL[t]["lo"])) for t in B14) + .07                  # 가로축 아래 여백: 가장 낮은 95% CI 끝 + 0.07 in
XM = max(max(-RC[t] * math.cos(math.radians(PL[t]["hi"])) for t in B14) + .07, .12)        # 세로축 왼쪽 여백(90°를 넘는 95% CI가 없으면 0.12 in)
assert .3 < YM < 1.0 and XM == .12 and all(-90 < PL[t]["lo"] and PL[t]["hi"] < 90 for t in B14), (YM, XM)
TOPQ, RIGHTQ = .50, .60                                                                    # 4분원 위(90°, DNase), 오른쪽(0°, CAGE)
OX, OY = W - RIGHTQ - RQ, YLET + .10 + YM                                                  # 4분원의 원점
H = OY + RQ + TOPQ
fig, ov = new_fig(H); RD = fig.canvas.get_renderer(); PT = 1 / 72
def T(x, y, s, **kw):
    kw.setdefault("fontsize", FSS); kw.setdefault("color", INK); kw.setdefault("ha", "left"); kw.setdefault("va", "center"); return ov.text(x, y, s, **kw)
def twidth(s, **kw): t = T(0, 0, s, **kw); w = t.get_window_extent(RD).width / fig.dpi; t.remove(); return w
XLAB = OX - XM - .05; LABW = max(twidth(ABB[bare(t)]) for t in B14); BLET = XLAB - LABW - .17      # 고리 이름의 오른쪽 끝, 가장 긴 이름의 폭, 패널 글자 b의 왼쪽 끝

# ---- a: 두 산점도 (가로·세로 눈금 간격이 같다; 아래 끝 = 4분원의 가로축 높이)
XL, YL = (0, 4.2), (-.30, 5.60)
AX0, AGAP = .44, .52; SQW = (BLET - .06 - AX0 - AGAP) / 2; SQH = SQW * (YL[1] - YL[0]) / (XL[1] - XL[0]); AX = [AX0, AX0 + SQW + AGAP]; AY0 = OY
assert 1.3 < SQW < 1.5 and AY0 + SQH < H - .50, (SQW, SQH, H - AY0 - SQH)
DASH = (0, (3.2, 2.2))
def scatter(ax, P, med, xlabel, ylabel):
    ax.axhline(0, color=GRID, lw=.6, zorder=.5)
    ax.plot([0, XL[1]], [0, XL[1]], color=MUTED, lw=.6, zorder=1, solid_capstyle="butt")
    ax.plot([0, XL[1]], [0, med * XL[1]], color=MUTED, lw=.6, ls=DASH, zorder=1)
    for t in B14:
        p = P[t]; lo, hi = p["y"] - Z * p["y_se"], p["y"] + Z * p["y_se"]; assert XL[0] < p["x"] < XL[1] - .2 and YL[0] + .1 < lo and hi < YL[1] - .1, t
        ci_v(ax, p["x"], lo, hi, tint(COL[p["layer"]], .55), lw=.8)
    for l in ("CAGE", "DNASE"):
        ts = [t for t in B14 if P[t]["layer"] == l]; ax.plot([P[t]["x"] for t in ts], [P[t]["y"] for t in ts], zorder=3, **MK_F(COL[l]))
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_xticks([0, 1, 2, 3, 4]); ax.set_yticks([0, 2, 4])
    dot_axis(ax, zero=False, left=True)
    ax.set_xlabel(xlabel, fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans"); ax.set_ylabel(ylabel, fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans")
scatter(add_ax(fig, H, AX[0], AY0, SQW, SQH), PA, MED["measured"], TAU + ", predicted annotation alone", TAU + " with measured peaks")
scatter(add_ax(fig, H, AX[1], AY0, SQW, SQH), PB, MED["eqtl"], TAU + ", three predicted layers", TAU + " with cell-type eQTLs")
letter(ov, .05, H - .04, "a")
def key_line(x, y, ls, s):
    ov.plot([x, x + .17], [y, y], color=MUTED, lw=.7, ls=ls, solid_capstyle="butt", clip_on=False)
    t = ov.text(x + .23, y, s, fontsize=FSS, color=INK, ha="left", va="center"); fig.canvas.draw()
    return x + .23 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + .16
x = AX[0]; yk = H - .17
x = key(ov, fig, x, yk, MK_F(COL["CAGE"]), "CAGE (12 traits)"); x = key(ov, fig, x, yk, MK_F(COL["DNASE"]), "DNase (height, BMD)")
x = AX[0] - .03; yk = H - .34
x = key_line(x, yk, "-", "no change"); key_line(x, yk, DASH, "median of 14 traits")

# ---- b: 4분원 (형질마다 고리 하나)
SPOKE, LANE = "#e2e2e2", "#d6d6d6"                                         # 15° 간격 살, 고리 안내선 (띠의 바탕은 BAND)
def qxy(r, deg): a = math.radians(deg); return OX + r * math.cos(a), OY + r * math.sin(a)
def qarc(r, a0, a1): a = np.radians(np.linspace(a0, a1, max(2, int(abs(a1 - a0) / .4) + 1))); return OX + r * np.cos(a), OY + r * np.sin(a)
E_ = RQ + .02                                                              # 그리는 영역은 L자 모양: 4분원 + 세로축 왼쪽 띠 + 가로축 아래 띠
QSHAPE = Polygon([(OX - XM, OY), (OX - XM, OY + E_), (OX + E_, OY + E_), (OX + E_, OY - YM), (OX, OY - YM), (OX, OY)], closed=True, transform=ov.transData)
def qclip(artists):
    for a in artists: a.set_clip_path(QSHAPE)
def qinside(r, deg): x, y = qxy(r, deg); return x > OX - XM and y > OY - YM and r < RQ and not (x < OX and y < OY)
EDGE = []; i0 = 0
for g, n in B14_GROUPS: EDGE.append((g, RIN + i0 * LWQ, RIN + (i0 + n) * LWQ)); i0 += n          # 조직 묶음마다 띠의 안쪽·바깥쪽 반지름
for k, (g, r0, r1) in enumerate(EDGE):
    if k % 2 == 0: ov.add_patch(Wedge((OX, OY), r1, -90, 180, width=r1 - r0, fc=BAND, ec="none", zorder=.5)).set_clip_path(QSHAPE)
for t in B14: qclip(ov.plot(*qarc(RC[t], -90, 180), color=LANE, lw=.4, zorder=.9))
qclip(ov.plot(*qarc(RQ, -90, 180), color=MUTED, lw=.6, zorder=1.3))
for a in (15, 30, 60, 75): ov.plot(*zip(qxy(RIN, a), qxy(RQ, a)), color=SPOKE, lw=.5, zorder=1, solid_capstyle="butt")
ov.plot(*zip(qxy(.10, 45), qxy(RQ, 45)), color=GRID, lw=.7, ls=(0, (3, 2)), zorder=1.1)
ov.plot([OX, OX + RQ + 5 * PT], [OY, OY], color=COL["CAGE"], lw=1.1, zorder=2, solid_capstyle="butt")
ov.plot([OX, OX], [OY, OY + RQ + 5 * PT], color=COL["DNASE"], lw=1.1, zorder=2, solid_capstyle="butt")
for a in range(15, 90, 15): ov.plot(*zip(qxy(RQ, a), qxy(RQ + 2.5 * PT, a)), color=MUTED, lw=.6, zorder=1.3, solid_capstyle="butt")
QT = []                                                                    # 4분원의 글자(점·호와 닿는지 점검한다)
for a in (0, 30, 60, 90): QT.append(T(*qxy(RQ + (12.5 if a in (0, 90) else 9) * PT, a), f"{a}°", ha="center"))
QT.append(T(*qxy(RIN * .58, 45), "equal", ha="center", rotation=45, rotation_mode="anchor", color=MUTED, bbox=dict(fc="white", ec="none", pad=.8), zorder=1.2))
QT.append(T(OX, OY + RQ + 23 * PT, "DNase", ha="center", fontweight="bold")); QT.append(T(OX + RQ + 21.5 * PT, OY, "CAGE", fontweight="bold"))   # 축 끝의 이름
DOTQ = MK_F(INK, ms=3.8); DOTS = []
for t in B14:
    p = PL[t]; r = RC[t]; assert qinside(r, p["lo"]) and qinside(r, p["hi"]), ("95% CI가 그리는 영역 밖", t)
    ov.plot(*qarc(r, p["lo"], p["hi"]), color=INK, lw=.9, zorder=2.6, solid_capstyle="butt"); ov.plot(*[[v] for v in qxy(r, p["angle"])], zorder=3.2, clip_on=False, **DOTQ)
    DOTS.append((r * 72 * math.cos(math.radians(p["angle"])), r * 72 * math.sin(math.radians(p["angle"])), t))
    QT.append(T(XLAB, OY + math.sqrt(r * r - XM * XM), ABB[bare(t)], ha="right"))               # 고리의 가운데 선이 왼쪽 끝과 만나는 높이
QT.append(T(*qxy(RQ + 15 * PT, 45), "CAGE–DNase balance", ha="center", rotation=-45, rotation_mode="anchor", fontsize=FS))
letter(ov, BLET, H - .04, "b")
assert not [(p[2], q[2]) for i, p in enumerate(DOTS) for q in DOTS[:i] if math.hypot(p[0] - q[0], p[1] - q[1]) < DOTQ["ms"] + .3], "4분원의 점이 서로 겹친다"
def near(poly, pts, margin):
    """점들 가운데 볼록 사각형 poly에서 margin 안에 드는 것이 있는지."""
    c = poly.mean(axis=0); d = np.full(len(pts), np.inf)
    for i in range(len(poly)):
        p0, e = poly[i], poly[(i + 1) % len(poly)] - poly[i]; nrm = np.array([-e[1], e[0]]) / np.hypot(*e)
        if (c - p0) @ nrm < 0: nrm = -nrm
        d = np.minimum(d, (pts - p0) @ nrm)
    return bool((d > -margin).any())
fig.canvas.draw(); HITS = []
for tx in QT:
    box = text_box(tx, RD)
    for t in B14:
        a = np.radians(np.linspace(PL[t]["lo"], PL[t]["hi"], 200)); pts = np.c_[(OX + RC[t] * np.cos(a)) * fig.dpi, (OY + RC[t] * np.sin(a)) * fig.dpi]
        if near(box, pts, 2.5 * fig.dpi / 72): HITS.append((tx.get_text(), t))
assert not HITS, ("4분원의 글자가 점이나 95% CI 호에 닿는다", HITS)

# ---- 균형 축 공통
def bal_axis(ax, xlim, first, second, colours=True):
    ax.axvline(0, color=COL["CAGE"] if colours else MUTED, lw=.7, zorder=1); ax.axvline(90, color=COL["DNASE"] if colours else MUTED, lw=.7, zorder=1)
    ax.axvline(45, color=MUTED, lw=.6, ls=DASH, zorder=1)
    ax.set_xlim(*xlim); ax.set_xticks([0, 45, 90]); ax.set_xticklabels(["0°", "45°", "90°"]); dot_axis(ax, zero=False)
    for xv, s in ((0, first), (90, second)): ax.text(xv, 1.0, s, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=FSS, color=INK)
def dot(ax, p, y, xlim):
    assert xlim[0] < p["lo"] and p["hi"] < xlim[1], (p, xlim); ci_h(ax, p["lo"], p["hi"], y, INK); ax.plot([p["mean"]], [y], zorder=3, **MK_F(INK))

# ---- c: 열두 묶음
C12X0, C12W, BXL = 1.17, .95, (-9, 99)
axb = add_ax(fig, H, C12X0, CY0, C12W, CH12)
for i, g in enumerate(LIN12):
    dot(axb, B[g], i, BXL); axb.text(-.05, i, LN[g], transform=axb.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
axb.set_ylim(len(LIN12) - .5, -.5 - .06 / PITCH_C); bal_axis(axb, BXL, "CAGE", "DNase"); axb.set_xlabel("CAGE–DNase balance", fontsize=FS, color=INK, labelpad=2)
letter(ov, .05, YLET, "c")

# ---- d: 다섯 묶음 × 네 구성
DX0, DGAP, PITCH = 2.93, .17, .29; DW = (W - .10 - DX0 - 3 * DGAP) / 4; CH = len(G5) * PITCH + .08; CXL = (-25, 100)
LN_D = {**LN, "stromal": "Stromal/\nmesenchymal"}
HEAD2 = {"Predicted effects": "Predicted\neffects", "Predicted activity": "Predicted\nactivity", "Histone-mark effects": "Histone-mark\neffects", "Measured peaks": "Measured\npeaks"}
for j, (k, head, first, second) in enumerate(CONS):
    ax = add_ax(fig, H, DX0 + j * (DW + DGAP), CY0, DW, CH)
    ax.axhspan(G5.index("stromal") - .5, G5.index("stromal") + .5, color=BAND, lw=0, zorder=0)
    for i, g in enumerate(G5):
        dot(ax, C[k][g], i, CXL)
        if j == 0: ax.text(-.06, i, LN_D[g], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK, linespacing=.95)
    ax.set_ylim(len(G5) - .5, -.5 - .08 / PITCH); bal_axis(ax, CXL, first, second, colours=(k != "C"))
    ov.text(DX0 + j * (DW + DGAP), CY0 + CH + .22, HEAD2[head], fontsize=FS, color=INK, ha="left", va="bottom", linespacing=1.0)
ov.text(DX0 + (4 * DW + 3 * DGAP) / 2, CY0 - .33, "Balance between the two annotations", fontsize=FS, color=INK, ha="center", va="center")
letter(ov, C12X0 + C12W + .14, YLET, "d")

check_save(fig, "fig3")

# ------------------------------------------------------------------ 그림에 그린 값
NUM = {"sources": {"a_left": "e22_benchmark14/results/w04_measured.csv (alone, cond, cond_se, retained, q) and w04_map72.csv (se of alone)",
                   "a_right": "e18_cell_type_eqtl/results/s03_values.csv (models E and EQ, kind E, layer with the largest tau*)",
                   "b": "e22_benchmark14/results/w04_layers.csv (cage, dnase, phiD, phiD_se; three units per layer, mean of 20 resamples); heterogeneity from w04_summary.txt",
                   "c": "e22_benchmark14/results/w10_means.csv (set twelve, construction all) = e23_stromal_checks/results/x04_means.csv (E, twelve)",
                   "d": "e23_stromal_checks/results/x04_means.csv (model five), x04_contrasts.csv (stromal − mean of four, five), x04_within.csv"},
       "a_left": PA, "a_right": PB, "a_median_retained": MED, "a_retained_range": {"measured": [float(RA_.min()), float(RA_.max())], "eqtl": [float(RB_.min()), float(RB_.max())]},
       "b_definition": ("angle = CAGE-DNase balance = atan2(DNase tau*, CAGE tau*) in degrees; 0 = CAGE only, 90 = DNase only, 45 = equal; one ring per trait; "
                        "light bands group traits analysed in the same tissue group; distance from the centre carries no value; arcs = estimate ± 1.96 × s.e."),
       "b_ring_order_inner_to_outer": [dict(label=ABB[bare(t)], name=NAME[t]) for t in B14],
       "b_bands": [dict(tissue_group=LN[g], traits=[NAME[t] for t in B14 if PL[t]["group"] == g], shaded=(k % 2 == 0)) for k, (g, r0, r1) in enumerate(EDGE)],
       "b": {NAME[t]: PL[t] for t in B14}, "b_heterogeneity_of_balance": HET, "b_margins_in": dict(below_axis=YM, left_of_axis=XM, ring_pitch_pt=LWQ * 72),
       "row_order_c": [LN[g] for g in LIN12], "c": {LN[g]: B[g] for g in LIN12},
       "column_order_d": [h for _, h, *_ in CONS], "row_order_d": [LN[g] for g in G5], "d": {h: {LN[g]: C[k][g] for g in G5} for k, h, *_ in CONS},
       "d_stromal_minus_mean_of_other_four": {h: CON[k] for k, h, *_ in CONS}}
save_numbers("fig3", NUM)
print(f"saved {OUT / 'fig3.png'} ({W} x {H:.2f} in)"); print("median retained", MED, "ranges", RA_.min(), RA_.max(), RB_.min(), RB_.max())
print("b", {t: (round(PL[t]["angle"], 1), round(PL[t]["angle_se"], 1)) for t in B14}, "| YM", round(YM, 3), "ring pitch pt", round(LWQ * 72, 1), "| scatter", round(SQW, 3), "x", round(SQH, 3), "| labels", round(LABW, 3)); print("c", {LN[g]: (round(B[g]["mean"], 1), B[g]["n"]) for g in LIN12})
print("d", {h: {g: round(C[k][g]["mean"], 1) for g in G5} for k, h, *_ in CONS})
