# -*- coding: utf-8 -*-
"""Figure 6 — 패널 밖 외부 GWAS 16개(Million Veteran Program)에서 본 네 명제 R1, R2, R3a, R3b (e27).
 a 층위: 패널(11개 묶음을 합친 값, 246쌍; 열두 묶음 모형)과 외부 GWAS(농축된 52쌍, GWAS 10개) — CAGE, DNase.
   왼쪽 = 활성 구간을 넣기 전(빈 점; N)과 넣은 뒤(채운 점; M)의 τ*, 가운데 = 유지율 R = M / N, 오른쪽 = 활성을 맞춘 두 절반의 차이 Δτ*. 가로 구간 = 양측 95% CI.
   R1 = DNase의 M과 Δ, R2 = R과 Δ의 DNase − CAGE.
 b 갈래: 외부 GWAS 16개 — 왼쪽(R3a) = 1–3개 갈래(Sp)의 예상 묶음 − 나머지 묶음 q, 오른쪽(R3b) = 8–12개 갈래(Sh)의 12개 묶음 평균 q. 가로 구간 = 양측 95% CI.
   혈소판 수(예상 묶음 myeloid)는 e27의 규칙대로 왼쪽 평균에 들어가지 않는다(빈 점). 맨 아래 마름모 = GWAS 평균(왼쪽 15개, 오른쪽 16개).
   줄 순서 = 첫 예상 묶음의 순서. 옅은 띠 = 첫 예상 묶음이 같은 GWAS(하나 걸러).
 자료: e25_layer_generality/results/z05_supplementary.csv; e27_external_replication/results/b02_tests.csv, b02_r3_gwas.csv.
 결과 파일만 읽는다. 새 적합 없음.
실행: python figures/fig6.py      (저장소 뿌리에서; 모두 한 번에는 python figures/make_figures.py)
출력: figures/out/fig6.png, fig6.pdf, numbers_fig6.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from panels import *

ZS = pd.read_csv(E25 / "z05_supplementary.csv"); ZT = ZS[ZS.set == "twelve"]
T = pd.read_csv(E27 / "b02_tests.csv"); G = pd.read_csv(E27 / "b02_r3_gwas.csv")
LAYS = ["CAGE", "DNASE"]; LAB = {"CAGE": "CAGE", "DNASE": "DNase"}

# ------------------------------------------------------------------ 자료
def zt(l, s): r = one(ZT, layer=l, group=None, stat=s); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), n_pairs=int(r.n_pairs), n_groups=int(r.n_groups))
T1 = T[(T.test == "R1R2") & (T.set == "all enriched (primary)")]
def ex(l, s): r = one(T1, layer=l, stat=s); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), p_one_sided=float(r.p_one_sided), n_pairs=(None if pd.isna(r.n_pairs) else int(r.n_pairs)))
COH = [("106-GWAS panel (246 pairs)", {l: dict(N=zt(l, "N"), M=zt(l, "M"), R=zt(l, "R"), D=zt(l, "Delta")) for l in LAYS}),
       ("External MVP (52 pairs)", {l: dict(N=ex(l, "N"), M=ex(l, "M"), R=ex(l, "R"), D=ex(l, "D")) for l in LAYS})]
dp, xp = COH[0][1], COH[1][1]
assert dp["DNASE"]["M"]["n_pairs"] == 246 and xp["DNASE"]["M"]["n_pairs"] == 52
assert [round(dp[l][s]["est"], 2) for l in LAYS for s in ("R", "D")] == [0.10, -0.01, 0.94, 0.68] and [round(xp[l][s]["est"], 2) for l in LAYS for s in ("R", "D")] == [0.33, 0.27, 0.90, 0.39]
DIFF = {"R": ex("DNASE − CAGE", "R difference"), "D": ex("DNASE − CAGE", "D difference")}
def r3(set_, stat): r = one(T[T.test == "R3"], set=set_, stat=stat); return dict(est=float(r.estimate), se=float(r.se), lo=float(r.ci_lo), hi=float(r.ci_hi), p_one_sided=float(r.p_one_sided), n=int(r.n_gwas), n_positive=int(r.n_positive))
MEAN = {"Sp": r3("primary: 15 non-myeloid", "d(q_Sp)"), "Sh": r3("all 16", "mean12(q_Sh)")}
assert round(MEAN["Sp"]["est"], 2) == 1.72 and round(MEAN["Sh"]["est"], 2) == 2.40 and MEAN["Sp"]["lo"] < 0 < MEAN["Sp"]["hi"] and MEAN["Sh"]["lo"] > 0
G = G.set_index("key"); assert len(G) == 16 and int(G.in_primary.sum()) == 15 and list(G.index[~G.in_primary]) == ["X20"]
assert abs(G.d_q_Sp[G.in_primary].mean() - MEAN["Sp"]["est"]) < 1e-6 and abs(G.mean12_q_Sh.mean() - MEAN["Sh"]["est"]) < 1e-6          # 마름모 = 줄의 단순 평균
EXP_NAME = {"CNS_tissue": "brain tissue", "lymphoid": "lymphoid", "liver": "liver", "adipose": "adipose", "GI": "gastrointestinal", "cardiovascular": "cardiovascular",
            "stromal": "stromal", "epithelial_barrier": "epithelial", "myeloid": "myeloid"}
ORDER_G = ["CNS_tissue", "lymphoid", "liver", "GI", "cardiovascular", "stromal", "epithelial_barrier"]                                  # 첫 예상 묶음의 순서(그림 1b의 열 순서)
first = G.expected.str.split(",").str[0]
PRIM = [k for g in ORDER_G for k in G.index[(first == g) & G.in_primary]]; assert len(PRIM) == 15
def expl(k): s = ", ".join(EXP_NAME[g] for g in G.expected[k].split(",")); return s[0].upper() + s[1:]
ROWS = [(k, float(i)) for i, k in enumerate(PRIM)] + [("X20", 15.6)]; YM = 17.2

# ------------------------------------------------------------------ 배치 (인치)
PITCH = .2
BY0 = .46; BH = (YM + .7 + .6) * PITCH; BTOP = BY0 + BH
AY0 = BTOP + 1.00; AYL = (5.95, -.75); AH = (AYL[0] - AYL[1]) * PITCH; ATOP = AY0 + AH
H = ATOP + .50
fig, ov = new_fig(H)

# ---- a
A0, AW, AG = 1.62, 1.70, .18
SPEC = [("NM", (-.18, 1.38), [0, .5, 1], TAU + " without and with activity bins"), ("R", (-.18, 1.16), [0, .5, 1], "Retained fraction of " + TAU), ("D", (-.42, 1.02), [-.4, 0, .4, .8], DTAU + " between matched halves")]
YROW = {}
for b, (name, _) in enumerate(COH):
    y0 = b * 3.3; ov.text(.06, AY0 + (AYL[0] - y0) * PITCH, name, fontsize=FS, color=INK, ha="left", va="center")
    for j, l in enumerate(LAYS): YROW[(b, l)] = y0 + 1.0 + j
for k, (what, xl, ticks, xlabel) in enumerate(SPEC):
    ax = add_ax(fig, H, A0 + k * (AW + AG), AY0, AW, AH)
    for b, (name, V) in enumerate(COH):
        ax.plot([0, 0], [b * 3.3 + .45, b * 3.3 + 2.55], color=MUTED, lw=.6, zorder=1, solid_capstyle="butt")
        if what == "R": ax.plot([1, 1], [b * 3.3 + .45, b * 3.3 + 2.55], color=GRID, lw=.6, zorder=.8, solid_capstyle="butt")   # 유지율 1 = 모두 남음
        for l in LAYS:
            y = YROW[(b, l)]; c = COL[l]
            for stat, sty, dy in ((("N", MK_O(c), -.17), ("M", MK_F(c), .17)) if what == "NM" else ((what, MK_F(c), 0.0),)):
                p = V[l][stat]; assert xl[0] < p["lo"] and p["hi"] < xl[1], (what, name, l, stat)
                ci_h(ax, p["lo"], p["hi"], y + dy, c); ax.plot([p["est"]], [y + dy], zorder=3, **sty)
            if k == 0: ax.text(-.04, y, LAB[l], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=FS, color=INK)
    ax.set_xlim(*xl); ax.set_ylim(*AYL); ax.set_xticks(ticks); ax.set_xticklabels([f"{v:g}".replace("-", "−") for v in ticks]); dot_axis(ax, xlabel, zero=False)
letter(ov, .06, H - .04, "a")
x = key(ov, fig, A0 - .02, ATOP + .16, MK_O(INK), "effect annotations only"); key(ov, fig, x, ATOP + .16, MK_F(INK), "with activity bins")

# ---- b
NX, EX = 1.56, 1.66                                          # GWAS 이름의 오른쪽 끝, 예상 묶음 글자의 왼쪽 끝
P0, PW, PG = 3.06, 1.94, .18
COLS = [("Sp", "d_q_Sp", (-15.5, 24.5), [-10, 0, 10, 20], "Expected − other tissue groups ($q$)", "effect SNPs in 1–3 groups"),
        ("Sh", "mean12_q_Sh", (-8.0, 12.0), [-5, 0, 5, 10], "Mean of 12 tissue groups ($q$)", "effect SNPs in 8–12 groups")]
YL = (YM + .7, -.6)
bands = []                                                   # 첫 예상 묶음이 같은 줄을 하나 걸러 옅은 띠로
for g in ORDER_G:
    ys = [y for k, y in ROWS if k in PRIM and first[k] == g]; bands.append((min(ys) - .5, max(ys) + .5))
for k, (c, col, xl, ticks, xlabel, keylab) in enumerate(COLS):
    ax = add_ax(fig, H, P0 + k * (PW + PG), BY0, PW, BH)
    for j, (y0, y1) in enumerate(bands):
        if j % 2 == 0: ax.axhspan(y0, y1, color=BAND, lw=0, zorder=0)
    for y in (14.8, 16.4): ax.axhline(y, color=GRID, lw=.6, zorder=.5)
    for key_, y in ROWS:
        est, se = float(G.loc[key_, col]), float(G.loc[key_, col + "_se"]); lo, hi = est - Z * se, est + Z * se; assert xl[0] < lo and hi < xl[1], (c, key_)
        out = (c == "Sp" and key_ == "X20")                                                                   # 왼쪽 평균에 들어가지 않는 줄
        ci_h(ax, lo, hi, y, CLS[c]); ax.plot([est], [y], zorder=3, **(MK_O(CLS[c]) if out else MK_F(CLS[c])))
    m = MEAN[c]; ci_h(ax, m["lo"], m["hi"], YM, CLS[c], lw=1.3); ax.plot([m["est"]], [YM], zorder=3, **MK_F(CLS[c], ms=4.6, marker="D"))
    ax.set_xlim(*xl); ax.set_ylim(*YL); ax.set_xticks(ticks); ax.set_xticklabels([f"{v:g}".replace("-", "−") for v in ticks]); dot_axis(ax, xlabel)
    key(ov, fig, P0 + k * (PW + PG) - .02, BTOP + .14, MK_F(CLS[c]), keylab)
def ypos(y): return BY0 + (YL[0] - y) * PITCH
for key_, y in ROWS:
    ov.text(NX, ypos(y), G.trait[key_], fontsize=FS, color=INK, ha="right", va="center"); ov.text(EX, ypos(y), expl(key_), fontsize=FSS, color=MUTED, ha="left", va="center")
ov.text(NX, ypos(YM), "Mean across GWAS", fontsize=FS, color=INK, ha="right", va="center")
ov.text(EX, BTOP + .14, "Expected tissue groups", fontsize=FSS, color=MUTED, ha="left", va="center")
letter(ov, .06, BTOP + .46, "b")

check_save(fig, "fig6")

# ------------------------------------------------------------------ 그림에 그린 값
PER = {G.trait[k]: dict(key=k, expected=expl(k), in_left_mean=bool(G.in_primary[k]), n_enriched_groups=int(G.n_enriched[k]),
                        d_q_Sp=float(G.d_q_Sp[k]), d_q_Sp_se=float(G.d_q_Sp_se[k]), mean12_q_Sh=float(G.mean12_q_Sh[k]), mean12_q_Sh_se=float(G.mean12_q_Sh_se[k])) for k, _ in ROWS}
ci_cross = [G.trait[k] for k in PRIM if (G.d_q_Sp[k] - Z * G.d_q_Sp_se[k]) > 0]
NUM = {"sources": {"a_panel": "e25_layer_generality/results/z05_supplementary.csv, set == 'twelve', pooled rows (N, M, R, Delta; 11 groups, 246 pairs)",
                   "a_external": "e27_external_replication/results/b02_tests.csv, test R1R2, set 'all enriched (primary)' (N, M, R, D; 52 pairs in 10 GWAS)",
                   "b": "e27_external_replication/results/b02_r3_gwas.csv (d_q_Sp, mean12_q_Sh with SE; interval = estimate ± 1.96 SE); means from b02_tests.csv, test R3"},
       "a": {name: V for name, V in COH}, "a_external_DNase_minus_CAGE": DIFF,
       "b_row_order": [G.trait[k] for k, _ in ROWS], "b": PER, "b_mean": MEAN,
       "b_left_positive": int((G.d_q_Sp[G.in_primary] > 0).sum()), "b_left_ci_above_zero": ci_cross, "b_right_positive": int((G.mean12_q_Sh > 0).sum()),
       "verdicts": {r.stat: r.verdict for r in T[T.test == "verdict"].itertuples()}, "colours": {"CAGE": COL["CAGE"], "DNase": COL["DNASE"], "1–3 groups": CLS["Sp"], "8–12 groups": CLS["Sh"]}}
save_numbers("fig6", NUM)
print(f"saved {OUT / 'fig6.png'} ({W} x {H:.2f} in)"); print("rows", [G.trait[k] for k, _ in ROWS]); print("left CI above zero:", ci_cross)
print("means", {k: (round(v["est"], 2), round(v["lo"], 2), round(v["hi"], 2)) for k, v in MEAN.items()})
