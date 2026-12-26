# -*- coding: utf-8 -*-
"""그림 3–6과 보충 그림 S4의 공용 모듈: 결과 폴더, 갈래 색, 이름과 순서, 기호, 인치 단위 배치, 점검 후 저장.
 결과 파일의 자리와 층위 색·이름은 common.py, 열지도의 발산 색(올리브–남보라)은 taumap.py의 것을 쓴다.
 글자는 Arial 7 pt(작은 글자 6.5 pt), 패널 기호는 9 pt 굵게, 그림 폭은 7.2 in이다.
 갈래 = DNase 효과 주석의 SNP을 그 효과가 상위 5%에 드는 조직 묶음 수로 가른 것: 1–3개(Sp), 4–7개(Md), 8–12개(Sh).
   색은 진홍, 밝은 회색, 청록이다. DNase의 주황, 열지도의 두 극과 구별되게 골랐다. 함께 놓이는 색끼리의 최소 색 차이(OKLab ΔE × 100):
   그림 5(갈래 셋 + 열지도 두 극) 정상 색각 15.0, 색각 이상 8.6; 그림 6(CAGE, DNase, Sp, Sh) 16.8, 14.1.
   밝은 회색은 흰 바탕과의 대비가 3:1 아래여서 축 눈금과 풀이로 읽는다.
"""
import json, math
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex, to_rgb
from common import R as _R, COL, LN, LIN12, TN, INK, MUTED, GRID
from taumap import TAUMAP, POS_HEX, NEG_HEX

OUT = Path(__file__).resolve().parent / "out"; OUT.mkdir(parents=True, exist_ok=True)
E18, E22, E23, E25, E26, E27 = (_R / s / "results" for s in ("e18_cell_type_eqtl", "e22_benchmark14", "e23_stromal_checks", "e25_layer_generality",
                                                             "e26_tissue_specificity", "e27_external_replication"))
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                     "pdf.fonttype": 42, "axes.unicode_minus": True})
from matplotlib import _mathtext as _mt
def _xheight_from_glyph(self, fontname, fontsize, dpi):
    """matplotlib는 PCLT 표가 있는 글꼴(Arial)의 x-height를 약 1.9배 크게 계산한다 → 위·아래첨자가 어긋난다. 'x' 글자 높이를 재서 쓴다."""
    return self.get_metrics(fontname, matplotlib.rcParams["mathtext.default"], "x", fontsize, dpi).iceberg
_mt.TruetypeFonts.get_xheight = _xheight_from_glyph

W, FS, FSS, FS_LET, Z = 7.2, 7.0, 6.5, 9, 1.96
TAU = r"$\tau$*"; DTAU = r"$\Delta\tau$*"

# ------------------------------------------------------------------ 색
CLS = {"Sp": "#a3214f", "Md": "#b8b2ac", "Sh": "#189a94"}                # 갈래: 1–3개, 4–7개, 8–12개 조직 묶음
assert to_hex(TAUMAP(0.0)) == NEG_HEX and to_hex(TAUMAP(1.0)) == POS_HEX, (to_hex(TAUMAP(0.0)), to_hex(TAUMAP(1.0)))
BAND = "#f3f3f1"

# ------------------------------------------------------------------ 이름과 순서
G11 = [g for g in LIN12 if g != "neural_cells"]                           # 합친 값에 들어가는 11개 묶음(쌍 ≥ 8)
G5 = ["CNS_tissue", "myeloid", "lymphoid", "liver", "stromal"]
ABB = {"AD": "AD", "MONO": "Monocytes", "EA": "EA", "SCZ": "SCZ", "BIP": "BIP", "NEURO": "Neuroticism", "BMI": "BMI", "IBD": "IBD", "RA": "RA",
       "LDL": "LDL", "HEIGHT": "Height", "BMD": "BMD", "NEUT": "Neutrophils", "TC": "Total chol."}
B14 = ["EA", "N_SCZ", "N_BIP", "NEURO", "N_BMI", "N_AD", "MONO", "NEUT", "IBD", "RA", "N_LDL", "TC", "N_HEIGHT", "BMD"]   # 14형질(예상 조직 묶음의 순서)
B14_GROUPS = [("CNS_tissue", 5), ("myeloid", 3), ("lymphoid", 2), ("liver", 2), ("stromal", 2)]
def bare(t): return t[2:] if t.startswith("N_") else t
NAME = {t: TN[bare(t)] for t in B14}

# ------------------------------------------------------------------ 기호
def tint(c, a=.45): r, g, b = to_rgb(c); return to_hex((1 - a + a * r, 1 - a + a * g, 1 - a + a * b))
def MK_O(c, ms=2.9, marker="o"): return dict(marker=marker, ms=ms, mfc="white", mec=c, mew=.9, ls="none")      # 빈 기호
def MK_F(c, ms=3.8, marker="o"): return dict(marker=marker, ms=ms, mfc=c, mec="white", mew=.5, ls="none")      # 채운 기호
def ci_h(ax, lo, hi, y, c, lw=.9, z=2): ax.plot([lo, hi], [y, y], color=c, lw=lw, solid_capstyle="butt", zorder=z)
def ci_v(ax, x, lo, hi, c, lw=.9, z=2): ax.plot([x, x], [lo, hi], color=c, lw=lw, solid_capstyle="butt", zorder=z)

# ------------------------------------------------------------------ 축과 겹쳐 그리는 판
def new_fig(H):
    """폭 W, 높이 H(인치)의 그림과, 그림 전체를 인치 좌표로 덮는 판(패널 기호와 풀이를 여기에 그린다)."""
    fig = plt.figure(figsize=(W, H))
    ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.axis("off"); ov.set_zorder(5)
    return fig, ov
def add_ax(fig, H, x0, y0, w, h): return fig.add_axes([x0 / W, y0 / H, w / W, h / H])
def dot_axis(ax, xlabel=None, zero=True, left=False):
    """점·구간 그림의 축: 위·오른쪽(·왼쪽) 테두리 없음, 0 기준선은 가는 실선."""
    for s in ("top", "right") + (() if left else ("left",)): ax.spines[s].set_visible(False)
    for s in ("bottom",) + (("left",) if left else ()): ax.spines[s].set_color(MUTED); ax.spines[s].set_linewidth(.6)
    ax.tick_params(labelsize=FS, length=2.5, width=.6, color=MUTED, labelcolor=INK, pad=2)
    if not left: ax.set_yticks([])
    if zero: ax.axvline(0, color=MUTED, lw=.6, zorder=1)
    if xlabel: ax.set_xlabel(xlabel, fontsize=FS, color=INK, labelpad=2, math_fontfamily="stixsans")
def letter(ov, x, y, s): ov.text(x, y, s, fontsize=FS_LET, fontweight="bold", ha="left", va="top", color=INK)
def key(ov, fig, x, y, style, s, size=FSS):
    """기호 풀이 한 칸: 기호 + 먹색 글자. 다음 칸이 시작할 x를 돌려준다."""
    ov.plot([x + .05], [y], clip_on=False, **style); t = ov.text(x + .14, y, s, fontsize=size, color=INK, ha="left", va="center", math_fontfamily="stixsans")
    fig.canvas.draw(); return x + .14 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + .16

# ------------------------------------------------------------------ 점검 후 저장
def _box(t, rd):
    """글자 상자의 네 꼭짓점(화면 좌표). 돌린 글자는 돌린 사각형으로 잰다."""
    rot = t.get_rotation() % 360
    if rot % 90 == 0:
        e = matplotlib.text.Text.get_window_extent(t, rd); return np.array([[e.x0, e.y0], [e.x1, e.y0], [e.x1, e.y1], [e.x0, e.y1]])
    assert t.get_rotation_mode() == "anchor", ("돌린 글자의 상자를 잴 수 없다", t.get_text())
    t.set_rotation(0); e = matplotlib.text.Text.get_window_extent(t, rd); t.set_rotation(rot)
    a = np.asarray(t.get_transform().transform(t.get_unitless_position()), float); th = math.radians(rot)
    Rm = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    return (np.array([[e.x0, e.y0], [e.x1, e.y0], [e.x1, e.y1], [e.x0, e.y1]]) - a) @ Rm.T + a
def _sep(p, q):
    """두 볼록 사각형이 떨어져 있으면 True (분리축 판정)."""
    for poly in (p, q):
        for i in range(4):
            e = poly[(i + 1) % 4] - poly[i]; n = np.array([-e[1], e[0]]); a, b = p @ n, q @ n
            if a.max() <= b.min() + 1e-6 or b.max() <= a.min() + 1e-6: return True
    return False
def check_save(fig, name):
    """글자가 그림 밖으로 나가지 않는지, 크기·색 규칙, 글자끼리 겹침을 점검하고 PNG(300 dpi)·PDF로 저장한다."""
    fig.canvas.draw(); rd = fig.canvas.get_renderer(); fb = fig.bbox
    ts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    bx = [(t, _box(t, rd)) for t in ts]
    out = [t.get_text() for t, b in bx if b[:, 0].min() < fb.x0 or b[:, 0].max() > fb.x1 or b[:, 1].min() < fb.y0 or b[:, 1].max() > fb.y1]
    assert not out, ("그림 밖으로 나간 글자", out)
    bad = [(t.get_text(), t.get_fontsize()) for t in ts if not (6.5 <= t.get_fontsize() <= 7 or (t.get_fontsize() == FS_LET and t.get_fontweight() == "bold"))]
    assert not bad, ("글자 크기", bad)
    assert all(to_hex(t.get_color()) in (INK, MUTED) for t in ts), "글자 색은 먹색·회색만"
    ovl = [(a.get_text(), b.get_text()) for i, (a, p) in enumerate(bx) for b, q in bx[i + 1:] if not _sep(p, q)]
    assert not ovl, ("겹친 글자", ovl)
    import re
    hy = [t.get_text() for t in ts if re.search(r"(?<![A-Za-z0-9])-\s?\d", t.get_text())]
    assert not hy, ("숫자 앞 빼기표는 U+2212", hy)
    fig.savefig(OUT / f"{name}.png", dpi=300); fig.savefig(OUT / f"{name}.pdf"); plt.close(fig)
def save_numbers(name, d): (OUT / f"numbers_{name}.json").write_text(json.dumps(d, indent=1, default=float, ensure_ascii=False), encoding="utf-8")
def one(df, **kw):
    """조건에 맞는 줄이 꼭 하나일 때 그 줄(None은 빈 값)."""
    m = np.ones(len(df), bool)
    for k, v in kw.items(): m &= (df[k].isna() if v is None else (df[k] == v)).to_numpy()
    r = df[m]; assert len(r) == 1, (kw, len(r)); return r.iloc[0]
