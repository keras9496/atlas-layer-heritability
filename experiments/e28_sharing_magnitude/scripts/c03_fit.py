"""e28 c03: S-LDSC 적합 — SPx_<g> (갈래 × 효과 크기 두 구간의 여섯 칸; 탐색 분석). 실행기는 e26 alib.runner와 같은 clib.runner.
 일 목록 (e26에서 SPb를 맞춘 쌍과 같다):
   bench = 14형질 × 다섯 묶음 70개
   panel = 농축된 쌍이 하나라도 있는 GWAS 66개 × 열두 묶음 792개
   all   = bench, panel 순서로 모두 (862개)
 단계 (python -I -X utf8 c03_fit.py check | jobs | fit <bench|panel|all> <k> <K>):
   check = 기존 SPb 적합 둘(N_HEIGHT의 SPb_stromal, T064의 SPb_stromal; exp4a)을 다시 돌려 계수와 delete 값이 같아야 한다(상대 차이 < 1e-9). 다르면 멈춘다.
   fit   = 일 목록의 k번째 조각. 재실행 안전(npz가 있으면 건너뛴다). 빈 블록으로 실패한 적합은 .FAILED.txt로 남긴다.
 출력: exp4c/runs/<GWAS>__SPx_<g>.npz (names, coef, part_delete, tot, intercept, h2_log, n_snp, sep), .log
"""
import sys, re, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from clib import *
STAGE = sys.argv[1]; RUN.mkdir(parents=True, exist_ok=True)
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
JOBS = {"bench": lambda: [(t, f"SPx_{g}", SS14[t]) for t in B14 for g in FIVE],
        "panel": lambda: [(i, f"SPx_{g}", panel_ss(i)) for i, g in grid()]}
JOBS["all"] = lambda: [j for k in ("bench", "panel") for j in JOBS[k]()]
if STAGE == "jobs":
    for k, f in JOBS.items():
        j = f(); assert all(Path(s).exists() for _, _, s in j), "요약 통계가 없다"
        P(f"{k}: {len(j)}개, 이미 있는 것 {sum((RUN/f'{t}__{m}.npz').exists() for t, m, _ in j)}개, 실패 표시 {sum((RUN/f'{t}__{m}.FAILED.txt').exists() for t, m, _ in j)}개")
    (RES/"c03_jobs.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
run = runner()
if STAGE == "check":
    T = CC/"test"; T.mkdir(parents=True, exist_ok=True); worst = 0
    for name, i, ss in [("(가) N_HEIGHT SPb_stromal — 4a", "N_HEIGHT", SS14["N_HEIGHT"]), ("(나) T064 SPb_stromal — 4a", "T064", panel_ss("T064"))]:
        a = run(ss, "SPb_stromal", T/("CHECK_" + re.sub(r"\W+", "_", name))); b = np.load(AA/"runs"/f"{i}__SPb_stromal.npz"); assert list(a["names"]) == list(b["names"])
        d1, d2 = rel(a["coef"], b["coef"]), rel(a["part_delete"], b["part_delete"]); worst = max(worst, d1, d2); P(f"확인: {name} — 계수 상대 차이 {d1:.1e}, delete 값 {d2:.1e}")
    assert worst < 1e-9, "재현 실패 — 멈춘다"; P("통과"); (RES/"c03_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
assert STAGE == "fit"
which, k, K = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); jobs = JOBS[which]()[k::K]; t0 = time.time(); nf = 0; new = 0
for i, (t, m, ss) in enumerate(jobs):
    out = RUN/f"{t}__{m}"; fail = Path(f"{out}.FAILED.txt")
    if fail.exists(): nf += 1; continue
    new += not Path(f"{out}.npz").exists()
    try: run(ss, m, out)
    except EmptyBlock as e: fail.write_text(str(e), encoding="utf-8"); nf += 1
    if (i + 1) % 5 == 0 or i + 1 == len(jobs):
        (CC/f"STATUS_c03_{which}_{k}of{K}.txt").write_text(f"[{i + 1}/{len(jobs)}] {t} {m} ({(time.time() - t0) / 60:.1f}분, 실패 {nf})", encoding="utf-8")
P(f"fit {which} 조각 {k}/{K}: {len(jobs)}개 끝(새로 적합 {new}개), 실패 {nf}개, {(time.time() - t0) / 60:.1f}분"); (RES/f"c03_fit_{which}_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
