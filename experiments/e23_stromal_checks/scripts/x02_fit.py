"""e23 x02: S-LDSC 적합. 주석과 LD 점수는 모두 기존 것이다. 실행기는 e22 w01_fit.py와 같다(xlib.runner).
 일 목록:
   A, Ap, B  = 다섯 묶음의 농축된 쌍 117개에 BM_<g>, BMp_<g>, A5_<g>
   C, C3     = 농축된 쌍 288개에 H34_<g>, H34K_<g>
   bench     = 14형질의 자기 묶음: Ap, C, C3는 14형질, B는 새 GWAS 여섯(나머지는 e22와 e11의 기존 적합을 읽는다)
   neg       = Z를 섞은 요약 통계 하나에 stromal의 다섯 모형
   all       = A, B, C, Ap, C3, bench, neg 순서로 모두
 단계 (python -I -X utf8 x02_fit.py check | prep | jobs | fit <A|Ap|B|C|C3|bench|neg|all> <k> <K>):
   check = 기존 적합 셋을 다시 돌려 계수와 delete 값이 같아야 한다(상대 차이 < 1e-9). 다르면 멈춘다.
   prep  = 음성 대조의 요약 통계를 만든다(Z를 섞는다, seed 20261224).
   fit   = 일 목록의 k번째 조각. 재실행 안전(npz가 있으면 건너뛴다). 빈 블록으로 실패한 적합은 .FAILED.txt로 남긴다.
 출력: exp3x/runs/<GWAS 또는 형질>__<모형>.npz (names, coef, part_delete, tot, intercept, h2_log, n_snp, sep), .log
"""
import sys, re, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from xlib import *
STAGE = sys.argv[1]; RUN.mkdir(parents=True, exist_ok=True)
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
def jobs_panel(cons): return [(r.id, f"{KIND[cons]}_{r.lineage}", panel_ss(r.id)) for r in pairs().itertuples() if r.lineage in GROUPS[cons]]
def jobs_bench(): return [(t, f"{KIND[cons]}_{OWN[t]}", SS[t]) for cons in NEWCONS for t in B14 if fit_path(t, cons, OWN[t]).parent == RUN]
def jobs_neg(): return [("NEG", f"{KIND[cons]}_stromal", NEG) for cons in NEWCONS]
JOBS = {c: (lambda c=c: jobs_panel(c)) for c in NEWCONS}; JOBS["bench"] = jobs_bench; JOBS["neg"] = jobs_neg
JOBS["all"] = lambda: [j for k in ("A", "B", "C", "Ap", "C3", "bench", "neg") for j in JOBS[k]()]
if STAGE == "jobs":
    for k, f in JOBS.items():
        j = f(); P(f"{k}: {len(j)}개, 이미 있는 것 {sum((RUN/f'{t}__{m}.npz').exists() for t, m, _ in j)}개, 실패 표시 {sum((RUN/f'{t}__{m}.FAILED.txt').exists() for t, m, _ in j)}개")
    sys.exit(0)
if STAGE == "prep":
    src = neg_source(); NEG.parent.mkdir(parents=True, exist_ok=True)
    if not NEG.exists():
        d = pd.read_csv(panel_ss(src), sep="\t"); d["Z"] = np.random.default_rng(SEED).permutation(d.Z.to_numpy()); d.to_csv(NEG, sep="\t", index=False, compression="gzip")
    P(f"음성 대조: {src}의 Z를 섞음 → {NEG}"); (RES/"x02_prep.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
run = runner()
if STAGE == "check":
    T = XX/"test"; T.mkdir(parents=True, exist_ok=True); worst = 0; src = neg_source()
    for name, ss, model, old in [("(가) 키(새 GWAS) BM_stromal — e22", SS["N_HEIGHT"], "BM_stromal", W/"runs"/"N_HEIGHT__BM_stromal.npz"),
                                 ("(나) 골밀도 A5_stromal — e11", SS["BMD"], "A5_stromal", L3/"runs"/"BMD__A.npz"),
                                 (f"(다) 패널 {src} T3all_stromal — e20", panel_ss(src), "T3all_stromal", U/"runs"/f"{src}__T3all_stromal.npz")]:
        a = run(ss, model, T/("CHECK_" + re.sub(r"\W+", "_", name))); b = np.load(old); assert list(a["names"]) == list(b["names"])
        d1, d2 = rel(a["coef"], b["coef"]), rel(a["part_delete"], b["part_delete"]); worst = max(worst, d1, d2); P(f"확인: {name} — 계수 상대 차이 {d1:.1e}, delete 값 {d2:.1e}")
    assert worst < 1e-9, "재현 실패 — 멈춘다"; P("통과"); (RES/"x02_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
if STAGE == "fit":
    which, k, K = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); jobs = JOBS[which]()[k::K]; t0 = time.time(); nf = 0; new = 0
    assert which not in ("neg", "all") or NEG.exists(), "x02_fit.py prep을 먼저 돌린다"
    for i, (t, m, ss) in enumerate(jobs):
        out = RUN/f"{t}__{m}"; fail = Path(f"{out}.FAILED.txt")
        if fail.exists(): nf += 1; continue
        new += not Path(f"{out}.npz").exists()
        try: run(ss, m, out)
        except EmptyBlock as e: fail.write_text(str(e), encoding="utf-8"); nf += 1
        if (i + 1) % 5 == 0 or i + 1 == len(jobs):
            (XX/f"STATUS_x02_{which}_{k}of{K}.txt").write_text(f"[{i + 1}/{len(jobs)}] {t} {m} ({(time.time() - t0) / 60:.1f}분, 실패 {nf})", encoding="utf-8")
    P(f"fit {which} 조각 {k}/{K}: {len(jobs)}개 끝(새로 적합 {new}개), 실패 {nf}개, {(time.time() - t0) / 60:.1f}분"); (RES/f"x02_fit_{which}_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
