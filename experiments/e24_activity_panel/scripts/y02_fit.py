"""e24 y02: S-LDSC 적합. 주석과 LD 점수는 모두 기존 것이다. 실행기는 e22 w01_fit.py와 같다(ylib.runner).
 일 목록:
   EAb  = 다섯 묶음의 농축된 쌍 117개에 EAb_<g> (효과 세 층위 + 활성 네 구간 × 세 층위)
   HL10 = 같은 쌍에 HL10_<g> (활성을 맞춘 반분)
   neg  = Z를 섞은 요약 통계 하나에 EAb_stromal, HL10_stromal
   all  = HL10, EAb, neg 순서로 모두
 단계 (python -I -X utf8 y02_fit.py check | prep | jobs | fit <EAb|HL10|neg|all> <k> <K>):
   check = 기존 적합 둘(골밀도의 EAb_stromal, HL10_stromal)을 다시 돌려 계수와 delete 값이 같아야 한다(상대 차이 < 1e-9). 다르면 멈춘다.
   prep  = 음성 대조의 요약 통계를 만든다(Z를 섞는다, seed 20261225).
   fit   = 일 목록의 k번째 조각. 재실행 안전(npz가 있으면 건너뛴다). 빈 블록으로 실패한 적합은 .FAILED.txt로 남긴다.
 출력: exp3y/runs/<GWAS>__<모형>.npz (names, coef, part_delete, tot, intercept, h2_log, n_snp, sep), .log
"""
import sys, re, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from ylib import *
STAGE = sys.argv[1]; RUN.mkdir(parents=True, exist_ok=True)
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
JOBS = {k: (lambda k=k: [(i, f"{k}_{g}", panel_ss(i)) for i, g in pairs5()]) for k in ("EAb", "HL10")}
JOBS["neg"] = lambda: [("NEG", f"{k}_stromal", NEG) for k in ("EAb", "HL10")]; JOBS["all"] = lambda: [j for k in ("HL10", "EAb", "neg") for j in JOBS[k]()]
if STAGE == "jobs":
    for k, f in JOBS.items():
        j = f(); P(f"{k}: {len(j)}개, 이미 있는 것 {sum((RUN/f'{t}__{m}.npz').exists() for t, m, _ in j)}개, 실패 표시 {sum((RUN/f'{t}__{m}.FAILED.txt').exists() for t, m, _ in j)}개")
    sys.exit(0)
if STAGE == "prep":
    src = neg_source(); NEG.parent.mkdir(parents=True, exist_ok=True)
    if not NEG.exists():
        d = pd.read_csv(panel_ss(src), sep="\t"); d["Z"] = np.random.default_rng(SEED).permutation(d.Z.to_numpy()); d.to_csv(NEG, sep="\t", index=False, compression="gzip")
    P(f"음성 대조: {src}의 Z를 섞음 → {NEG}"); (RES/"y02_prep.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
run = runner()
if STAGE == "check":
    T = YY/"test"; T.mkdir(parents=True, exist_ok=True); worst = 0; bmd = F3/"sumstats"/"BMD.sumstats.gz"                     # 골밀도의 요약 통계는 e22(w01_fit.py), e16(q02_sldsc.py)과 같은 파일이다
    for name, model, old in [("(가) 골밀도 EAb_stromal — e22", "EAb_stromal", W/"runs"/"BMD__EAb_stromal.npz"), ("(나) 골밀도 HL10_stromal — e16", "HL10_stromal", Q3/"runs"/"BMD__HL10.npz")]:
        a = run(bmd, model, T/("CHECK_" + re.sub(r"\W+", "_", name))); b = np.load(old); assert list(a["names"]) == list(b["names"])
        d1, d2 = rel(a["coef"], b["coef"]), rel(a["part_delete"], b["part_delete"]); worst = max(worst, d1, d2); P(f"확인: {name} — 계수 상대 차이 {d1:.1e}, delete 값 {d2:.1e}")
    assert worst < 1e-9, "재현 실패 — 멈춘다"; P("통과"); (RES/"y02_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
if STAGE == "fit":
    which, k, K = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); jobs = JOBS[which]()[k::K]; t0 = time.time(); nf = 0; new = 0
    assert which not in ("neg", "all") or NEG.exists(), "y02_fit.py prep을 먼저 돌린다"
    for i, (t, m, ss) in enumerate(jobs):
        out = RUN/f"{t}__{m}"; fail = Path(f"{out}.FAILED.txt")
        if fail.exists(): nf += 1; continue
        new += not Path(f"{out}.npz").exists()
        try: run(ss, m, out)
        except EmptyBlock as e: fail.write_text(str(e), encoding="utf-8"); nf += 1
        if (i + 1) % 5 == 0 or i + 1 == len(jobs):
            (YY/f"STATUS_y02_{which}_{k}of{K}.txt").write_text(f"[{i + 1}/{len(jobs)}] {t} {m} ({(time.time() - t0) / 60:.1f}분, 실패 {nf})", encoding="utf-8")
    P(f"fit {which} 조각 {k}/{K}: {len(jobs)}개 끝(새로 적합 {new}개), 실패 {nf}개, {(time.time() - t0) / 60:.1f}분"); (RES/f"y02_fit_{which}_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
