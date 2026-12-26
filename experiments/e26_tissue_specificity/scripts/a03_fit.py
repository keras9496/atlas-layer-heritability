"""e26 a03: S-LDSC 적합. 실행기는 e22 w01_fit.py, e24, e25와 같다(alib.runner).
 일 목록:
   EAbL  = 농축된 쌍 253개(발견 GWAS 13개를 뺀 것)와 14형질의 자기 조직 14개에 EAbL_<g> (효과 세 층위 + 활성 네 구간 × 세 층위 + DNase 중·저활성 세 구간)
   bench = 14형질 × 다섯 묶음 70개에 SPb_<g> (선택을 거치지 않은 행렬)
   panel = 농축된 쌍이 하나라도 있는 GWAS 66개 × 열두 묶음 792개에 SPb_<g>
   neg   = Z를 섞은 요약 통계 하나에 SPb_adipose, EAbL_adipose
   all   = EAbL, bench, neg, panel 순서로 모두 (1,131개)
 단계 (python -I -X utf8 a03_fit.py check | prep | jobs | fit <EAbL|bench|panel|neg|all> <k> <K>):
   check = 기존 적합 둘(e24의 T064 EAb_stromal, e25의 adipose 쌍 하나의 EAb_adipose)을 다시 돌려 계수와 delete 값이 같아야 한다(상대 차이 < 1e-9). 다르면 멈춘다.
   prep  = 음성 대조의 요약 통계를 만든다(Z를 섞는다, seed 20261227).
   fit   = 일 목록의 k번째 조각. 재실행 안전(npz가 있으면 건너뛴다). 빈 블록으로 실패한 적합은 .FAILED.txt로 남긴다.
 출력: exp4a/runs/<GWAS>__<모형>.npz (names, coef, part_delete, tot, intercept, h2_log, n_snp, sep), .log
"""
import sys, re, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from alib import *
STAGE = sys.argv[1]; RUN.mkdir(parents=True, exist_ok=True)
log = []
def P(*x): s = " ".join(str(i) for i in x); print(s, flush=True); log.append(s)
JOBS = {"EAbL": lambda: [(i, f"EAbL_{g}", panel_ss(i)) for i, g in enriched()] + [(t, f"EAbL_{OWN[t]}", SS14[t]) for t in B14],
        "bench": lambda: [(t, f"SPb_{g}", SS14[t]) for t in B14 for g in FIVE],
        "neg": lambda: [("NEG", f"{k}_{NEGG}", NEG) for k in ("SPb", "EAbL")],
        "panel": lambda: [(i, f"SPb_{g}", panel_ss(i)) for i, g in grid()]}
JOBS["all"] = lambda: [j for k in ("EAbL", "bench", "neg", "panel") for j in JOBS[k]()]
if STAGE == "jobs":
    for k, f in JOBS.items():
        j = f(); assert all(Path(s).exists() for _, _, s in j if k not in ("neg", "all")), "요약 통계가 없다"
        P(f"{k}: {len(j)}개, 이미 있는 것 {sum((RUN/f'{t}__{m}.npz').exists() for t, m, _ in j)}개, 실패 표시 {sum((RUN/f'{t}__{m}.FAILED.txt').exists() for t, m, _ in j)}개")
    (RES/"a03_jobs.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
if STAGE == "prep":
    src = neg_source(); NEG.parent.mkdir(parents=True, exist_ok=True)
    if not NEG.exists():
        d = pd.read_csv(panel_ss(src), sep="\t"); d["Z"] = np.random.default_rng(SEED).permutation(d.Z.to_numpy()); d.to_csv(NEG, sep="\t", index=False, compression="gzip")
    P(f"음성 대조: {src}의 Z를 섞음(seed {SEED}) → {NEG}"); (RES/"a03_prep.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
run = runner()
if STAGE == "check":
    T = AA/"test"; T.mkdir(parents=True, exist_ok=True); worst = 0; i7 = sorted(i for i, g in pairs7() if g == "adipose")[0]
    for name, i, model, old in [("(가) T064 EAb_stromal — 3y", "T064", "EAb_stromal", YY), (f"(나) {i7} EAb_adipose — 3z", i7, "EAb_adipose", ZZ)]:
        a = run(panel_ss(i), model, T/("CHECK_" + re.sub(r"\W+", "_", name))); b = np.load(old/"runs"/f"{i}__{model}.npz"); assert list(a["names"]) == list(b["names"])
        d1, d2 = rel(a["coef"], b["coef"]), rel(a["part_delete"], b["part_delete"]); worst = max(worst, d1, d2); P(f"확인 (2): {name} — 계수 상대 차이 {d1:.1e}, delete 값 {d2:.1e}")
    assert worst < 1e-9, "재현 실패 — 멈춘다"; P("통과"); (RES/"a03_check.txt").write_text("\n".join(log), encoding="utf-8"); sys.exit(0)
if STAGE == "fit":
    which, k, K = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); jobs = JOBS[which]()[k::K]; t0 = time.time(); nf = 0; new = 0
    assert which not in ("neg", "all") or NEG.exists(), "a03_fit.py prep을 먼저 돌린다"
    for i, (t, m, ss) in enumerate(jobs):
        out = RUN/f"{t}__{m}"; fail = Path(f"{out}.FAILED.txt")
        if fail.exists(): nf += 1; continue
        new += not Path(f"{out}.npz").exists()
        try: run(ss, m, out)
        except EmptyBlock as e: fail.write_text(str(e), encoding="utf-8"); nf += 1
        if (i + 1) % 5 == 0 or i + 1 == len(jobs):
            (AA/f"STATUS_a03_{which}_{k}of{K}.txt").write_text(f"[{i + 1}/{len(jobs)}] {t} {m} ({(time.time() - t0) / 60:.1f}분, 실패 {nf})", encoding="utf-8")
    P(f"fit {which} 조각 {k}/{K}: {len(jobs)}개 끝(새로 적합 {new}개), 실패 {nf}개, {(time.time() - t0) / 60:.1f}분"); (RES/f"a03_fit_{which}_{k}of{K}.txt").write_text("\n".join(log), encoding="utf-8")
