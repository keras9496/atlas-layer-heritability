"""e27 b01의 보조: ldsc(ldsc_bv)의 --rg를 돌린다. b01_munge_qc.py rg가 부른다.
 ldsc_bv의 regressions.py는 크기 1인 배열을 float()로 바꾸는데 지금의 numpy에서는 오류가 난다. 도구의 파일은 고치지 않고, 읽어 들일 때 그 세 곳만 np.ravel(...)[0]으로 바꿔 쓴다.
 실행: python -I -W ignore b01_rg_run.py <ldsc_bv 폴더> <출력 앞머리> --rg a,b,... --ref-ld-chr ... --w-ld-chr ...
"""
import sys, types, traceback
BV, out = sys.argv[1], sys.argv[2]; rest = sys.argv[3:]
sys.path.insert(0, BV)
_f = traceback.format_exc; traceback.format_exc = lambda *a, **k: _f()          # ldsc_bv가 format_exc(ex)로 불러 오류 문구가 가려지는 것을 막는다
import ldscore
src = open(BV + "/ldscore/regressions.py", encoding="utf-8").read()
for a in ("float(rg.jknife_est)", "float(rg.jknife_se)", "float(rg_ratio)"):
    assert a in src; src = src.replace(a, "float(np.ravel(" + a[6:-1] + ")[0])")
m = types.ModuleType("ldscore.regressions"); m.__file__ = BV + "/ldscore/regressions.py"; m.__package__ = "ldscore"; sys.modules["ldscore.regressions"] = m; exec(compile(src, m.__file__, "exec"), m.__dict__); ldscore.regressions = m
import ldscore.ldsc as LD
sys.argv = ["ldsc"] + rest + ["--out", out]
LD.main()
