# -*- coding: utf-8 -*-
"""Draw the figures (fig1-fig6, figS1-figS6) from the result files under experiments/*/results.

    python figures/make_figures.py            all figures
    python figures/make_figures.py base       the figures that read the results of e01-e22 only (the figure step of run_all.sh)
    python figures/make_figures.py later      fig3-fig6, which also read the results of e23-e27

Each figure script can also be run on its own (python figures/fig3.py). Outputs go to figures/out/: <name>.png, <name>.pdf and
numbers_<name>.json (the values drawn in the figure); fig3.py also writes eqtl14.csv (the values of the right part of its panel a).
"""
import subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = ["fig1", "fig2", "figS1", "figS2", "figS3", "figS4", "figS5", "figS6"]
LATER = ["fig3", "fig4", "fig5", "fig6"]
WHAT = sys.argv[1] if len(sys.argv) > 1 else "all"
if WHAT not in ("all", "base", "later"): raise SystemExit("usage: python figures/make_figures.py [base | later]")
for name in {"all": BASE + LATER, "base": BASE, "later": LATER}[WHAT]:
    print(f"--- {name}", flush=True)
    subprocess.run([sys.executable, "-X", "utf8", str(HERE / f"{name}.py")], check=True)
