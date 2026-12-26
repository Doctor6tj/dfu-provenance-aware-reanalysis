"""Run from this directory with an empty or new output directory."""
import subprocess, sys, os
from pathlib import Path
base=Path(__file__).resolve().parent
dst=Path(sys.argv[1]).resolve()
dst.mkdir(parents=True,exist_ok=True)
if any(dst.iterdir()):raise SystemExit("Choose an empty directory")
for name in ("plot_workflow","plot_controls","plot_comparisons","plot_diagnostics","plot_sensitivity"):
    subprocess.run([sys.executable,"-B",str(base/"code"/(name+".py")),str(dst)],check=True,cwd=base)
subprocess.run(["Rscript","--vanilla",str(base/"code/plot_cells.R"),str(base),str(dst)],check=True,cwd=base)

