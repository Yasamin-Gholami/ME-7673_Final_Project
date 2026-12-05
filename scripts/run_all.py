"""Run every experiment and regenerate all figures and tables (about 1 minute)."""
import subprocess
import sys
from pathlib import Path

for script in ["exp1_open_loop.py", "exp2_nominal.py", "exp3_survey.py", "exp4_robustness.py"]:
    print(f"--- {script}")
    subprocess.run([sys.executable, str(Path(__file__).with_name(script))], check=True)
