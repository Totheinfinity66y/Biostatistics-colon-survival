"""Rebuild all numerical outputs, figures and checks using the archived CSV."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for script in ("analyze.py", "sensitivity.py", "figures.py", "verify.py"):
    subprocess.run([sys.executable, script], cwd=root, check=True)
if "--poster" in sys.argv:
    subprocess.run([sys.executable, "poster.py"], cwd=root, check=True)
