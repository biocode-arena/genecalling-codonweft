#!/usr/bin/env python3
"""Development-only convenience entry point for fitting the saved numeric priors."""
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
subprocess.run([sys.executable,str(root/'devtools/fit_parameters.py'),sys.argv[1] if len(sys.argv)>1 else '../dev/mini','--output',str(root)],check=True)
