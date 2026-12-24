"""Run all nine certificates in order, or specify one ID such as C04."""
import sys, subprocess
from pathlib import Path
import sympy
if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
checks = {p.name[:3]:p for p in sorted(here.glob("C[0-9][0-9]_*.py"))}
assert list(checks) == [f"C{i:02d}" for i in range(1,10)]
selected = sys.argv[1:] or list(checks)
print("Python",sys.version.split()[0],"SymPy",sympy.__version__, flush=True)
for key in selected:
    script = checks[key]
    print("\n[" + script.name + "]", flush=True)
    subprocess.run([sys.executable,"-B","-X","utf8",script.name],check=True,cwd=here)
print("PASS",len(selected),"certificate checks")
