from pathlib import Path
import re
import subprocess

paper = Path(__file__).resolve().parents[1]/"paper"
src = paper/"source"
main = (src/"progressions.tex").read_text(encoding="utf-8")
combined = re.sub(r"\\input\{(.*?)\}", lambda m:(src/(m[1]+".tex")).read_text(encoding="utf-8").rstrip(), main)
(paper/"Erdos142-Unified.tex").write_bytes(combined.encode())
for name in ("Erdos142-Unified", "fifth_root", "cycle5_reviewed_upper"):
    subprocess.run(["tectonic", name+".tex"], cwd=paper, check=True)
subprocess.run(["tectonic", "adaptive.tex"], cwd=paper.parent/"experimental", check=True)
