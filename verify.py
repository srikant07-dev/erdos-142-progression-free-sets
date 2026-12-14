"""Run from anywhere with Python 3.13. No network access required."""
import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
checks = root / "checks"
quick = ["cycle5_fifth_check", "audit5_fifth_root_verify", "box_replay"]
full = quick + ["cycle5_balanced", "cycle5_integer_carry", "cycle5_seven",
                "cycle4_carry", "cycle5_retrim", "check_frontier_transfer",
                "untrimmed", "six_adjacent_closed_dag_check",
                "audit5_bohr_prep", "audit5_phase_gain", "audit5_sift_schedule",
                "audit5_tensor_sampling"]

def run(args, cwd=root):
    print("Running", *("python" if x == sys.executable else str(x).replace(chr(92), "/") for x in args), flush=True)
    subprocess.run(args, cwd=cwd, check=True)

def integrity():
    lines = (root/"SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    for doc in root.rglob("*.md"):
        if ".git" in doc.parts:
            continue
        body = doc.read_text(encoding="utf-8")
        links = re.findall(r"\]\(\s*(<[^>]+>|[^\s)]+)", body)
        links += re.findall(r"^ {0,3}\[[^\]\n]+\]:[ \t]*(<[^>]+>|\S+)", body, re.M)
        for link in links:
            link = link.strip("<>")
            if link.startswith(("https://","http://","mailto:","#")):
                continue
            target = (doc.parent/link.split("#")[0]).resolve()
            if not target.is_relative_to(root) or not target.exists():
                raise ValueError((doc, link))
    source = root/"paper/source"
    main = (source/"progressions.tex").read_text(encoding="utf-8")
    expanded = re.sub(r"\\input\{(.*?)\}",lambda m:(source/(m[1]+".tex")).read_text(encoding="utf-8").rstrip(),main)
    if expanded != (root/"paper/Erdos142-Unified.tex").read_text(encoding="utf-8"):
        raise ValueError("Standalone manuscript differs from modular source")
    print("Verified", len(lines), "hashes, local Markdown paths and manuscript consistency")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("suite", choices=["quick","full","tower","lean","integrity","all"])
    mode = parser.parse_args().suite
    if mode in ("all","integrity"):
        integrity()
    if mode in ("all","quick","full"):
        for name in quick if mode == "quick" else full:
            run([sys.executable, "-E", "-B", name+".py"], checks)
        if mode != "quick":
            run([sys.executable, "-E", "-B", "experimental/check_bounds.py"])
    if mode in ("lean","all"):
        run(["lean","--version"])
        for f in sorted((root/"lean").glob("*.lean")):
            run(["lean","-DwarningAsError=true",str(f.relative_to(root))])
        for extra in ("experimental/QuarterReview.lean", "checks/.replay_9a79fe57/Certificate.lean"):
            run(["lean", "-DwarningAsError=true", extra])
    if mode in ("tower","all"):
        run([sys.executable,"-I","-B","independent_dual.py","new_witness.bin","Certificate.lean"],checks/".replay_9a79fe57")
    print("PASS", mode)
