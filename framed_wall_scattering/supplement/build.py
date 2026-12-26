"""Assemble the independent TeX sources and check the internal destinations."""
from pathlib import Path
import hashlib
import os
import re

os.chdir(Path(__file__).resolve().parent)
parts = [Path(f"part{i}.tex") for i in range(1, 8)]
body = "\n".join(p.read_text().rstrip() for p in parts) + "\n"
targets = re.findall(r"^\\calculation\{.*?\}\{([^}]+)\}", body, re.M)
guide = Path("guide.tex").read_text()
refs = set(re.findall(r"\\hyperref\[calc:([^\]]+)\]", body + guide))
assert len(targets) == len(set(targets)) == 51
assert not refs.difference(targets), refs.difference(targets)
assert len(re.findall(r"^\\parttitle", body, re.M)) == 7
anchors = re.findall(r"\\tag\{(\d+)\}", body)
numeric = set(re.findall(r"(?<![A-Za-z])\((\d+)\)", body + guide))
assert numeric <= set(anchors) | {"0"}, numeric.difference(anchors)
assert all(anchors.count(k)==1 for k in anchors if int(k)>4)
assert body.count(r"\[") == body.count(r"\]")
for p in parts:
    s = p.read_text()
    assert s.count(r"\begin{aligned}") == s.count(r"\end{aligned}"), p
    assert s.count("$") % 2 == 0, p

def manifest(target, files):
    entries = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p}\n" for p in files]
    Path(target).write_text("".join(entries))

Path("calculations.tex").write_text(body)
manifest("inputs.sha256", parts)
manifest("checks.sha256", sorted(Path("checks").glob("check_*.py")))
