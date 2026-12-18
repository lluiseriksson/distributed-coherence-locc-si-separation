#!/usr/bin/env bash
set -euo pipefail

PY="${PYTHON:-/srv/venv/science/bin/python}"
"$PY" verify/make_figures.py
"$PY" verify/verify_zero_float.py
"$PY" verify/hp_check.py
"$PY" verify/check_tex_parity.py
/srv/venv/science/bin/pytest -v -W error tests/test_adversarial.py

(
  cd paper
  pdflatex -interaction=nonstopmode -halt-on-error main.tex > pdflatex_pass1.log
  pdflatex -interaction=nonstopmode -halt-on-error main.tex > pdflatex_pass2.log
  pdflatex -interaction=nonstopmode -halt-on-error main.tex > pdflatex_pass3.log
  "$PY" -c '
import re
log = open("pdflatex_pass3.log", errors="ignore").read()
bad = [l for l in log.splitlines() if re.search(r"Warning|Overfull|Underfull|LaTeX Error|!", l)]
print("LATEX_BAD_LINES=", len(bad))
for l in bad[:20]:
    print("  ", l)
assert len(bad) == 0, "LaTeX warnings/overfull/underfull found!"
print("CLEAN_LATEX_LOG=PASS")
'
  pdfinfo main.pdf | grep -E "Pages|Title|Author"
)

(
  cd lean/DistributedCoherenceSep
  lake build
  lake env lean AuditAxioms.lean > audit_out.txt
  "$PY" -c '
txt = open("audit_out.txt").read()
for bad in ["sorryAx", "Classical.choice", "Lean.ofReduceBool", "Lean.trustCompiler"]:
    assert bad not in txt, f"Forbidden axiom {bad} found!"
assert txt.count("DistributedCoherenceSep.") == 18, "Expected 18 audited theorems!"
print("LEAN_AXIOM_AUDIT=PASS (18/18 <= {propext, Quot.sound})")
'
)
echo "ALL_FIVE_LAYERS=PASS"
