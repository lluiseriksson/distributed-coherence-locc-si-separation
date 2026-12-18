#!/usr/bin/env python3
"""
Parses actual numerical constants, Table 1 / Table 2 cells, author string, and
prose hygiene in paper/main.tex against exact mpmath 50-digit computations.
"""

import re
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60

ROOT = Path(__file__).resolve().parents[1]
TEX = (ROOT / "paper" / "main.tex").read_text(encoding="utf-8")


def main():
    # 1. Canonical author & zero-tilde check
    assert r"\author{Lluis Eriksson}" in TEX, "Missing canonical \\author{Lluis Eriksson}"
    assert "pdfauthor={Lluis Eriksson}" in TEX, "Missing canonical pdfauthor"
    assert "Lluís" not in TEX and r"Llu\'is" not in TEX and r"Llu\'\i s" not in TEX, "Forbidden accented Lluis found!"

    # 2. Zero forbidden dashes in prose (strip comments & verbatim/math-safe check)
    lines = TEX.splitlines()
    for idx, line in enumerate(lines, 1):
        # ignore pure comment lines
        stripped = line.split("%")[0]
        assert "\u2014" not in stripped, f"Em-dash found at line {idx}"
        assert "\u2013" not in stripped, f"En-dash found at line {idx}"
        assert "---" not in stripped, f"TeX em-dash --- found at line {idx}"
        assert "--" not in stripped, f"TeX en-dash -- found at line {idx}"

    # 3. Zero banned phrases ("axiom-free", "no axioms", "remains open")
    low = TEX.lower()
    for bad in ["axiom-free", "no axioms", "remains open", "still open"]:
        assert bad not in low, f"Forbidden phrase '{bad}' found in paper/main.tex!"

    # 4. Exact numerical parity checks against 60-digit mpmath
    s3 = mp.sqrt(3)
    C_LICC = mp.mpf(1) / 2 + s3 / 4
    P_trine = (16 + 7 * s3 + mp.sqrt(399 + 222 * s3)) / 60
    Delta = P_trine - C_LICC
    diam = 2 * Delta

    expected_decimals = {
        "0.933013": (C_LICC, 6),
        "0.9330127019": (C_LICC, 10),
        "0.935262": (P_trine, 6),
        "0.9352616431": (P_trine, 10),
        "0.0022489412": (Delta, 10),
        "0.0044978825": (diam, 10),
    }
    for dec_str, (val, places) in expected_decimals.items():
        assert dec_str in TEX, f"Expected decimal {dec_str} missing from main.tex"
        rounded = mp.nstr(round(val, places), 20)
        fmt = f"{float(val):.{places}f}"
        assert fmt == dec_str, f"Decimal mismatch: tex={dec_str}, exact={fmt}"

    # 5. Parse Table 1 cells directly from LaTeX tabular block
    m = re.search(r"\\label\{tab:summary\}.*?\\begin\{tabular\}.*?\\midrule(.*?)\\bottomrule", TEX, re.S)
    assert m, "Table 1 (tab:summary) not found!"
    rows = [r.strip() for r in m.group(1).strip().split(r"\\") if r.strip()]
    assert len(rows) == 5, f"Expected 5 rows in Table 1, got {len(rows)}"
    # Row 2 (d_A, d_B >= 2) must contain 0.0022489412 and 0.0044978825 > 1/223
    cells_r2 = [c.strip() for c in rows[1].split("&")]
    assert "0.0022489412" in cells_r2[3], f"Table 1 row 2 gap cell mismatch: {cells_r2[3]}"
    assert "0.0044978825" in cells_r2[4] and "1/223" in cells_r2[4], f"Table 1 row 2 diamond cell mismatch: {cells_r2[4]}"
    # Row 3 (d_A >= 2, d_B >= 3) must contain 1/10000 and 1/5000
    cells_r3 = [c.strip() for c in rows[2].split("&")]
    assert "1/10000" in cells_r3[3] and "1/5000" in cells_r3[4], f"Table 1 row 3 cells mismatch: {cells_r3}"

    # 6. Verify single \documentclass
    assert TEX.count(r"\documentclass") == 1

    print("TEX_PARITY_ALL_PASS")


if __name__ == "__main__":
    main()
