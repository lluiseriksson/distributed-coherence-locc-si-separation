# LOCC-Implementable Separable Incoherent Channels Beyond Local Incoherent Operations and Classical Communication

**Author:** Lluis Eriksson  
**License:** MIT

This repository contains the manuscript (`paper/main.tex`, `paper/main.pdf`) and four independent supplementary verification layers resolving the distributed coherence hierarchy problem posed by Streltsov, Rana, Bera, and Lewenstein (*Phys. Rev. X* **7**, 011024, 2017; reiterated in Streltsov, Adesso, and Plenio, *Rev. Mod. Phys.* **89**, 041003, 2017):

1. **Theorem 1 (Exact dimension dichotomy):** For all finite bipartite dimensions $(d_A, d_B) \in \mathbb{N}_{\ge 1}^2$,
   $$\mathrm{LOCC} \cap \mathrm{SI} = \mathrm{LICC} \iff \mathrm{LOCC} \cap \mathrm{SI} = \overline{\mathrm{LICC}} \iff \min(d_A, d_B) = 1.$$
   For every $d_A, d_B \ge 2$ (allowing arbitrary finite-dimensional local incoherent ancillas), $(\mathrm{LOCC}_4 \cap \mathrm{SI}) \setminus \overline{\mathrm{LICC}} \neq \emptyset$, so $\mathrm{LICC} \subsetneq \mathrm{LOCC} \cap \mathrm{SI}$ and $\overline{\mathrm{LICC}} \subsetneq \overline{\mathrm{LOCC} \cap \mathrm{SI}}$.
2. **Theorem 2 (Minimal-dimension $2 \times 2$ double-trine separation):** On the uniform equatorial double-trine ensemble $\mathcal{T}_2$, every $\mathcal{E} \in \overline{\mathrm{LICC}}$ satisfies $P_{\mathrm{succ}}(\mathcal{E}; \mathcal{T}_2) \le \frac{1}{2} + \frac{\sqrt{3}}{4} \approx 0.9330127019$ (sharp in $\mathrm{LICC}_3$), whereas an explicit four-turn channel $\Lambda_{\mathrm{trine}} \in \mathrm{LOCC}_4 \cap \mathrm{SI}$ achieves $\frac{16 + 7\sqrt{3} + \sqrt{399 + 222\sqrt{3}}}{60} \approx 0.9352616431$ ($121 > 12$), yielding $\inf_{\mathcal{E} \in \overline{\mathrm{LICC}}} \|\Lambda_{\mathrm{trine}} - \mathcal{E}\|_\diamond \ge 2\Delta_{\mathrm{trine}} > \frac{1}{223}$.
3. **Theorem 3 (Zero-error 6-state OPB separation and $\overline{\mathrm{LQICC}}$ gap for $d_A \ge 2, d_B \ge 3$):** An explicit 6-state orthonormal product basis channel $\Lambda_{2 \times 3} \in \mathrm{LOCC}_3 \cap \mathrm{SI} \subseteq \mathrm{LOCC}_3 \cap \mathrm{SQI}$ achieves $P_{\mathrm{succ}} = 1$, while an exact first-exit martingale-potential cut proves $P_{\mathrm{succ}}(\mathcal{E}) \le 1 - \frac{1}{10000}$ and $\inf_{\mathcal{E} \in \overline{\mathrm{LQICC}}} \|\Lambda_{2 \times 3} - \mathcal{E}\|_\diamond \ge \frac{1}{5000}$ for all $\mathcal{E} \in \overline{\mathrm{LQICC}}$, giving $(\mathrm{LOCC}_3 \cap \mathrm{SI}) \setminus \overline{\mathrm{LQICC}} \neq \emptyset$, $\mathrm{LQICC} \subsetneq \mathrm{LOCC} \cap \mathrm{SQI}$, and $\overline{\mathrm{LQICC}} \subsetneq \overline{\mathrm{LOCC} \cap \mathrm{SQI}}$.
4. **Theorem 4 (Sharpness of zero-error OPB threshold at $2 \times 2$):** Every orthonormal product basis measurement channel on $\mathbb{C}^2 \otimes \mathbb{C}^2$ lies in $\mathrm{LICC}_3$ (and $\mathrm{LICC}_2$ when outputs respect the local orthogonal split).

## Verification Layers

All four supplementary verification layers run cleanly via `bash check_all.sh` (and automatically in GitHub Actions CI):

```bash
python verify/verify_zero_float.py
python verify/hp_check.py
pytest -v -W error tests/test_adversarial.py
python verify/check_tex_parity.py
cd lean/DistributedCoherenceSep && lake build && lake env lean AuditAxioms.lean
```

- `verify/verify_zero_float.py`: Pure Python standard-library exact arithmetic in $\mathbb{Q}$, $\mathbb{Q}(\sqrt{3}, i)$, $\mathbb{Q}(\sqrt{2}, \sqrt{3})$, and $\mathbb{Z}$ (`AST_AUDIT=(0, 0, 0)` counting float literals, `float()` calls, and forbidden float-module imports).
- `verify/hp_check.py`: 60-digit `mpmath` Kraus simulations confirming trace-preservation residuals $\le 4.7 \times 10^{-61}$ and 50-digit numerical parity.
- `tests/test_adversarial.py`: 18 unit and adversarial negative-control tests (`pytest -W error`).
- `lean/DistributedCoherenceSep/`: Pure `Init`-only Lean 4.36.0 formalization (`-DwarningAsError=true`) of 18 universal integer polynomial, quadratic, and generic finite-cut martingale theorems, audited by `AuditAxioms.lean` with all axioms $\subseteq \{\texttt{propext}, \texttt{Quot.sound}\}$.
