# Strict Separation of $\mathrm{LOCC} \cap \mathrm{SI}$ from $\overline{\mathrm{LICC}}$ in All Nontrivial Bipartite Dimensions

**Author:** Lluis Eriksson

Complete unconditional resolution of the open questions posed by Streltsov, Rana, Bera, and Lewenstein (*Phys. Rev. X* **7**, 011024, 2017; `arXiv:1509.07456`, Section II & Fig. 1) and reiterated by Streltsov, Adesso, and Plenio (*Rev. Mod. Phys.* **89**, 041003, 2017, Section III.D):

1. **Exact Dimension Dichotomy (Theorem 1):** $\mathrm{LOCC} \cap \mathrm{SI} = \mathrm{LICC}$ (equivalently $\mathrm{LOCC} \cap \mathrm{SI} = \overline{\mathrm{LICC}}$) if and only if $\min(d_A, d_B) = 1$. For every $d_A, d_B \ge 2$, $\overline{\mathrm{LICC}} \subsetneq \mathrm{LOCC}_4 \cap \mathrm{SI} \subseteq \mathrm{LOCC} \cap \mathrm{SI}$, even with arbitrary finite-dimensional local incoherent ancillas.
2. **Minimal-Dimension $2 \times 2$ Separation (Theorem 2):** On the equatorial double-trine ensemble $\mathcal{T}_2$ (embedded into any $d_A, d_B \ge 2$), every $\mathcal{E} \in \overline{\mathrm{LICC}}$ satisfies $P_{\mathrm{succ}}(\mathcal{E}; \mathcal{T}_2) \le \frac{1}{2} + \frac{\sqrt{3}}{4} \approx 0.9330127019$, whereas an explicit four-turn (three-message) witness $\Lambda_{\mathrm{trine}} \in \mathrm{LOCC}_4 \cap \mathrm{SI}$ achieves $\frac{16 + 7\sqrt{3} + \sqrt{399 + 222\sqrt{3}}}{60} \approx 0.9352616431$ ($121 > 12$), yielding $\inf_{\mathcal{E} \in \overline{\mathrm{LICC}}} \|\Lambda_{\mathrm{trine}} - \mathcal{E}\|_\diamond \ge 2\Delta_{\mathrm{trine}} > \frac{1}{223}$.
3. **Zero-Error OPB Separation & Resolution of $\mathrm{LOCC} \cap \mathrm{SQI}$ vs. $\overline{\mathrm{LQICC}}$ (Theorem 3):** For every $d_A \ge 2, d_B \ge 3$, an explicit 6-state orthonormal product basis channel $\Lambda_{2 \times 3} \in \mathrm{LOCC}_3 \cap \mathrm{SI} \subseteq \mathrm{LOCC}_3 \cap \mathrm{SQI}$ achieves $P_{\mathrm{succ}} = 1$, while an exact martingale-potential cut theorem proves $P_{\mathrm{succ}}(\mathcal{E}) \le 1 - \frac{1}{10000}$ and $\inf_{\mathcal{E} \in \overline{\mathrm{LQICC}}} \|\Lambda_{2 \times 3} - \mathcal{E}\|_\diamond \ge \frac{1}{5000}$ for all $\mathcal{E} \in \overline{\mathrm{LQICC}}$.
4. **Sharpness of the Zero-Error OPB Threshold at $2 \times 2$ (Theorem 4):** Every orthonormal product basis measurement channel on $\mathbb{C}^2 \otimes \mathbb{C}^2$ lies in $\mathrm{LICC}_3$ (and $\mathrm{LICC}_2$ when outputs respect the local orthogonal split).

## Verification Layers

- `verify/verify_zero_float.py`: Pure stdlib exact $\mathbb{Q}$, $\mathbb{Q}(\sqrt{3}, i)$, $\mathbb{Q}(\sqrt{2}, \sqrt{3})$ verifier (`AST_AUDIT=(0, 0, 0)`).
- `verify/hp_check.py`: 60-digit `mpmath` full Kraus matrix and constant verifier (`HP_ALL_PASS`).
- `verify/check_tex_parity.py`: Digit-for-digit parity and prose-hygiene audit of `paper/main.tex`.
- `tests/test_adversarial.py`: 18 unit and adversarial negative-control tests (`pytest -W error`).
- `lean/DistributedCoherenceSep/`: Pure `Init`-only Lean 4.36.0 formalization of 18 universal integer/cut theorems (`-DwarningAsError=true`, standard axioms subset of `{propext, Quot.sound}`).

## License

MIT License (see `LICENSE`).
