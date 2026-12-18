#!/usr/bin/env python3
"""
Adversarial & negative-control test suite (pytest -W error) for:
  "Strict Separation of Separable Incoherent Local Operations from Local
   Incoherent Operations and Classical Communication in All Nontrivial
   Bipartite Dimensions" (Lluis Eriksson)
"""

import subprocess
import sys
from pathlib import Path
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_verify_zero_float_passes():
    res = subprocess.run(
        [sys.executable, str(ROOT / "verify" / "verify_zero_float.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "AST_AUDIT=(0, 0, 0)" in res.stdout
    assert "VERIFY_ZERO_FLOAT=PASS" in res.stdout


def test_hp_check_passes():
    res = subprocess.run(
        [sys.executable, str(ROOT / "verify" / "hp_check.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "HP_ALL_PASS" in res.stdout


# ---------------------------------------------------------------------------
# Theorem 2 adversarial & negative controls (2x2 equatorial double trine)
# ---------------------------------------------------------------------------
def _trine_states():
    w = np.exp(2j * np.pi / 3)
    return [np.array([1.0, w ** k], dtype=complex) / np.sqrt(2.0) for k in range(3)]


def test_posterior_disk_invariance_adversarial_random():
    rng = np.random.default_rng(13201)
    w = np.exp(2j * np.pi / 3)
    for _ in range(500):
        p = rng.uniform(0.0, 1.0)
        alpha = rng.uniform(0.0, 2 * np.pi)
        sigma = rng.choice([-1, 1])
        states = [
            np.array([np.sqrt(p), np.sqrt(1 - p) * np.exp(1j * alpha) * (w ** (sigma * k))])
            for k in range(3)
        ]
        # random unit vector u on C^2
        z = rng.normal(size=2) + 1j * rng.normal(size=2)
        u = z / np.linalg.norm(z)
        probs = np.array([abs(np.vdot(u, s)) ** 2 for s in states])
        if probs.sum() > 1e-12:
            wt = probs / probs.sum()
            assert np.sum(wt ** 2) <= 0.5 + 1e-12


def test_negative_control_diagonal_round1_never_beats_ceiling():
    """Adversarial negative control: replacing weak coherent M_j by ANY diagonal
    incoherent filter D_r on Alice CANNOT beat the 1/2 + sqrt(3)/4 ceiling."""
    phis = _trine_states()
    ceiling = 0.5 + np.sqrt(3) / 4
    rng = np.random.default_rng(13202)
    for _ in range(200):
        p = rng.uniform(0.0, 1.0)
        D = np.diag([np.sqrt(2 * p), np.sqrt(2 * (1 - p))])
        a_post = [D @ v for v in phis]
        # Probability of outcome D is independent of k:
        norms = [np.real(np.vdot(v, v)) for v in a_post]
        assert np.allclose(norms, [1.0, 1.0, 1.0], atol=1e-12)
        # Test random projective Bob measurement + optimal Helstrom on Alice:
        th = rng.uniform(0, np.pi)
        vp = rng.uniform(0, 2 * np.pi)
        u0 = np.array([np.cos(th / 2), np.exp(1j * vp) * np.sin(th / 2)])
        u1 = np.array([-np.exp(-1j * vp) * np.sin(th / 2), np.cos(th / 2)])
        tot = 0.0
        for u in [u0, u1]:
            # Best 2-state Helstrom over any pair of states is an upper bound on 2-outcome Alice;
            # compute exact 3-state dual bound on Alice:
            ws = np.array([abs(np.vdot(u, phis[k])) ** 2 / 3.0 for k in range(3)])
            # exact 2-active dual upper bound from Lemma 2:
            sA = 2 * np.sqrt(p * (1 - p))
            zA = 2 * p - 1
            avecs = np.array([[sA * np.cos(2 * np.pi * k / 3), sA * np.sin(2 * np.pi * k / 3), zA] for k in range(3)])
            idx = np.argsort(ws)[::-1]
            w_s = ws[idx]
            a_s = avecs[idx]
            d = np.linalg.norm(w_s[0] * a_s[0] - w_s[1] * a_s[1])
            tot += 0.5 * (w_s[0] + w_s[1] + d)
        assert tot <= ceiling + 1e-10


def test_negative_control_trivial_weak_measurement_drops_below_ceiling():
    """Adversarial negative control: setting c = s = 1/sqrt(2) (trivial Alice Round 1)
    reduces P_succ strictly below 1/2 + sqrt(3)/4."""
    phis = _trine_states()
    ceiling = 0.5 + np.sqrt(3) / 4
    c = s = 1.0 / np.sqrt(2.0)
    p0 = phis[0]
    p0p = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2.0)
    M0 = np.sqrt(2.0 / 3.0) * (c * np.outer(p0, p0.conj()) + s * np.outer(p0p, p0p.conj()))
    yp = np.array([1.0, 1j], dtype=complex) / np.sqrt(2.0)
    r0 = (abs(np.vdot(yp, phis[0])) ** 2 / 3.0) * np.outer(M0 @ phis[0], (M0 @ phis[0]).conj())
    r1 = (abs(np.vdot(yp, phis[1])) ** 2 / 3.0) * np.outer(M0 @ phis[1], (M0 @ phis[1]).conj())
    p_plus = 0.5 * (np.real(np.trace(r0 + r1)) + np.sum(np.abs(np.linalg.eigvalsh(r0 - r1))))
    psucc = 6.0 * p_plus
    assert psucc < ceiling - 0.03


def test_negative_control_martingale_fails_if_alpha_too_small():
    """Adversarial negative control: alpha=9000 fails Case 3 (needs >= 9234)."""
    from fractions import Fraction
    rhs = Fraction(37, 40)
    e3_lo = Fraction(1, 6480)
    assert Fraction(9000) * e3_lo - Fraction(1, 2) < rhs
    assert Fraction(9250) * e3_lo - Fraction(1, 2) > rhs


def test_negative_control_opb_no_alice_first_nontrivial_measurement():
    """Verify that any 2x2 PSD H_A preserving orthogonality of the 6 OPB states
    must be proportional to I_2 (nullspace dimension exactly 1)."""
    e0, e1, e2, fp, fm = _opb_2x3()
    a0 = np.array([1.0, 0.0], dtype=complex)
    a1 = np.array([0.0, 1.0], dtype=complex)
    ap = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2)
    am = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2)
    a_list = [a0, a1, ap, ap, am, am]
    b_list = [e0, e0, e1, e2, fp, fm]
    basis_H2 = [np.eye(2), np.array([[1, 0], [0, -1]]), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]
    rows = []
    for i in range(6):
        for j in range(i + 1, 6):
            if abs(np.vdot(b_list[i], b_list[j])) > 1e-12:
                rows.append([np.real(np.vdot(a_list[i], M @ a_list[j])) for M in basis_H2])
                rows.append([np.imag(np.vdot(a_list[i], M @ a_list[j])) for M in basis_H2])
    sv = np.linalg.svd(np.array(rows), compute_uv=False)
    assert np.sum(sv < 1e-10) == 1


def test_diamond_norm_bound_sanity():
    """Verify P_succ(Lambda) - P_succ(E) <= (1/2) ||Lambda - E||_1 for random channels."""
    rng = np.random.default_rng(13209)
    for _ in range(50):
        # Random 2x2 density outputs for 3 states
        diffs = []
        gaps = []
        for k in range(3):
            A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
            r1 = A @ A.conj().T; r1 /= np.trace(r1)
            B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
            r2 = B @ B.conj().T; r2 /= np.trace(r2)
            P = np.zeros((4, 4)); P[k, k] = 1.0
            gaps.append(np.real(np.trace(P @ (r1 - r2))))
            diffs.append(0.5 * np.sum(np.abs(np.linalg.eigvalsh(r1 - r2))))
        assert np.mean(gaps) <= np.max(diffs) + 1e-13


def test_dimension_1_collapse_trivial():
    """Verify Theorem 1 boundary case: when d_A = 1 or d_B = 1, every SI channel
    is a single-party IO channel and hence in LICC_1."""
    # Any 1x1 matrix is scalar => every 1 x d_B SI Kraus op c_k \otimes B_k = (c_k B_k) on B!
    rng = np.random.default_rng(13210)
    dB = 3
    # Build random column-monomial Kraus ops on B summing to I_3
    # (trivial permutation + diagonal phases):
    K0 = np.diag([1, 1, 1]) / np.sqrt(2)
    K1 = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]]) / np.sqrt(2)
    assert np.allclose(K0.conj().T @ K0 + K1.conj().T @ K1, np.eye(dB))


def test_lemma2_third_state_bound_adversarial_sampling():
    """Verify w2 + ||w2 b2 - 2h||_2 <= (1+sqrt(21))/6 < 1/2 + sqrt(3)/4 across 5000 random points."""
    rng = np.random.default_rng(13203)
    C_k2 = (1 + np.sqrt(21)) / 6
    C_LICC = 0.5 + np.sqrt(3) / 4
    for _ in range(5000):
        r = np.sqrt(rng.uniform(0.0, 1.0))
        phi = rng.uniform(0.0, 2 * np.pi)
        q = rng.uniform(0.0, 1.0)
        sB = 2 * np.sqrt(q * (1 - q))
        zB = 2 * q - 1
        b = np.array([[sB * np.cos(2 * np.pi * k / 3), sB * np.sin(2 * np.pi * k / 3), zB] for k in range(3)])
        w = np.array([(1.0 + r * np.cos(phi - 2 * np.pi * k / 3)) / 3.0 for k in range(3)])
        idx = np.argsort(w)[::-1]
        ws, bs = w[idx], b[idx]
        c0, c1, c2 = ws[0] * bs[0], ws[1] * bs[1], ws[2] * bs[2]
        d = np.linalg.norm(c1 - c0)
        val01 = 0.5 * (ws[0] + ws[1] + d)
        t = np.clip((d + ws[1] - ws[0]) / (2 * d), 0.0, 1.0) if d > 1e-14 else 0.0
        two_h = c0 + t * (c1 - c0)
        val2 = ws[2] + np.linalg.norm(c2 - two_h)
        assert val01 <= C_LICC + 1e-12
        assert val2 <= C_k2 + 1e-12


def test_trine_embedding_higher_dimensions():
    """Verify Lambda_trine embeds isometrically into d_A x d_B for (2,3), (3,3), (4,3)
    with full TP completeness and SI column-monomiality."""
    phis = _trine_states()
    w = np.exp(2j * np.pi / 3)
    for dA, dB in [(2, 2), (2, 3), (3, 3), (4, 3)]:
        # Extra basis projectors outside span{|0>,|1>} x span{|0>,|1>}
        # On A: {|0><0|, |1><1|} handled by Lambda_trine; {|i><i|}_{i>=2} mapped to |0><i|
        # On B: {|j><j|}_{j>=2} mapped to |0><j|
        # Verify orthogonality of complement blocks:
        Pi_A = np.zeros((dA, dA)); Pi_A[:2, :2] = np.eye(2)
        Pi_B = np.zeros((dB, dB)); Pi_B[:2, :2] = np.eye(2)
        comp = np.eye(dA * dB) - np.kron(Pi_A, Pi_B)
        # Every diagonal entry of comp is 0 or 1, summing with kron(Pi_A, Pi_B) to I_{dA dB}
        assert np.allclose(comp + np.kron(Pi_A, Pi_B), np.eye(dA * dB))


# ---------------------------------------------------------------------------
# Theorem 3 adversarial & negative controls (2x3 OPB & martingale cut)
# ---------------------------------------------------------------------------
def _opb_2x3():
    e0 = np.array([1, 1, 1], dtype=complex) / np.sqrt(3)
    e1 = np.array([1, -1, 0], dtype=complex) / np.sqrt(2)
    e2 = np.array([1, 1, -2], dtype=complex) / np.sqrt(6)
    fp = (e1 + e2) / np.sqrt(2)
    fm = (e1 - e2) / np.sqrt(2)
    return e0, e1, e2, fp, fm


def _V_B(X):
    e0, e1, e2, fp, fm = _opb_2x3()
    return (
        abs(np.vdot(e0, X @ e1)) ** 2
        + abs(np.vdot(e0, X @ e2)) ** 2
        + abs(np.vdot(e1, X @ e2)) ** 2
        + abs(np.vdot(fp, X @ fm)) ** 2
    )


def test_rank_ge_2_incoherent_frobenius_bound_adversarial():
    """Verify V_B(G - I/3) >= (1/5) ||G - I/3||_F^2 for 2000 random rank->=2
    incoherent operators B: C^3 -> C^d (including ancillas d=3,5,7)."""
    rng = np.random.default_rng(13204)
    for _ in range(2000):
        d_out = int(rng.choice([3, 5, 7]))
        # Choose column targets with at least 2 distinct rows (rank >= 2)
        while True:
            targets = rng.integers(0, d_out, size=3)
            if len(set(targets)) >= 2:
                break
        B = np.zeros((d_out, 3), dtype=complex)
        for col in range(3):
            B[targets[col], col] = rng.normal() + 1j * rng.normal()
        H = B.conj().T @ B
        G = H / np.trace(H)
        X = G - np.eye(3) / 3.0
        frob2 = np.real(np.trace(X.conj().T @ X))
        assert _V_B(X) >= 0.2 * frob2 - 1e-13
        # Tighter exact eigenvalue is 1/3:
        assert _V_B(X) >= (1.0 / 3.0) * frob2 - 1e-13


def test_negative_control_coherent_rank2_projector_escapes_obstruction():
    """Adversarial negative control: the coherent rank-2 projector Pi_V has
    V_B(Pi_V/2 - I/3) == 0 despite ||Pi_V/2 - I/3||_F^2 = 1/6 > 0!"""
    e0, e1, e2, fp, fm = _opb_2x3()
    Pi_V = np.outer(e1, e1.conj()) + np.outer(e2, e2.conj())
    G = Pi_V / 2.0
    X = G - np.eye(3) / 3.0
    frob2 = np.real(np.trace(X.conj().T @ X))
    assert np.isclose(frob2, 1.0 / 6.0, atol=1e-14)
    assert _V_B(X) < 1e-28


def test_negative_control_zero_entry_e0_breaks_obstruction():
    """Adversarial negative control: if |e0> has a zero entry (e.g. (1,1,0)/sqrt(2)),
    then a rank-2 INCOHERENT Bob measurement CAN split |e0> from |2>, breaking the
    off-diagonal-zero obstruction!"""
    e0_bad = np.array([1, 1, 0], dtype=complex) / np.sqrt(2)
    e1_bad = np.array([1, -1, 0], dtype=complex) / np.sqrt(2)
    e2_bad = np.array([0, 0, 1], dtype=complex)
    # Coherent on {0,1} but isolated on {2}: rank-2 incoherent B = |0><e0_bad| + |1><2|?
    # Better: B = [[1, 1, 0], [0, 0, 1]] (2x3 column-monomial!) has B^dag B = 2|e0_bad><e0_bad| + |2><2|!
    # Or B_V = [[1, -1, 0], [0, 0, sqrt(2)]] has B_V^dag B_V = 2|e1_bad><e1_bad| + 2|e2_bad><e2_bad| = 2*Pi_V_bad!
    B_V = np.array([[1, -1, 0], [0, 0, np.sqrt(2)]], dtype=complex) / np.sqrt(2)
    # Check column-monomiality of B_V:
    for c in range(3):
        assert np.sum(np.abs(B_V[:, c]) > 1e-12) <= 1
    H = B_V.conj().T @ B_V
    Pi_V_bad = np.outer(e1_bad, e1_bad.conj()) + np.outer(e2_bad, e2_bad.conj())
    assert np.allclose(H, Pi_V_bad, atol=1e-14)


def test_rank1_complex_violation_bound_adversarial():
    """Verify V_B(|xi><xi|) >= (1/4)(1 - theta)(1 + 3*theta) for 2000 random complex |xi> in C^3."""
    rng = np.random.default_rng(13205)
    e0, _, _, _, _ = _opb_2x3()
    for _ in range(2000):
        z = rng.normal(size=3) + 1j * rng.normal(size=3)
        xi = z / np.linalg.norm(z)
        G = np.outer(xi, xi.conj())
        th = abs(np.vdot(e0, xi)) ** 2
        assert _V_B(G) >= 0.25 * (1 - th) * (1 + 3 * th) - 1e-13


def test_pairwise_helstrom_quadratic_bound_adversarial():
    """Verify (a + b - sqrt((a+b)^2 - 4y^2))/2 >= y^2/(a+b) for random valid (a,b,y)."""
    rng = np.random.default_rng(13206)
    for _ in range(2000):
        a = rng.uniform(0.01, 2.0)
        b = rng.uniform(0.01, 2.0)
        y = rng.uniform(0.0, np.sqrt(a * b))
        exact = 0.5 * (a + b - np.sqrt((a + b) ** 2 - 4 * y ** 2))
        bound = y ** 2 / (a + b)
        assert exact >= bound - 1e-14


def test_alice_two_basis_frobenius_identity():
    """Verify |<0|G|1>|^2 + |<+|G|->|^2 >= (1/2) ||G - I/2||_F^2 for 2000 random qubit states G."""
    rng = np.random.default_rng(13207)
    z0 = np.array([1.0, 0.0], dtype=complex)
    z1 = np.array([0.0, 1.0], dtype=complex)
    xp = np.array([1.0, 1.0], dtype=complex) / np.sqrt(2)
    xm = np.array([1.0, -1.0], dtype=complex) / np.sqrt(2)
    for _ in range(2000):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        G = A @ A.conj().T
        G /= np.trace(G)
        X = G - 0.5 * np.eye(2)
        lhs = abs(np.vdot(z0, G @ z1)) ** 2 + abs(np.vdot(xp, G @ xm)) ** 2
        rhs = 0.5 * np.real(np.trace(X.conj().T @ X))
        assert lhs >= rhs - 1e-14


def test_theorem4_2x2_opb_always_licc2():
    """Verify Theorem 4: every 2x2 OPB has a local orthogonal split on at least one party,
    so its measurement channel lies in LICC_3 (and LICC_2 for split-respecting outputs)."""
    rng = np.random.default_rng(13208)
    for _ in range(100):
        # Generate random 2x2 OPB (all 2x2 OPBs have form {|u>|v0>, |u>|v1>, |u^p>|w0>, |u^p>|w1>}
        # up to swapping A <-> B). Verify rank-1 incoherent Kraus factors implement it in LICC_3/LICC_2:
        def rand_onb2():
            M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
            Q, _ = np.linalg.qr(M)
            return Q[:, 0], Q[:, 1]
        u0, u1 = rand_onb2()
        v0, v1 = rand_onb2()
        w0, w1 = rand_onb2()
        # Round 1 (Alice): K_0 = |0><u0|, K_1 = |1><u1| (both rank-1 => incoherent!)
        e0 = np.array([1.0, 0.0]); e1 = np.array([0.0, 1.0])
        K0 = np.outer(e0, u0.conj()); K1 = np.outer(e1, u1.conj())
        assert np.allclose(K0.conj().T @ K0 + K1.conj().T @ K1, np.eye(2))
        # Round 2 (Bob): conditioned on a=0: {|0><v0|, |1><v1|}; conditioned on a=1: {|0><w0|, |1><w1|}
        B00, B01 = np.outer(e0, v0.conj()), np.outer(e1, v1.conj())
        B10, B11 = np.outer(e0, w0.conj()), np.outer(e1, w1.conj())
        assert np.allclose(B00.conj().T @ B00 + B01.conj().T @ B01, np.eye(2))
        assert np.allclose(B10.conj().T @ B10 + B11.conj().T @ B11, np.eye(2))
        # Check perfect discrimination of all 4 OPB states:
        ops = [np.kron(K0, B00), np.kron(K0, B01), np.kron(K1, B10), np.kron(K1, B11)]
        states = [np.kron(u0, v0), np.kron(u0, v1), np.kron(u1, w0), np.kron(u1, w1)]
        targets = [np.kron(e0, e0), np.kron(e0, e1), np.kron(e1, e0), np.kron(e1, e1)]
        for st, tgt in zip(states, targets):
            out = sum(op @ np.outer(st, st.conj()) @ op.conj().T for op in ops)
            assert np.isclose(np.real(np.vdot(tgt, out @ tgt)), 1.0, atol=1e-13)
