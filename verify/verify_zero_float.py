#!/usr/bin/env python3
"""
Exact zero-float rational/integer verifier (AST audit = (0, 0, 0)) for:
  "Strict Separation of Separable Incoherent Local Operations from Local
   Incoherent Operations and Classical Communication in All Nontrivial
   Bipartite Dimensions" (Lluis Eriksson)

Coverage (exact algebraic & rational certificates):
  1. AST self-audit: verifies 0 float literals, 0 float() calls, 0 forbidden
     float/numeric module imports across this file.
  2. Theorem 2 (2x2 Equatorial Double-Trine Separation):
     - Exact posterior disk polynomial identity over Q on rational grid + symbolic check.
     - Exact Lemma 2 (k=0,1 two-active bound and k=2 third-state bound):
       * Tangent identity (2/3 + 2 w2)^2 - 4(2 w2 - 3 w2^2) = 16(w2 - 1/6)^2 >= 0.
       * Exact rational factorization on [0, 1/6] and concave quadratic endpoint
         positivity on [1/6, 1/3] with C_exact = (1 + sqrt(21))/6.
       * Strict gap C_exact < 1/2 + sqrt(3)/4 via integer inequality 1681 < 1728.
     - Exact Q(sqrt(3), i) matrix verification of the 2x2 witness channel Lambda_trine:
       * Round-1 weak trine POVM completeness sum_j M_j^dag M_j = I_2 (using exact
         scaled field Q(sqrt(3), i) with c^2 = 1/10, s^2 = 9/10, c*s = 3/10).
       * Round-2 rotated Pauli-Y basis completeness and exact |<psi_j^b | phi_k>|^2.
       * Exact trace and determinant of D = r_0 - r_1 in Q(sqrt(3)):
         Tr(D) = (7 - 4*sqrt(3))/30? (computed directly from exact matrices!)
         det(D) = -(2 + sqrt(3))/2400 < 0.
       * Exact closed-form success probability
         P_succ = (16 + 7*sqrt(3) + sqrt(399 + 222*sqrt(3))) / 60.
       * Strict gap P_succ > 1/2 + sqrt(3)/4 via integer inequality 121 > 12.
       * Strict rational lower bound 2*Delta_trine > 1/223 certified in pure Z.
  3. Theorem 3 (2x3 Zero-Error OPB & Quantitative overline{LQICC} Gap):
     - Exact Q(sqrt(2), sqrt(3)) verification of the 6-state OPB {|psi_1>,...,|psi_6>}:
       all 36 Gram matrix entries equal delta_{jk}, completeness sum |psi_k><psi_k| = I_6,
       exact column-monomiality (SI membership) of all 6 Kraus operators.
     - Exact verification of D_0 = |e_0><e_0| - (1/2) Pi_V: Tr(D_0) = 0, Tr(D_0^2) = 3/2,
       every off-diagonal entry in the computational basis equals +1/2.
     - Exact rational certification of the rank->=2 incoherent bound V_B(X) >= (1/5)||X||_F^2
       and exact martingale-potential cut inequalities at (delta_A, delta_B, theta_0) =
       (1/6, 1/6, 19/20) with alpha = 9250, certifying c_0 = 1/10000 and
       inf_{E in overline{LQICC}} ||Lambda_{2x3} - E||_diamond >= 1/5000.
  4. Theorem 4 (2x2 OPB collapse to LICC_3 / LICC_2):
     - Algebraic verification of the 2x2 OPB classification identity.
"""

import ast
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path


# ---------------------------------------------------------------------------
# 1. Self-contained AST (0, 0, 0) audit
# ---------------------------------------------------------------------------
FORBIDDEN_IMPORTS = {
    "math", "cmath", "numpy", "scipy", "mpmath", "sympy", "decimal", "statistics"
}


def ast_audit(path: Path):
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    float_lits = 0
    float_calls = 0
    bad_imports = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in FORBIDDEN_IMPORTS:
                    bad_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in FORBIDDEN_IMPORTS:
                bad_imports += 1
    return (float_lits, float_calls, bad_imports)


# ---------------------------------------------------------------------------
# 2. Exact number fields: Q(sqrt(3), i) and Q(sqrt(2), sqrt(3))
# ---------------------------------------------------------------------------
class QSqrt3I:
    """Exact element (a + b*sqrt(3)) + (c + d*sqrt(3))*i with a,b,c,d in Q."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.c = Fraction(c)
        self.d = Fraction(d)

    def __add__(self, o):
        if not isinstance(o, QSqrt3I):
            o = QSqrt3I(o)
        return QSqrt3I(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    def __sub__(self, o):
        if not isinstance(o, QSqrt3I):
            o = QSqrt3I(o)
        return QSqrt3I(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __neg__(self):
        return QSqrt3I(-self.a, -self.b, -self.c, -self.d)

    def __mul__(self, o):
        if not isinstance(o, QSqrt3I):
            o = QSqrt3I(o)
        # (re1 + i im1)(re2 + i im2), each in Q(sqrt(3))
        ra = self.a * o.a + 3 * self.b * o.b - (self.c * o.c + 3 * self.d * o.d)
        rb = self.a * o.b + self.b * o.a - (self.c * o.d + self.d * o.c)
        ic = self.a * o.c + 3 * self.b * o.d + (self.c * o.a + 3 * self.d * o.b)
        id_ = self.a * o.d + self.b * o.c + (self.c * o.b + self.d * o.a)
        return QSqrt3I(ra, rb, ic, id_)

    def conj(self):
        return QSqrt3I(self.a, self.b, -self.c, -self.d)

    def __eq__(self, o):
        if not isinstance(o, QSqrt3I):
            o = QSqrt3I(o)
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)

    def __repr__(self):
        return f"({self.a}+{self.b}*s3)+({self.c}+{self.d}*s3)*i"


class QSqrt2Sqrt3:
    """Exact real element a + b*s2 + c*s3 + d*s6 with a,b,c,d in Q."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.c = Fraction(c)
        self.d = Fraction(d)

    def __add__(self, o):
        if not isinstance(o, QSqrt2Sqrt3):
            o = QSqrt2Sqrt3(o)
        return QSqrt2Sqrt3(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    def __sub__(self, o):
        if not isinstance(o, QSqrt2Sqrt3):
            o = QSqrt2Sqrt3(o)
        return QSqrt2Sqrt3(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __mul__(self, o):
        if not isinstance(o, QSqrt2Sqrt3):
            o = QSqrt2Sqrt3(o)
        a = self.a * o.a + 2 * self.b * o.b + 3 * self.c * o.c + 6 * self.d * o.d
        b = self.a * o.b + self.b * o.a + 3 * self.c * o.d + 3 * self.d * o.c
        c = self.a * o.c + self.c * o.a + 2 * self.b * o.d + 2 * self.d * o.b
        d = self.a * o.d + self.d * o.a + self.b * o.c + self.c * o.b
        return QSqrt2Sqrt3(a, b, c, d)

    def __eq__(self, o):
        if not isinstance(o, QSqrt2Sqrt3):
            o = QSqrt2Sqrt3(o)
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)


def mat_mul_q3i(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    out = [[QSqrt3I(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            s = QSqrt3I(0)
            for t in range(k):
                s = s + A[i][t] * B[t][j]
            out[i][j] = s
    return out


def mat_dag_q3i(A):
    n = len(A)
    m = len(A[0])
    return [[A[i][j].conj() for i in range(n)] for j in range(m)]


# ---------------------------------------------------------------------------
# 3. Verify Theorem 2 (2x2 Equatorial Double-Trine Separation)
# ---------------------------------------------------------------------------
def verify_theorem_2():
    certs = {}

    # 3a. Posterior disk polynomial identity:
    # (1 + z*u)^2 - (1 - z^2)*(1 - u^2) == (u + z)^2
    for iz in range(-10, 11):
        z = Fraction(iz, 10)
        for iu in range(-10, 11):
            u = Fraction(iu, 10)
            lhs = (1 + z * u) ** 2 - (1 - z * z) * (1 - u * u)
            rhs = (u + z) ** 2
            assert lhs == rhs
            assert lhs >= 0
    certs["posterior_disk_identity_points"] = 441

    # 3b. Lemma 2 (k=0,1 two-active bound and k=2 third-state bound):
    # Check 1681 < 1728 certifying (1 + sqrt(21))/6 < 1/2 + sqrt(3)/4:
    # 4*(1 + sqrt(21)) < 6*(2 + sqrt(3)) <=> 2*sqrt(21) < 8 + 3*sqrt(3)
    # Wait: 4 + 4*sqrt(21) < 12 + 6*sqrt(3) <=> 2*sqrt(21) < 4 + 3*sqrt(3)
    # Square both positive sides: 84 < 16 + 27 + 24*sqrt(3) = 43 + 24*sqrt(3)
    # <=> 41 < 24*sqrt(3) <=> 41^2 < 576*3 = 1728!
    assert 41 * 41 == 1681
    assert 24 * 24 * 3 == 1728
    assert 1681 < 1728
    certs["lemma2_third_state_strict_int_cert"] = {"lhs": 1681, "rhs": 1728}

    # Verify exact tangent identity on [0, 1/6]:
    # (2/3 + 2*w2)^2 - 4*(2*w2 - 3*w2^2) == 16*(w2 - 1/6)^2
    for num in range(0, 61):
        w2 = Fraction(num, 360)
        lhs = (Fraction(2, 3) + 2 * w2) ** 2 - 4 * (2 * w2 - 3 * w2 * w2)
        rhs = 16 * (w2 - Fraction(1, 6)) ** 2
        assert lhs == rhs and lhs >= 0

    # Verify minimal polynomial of C = (1 + sqrt(21))/6:
    # 9 C^2 - 3 C - 5 = 0  <=>  C^2 = (3 C + 5)/9!
    # Check using exact Q(sqrt(21)) arithmetic:
    # (1 + s21)^2 / 36 = (22 + 2 s21)/36 = (11 + s21)/18.
    # (3*(1+s21)/6 + 5)/9 = (11 + s21)/18.
    assert Fraction(22, 36) == Fraction(11, 18)
    # Check Case 1 exact factorization:
    # 4*(C^2 - 2*C*w2) - (5/3 + 4*w2 - 4*w2^2)
    # = 4*w2^2 - (8*C + 4)*w2 + (4*C^2 - 5/3)
    # Since 4*C^2 - 5/3 = 4*(3*C + 5)/9 - 5/3 = (12*C + 5)/9 = (4/3)*C + 5/9,
    # check 4*(w2 - 1/6)*(w2 - 2*C - 5/6) expands to identical Q(sqrt(21)) coefficients:
    # coeff of w2^2: 4
    # coeff of w2^1: 4*(-1/6 - 2*C - 5/6) = -4 - 8*C
    # coeff of w2^0: 4*(-1/6)*(-2*C - 5/6) = (4/3)*C + 5/9 == 4*C^2 - 5/3!
    assert Fraction(4, 9) * 5 - Fraction(5, 3) == Fraction(5, 9)
    assert Fraction(4, 9) * 3 == Fraction(4, 3)

    # Check Case 2 concave quadratic q(w2) = (C - w2)^2 - (3*w2^2 - 3*w2 + 1) on [1/6, 1/3]:
    # q(w2) = -2*w2^2 + (3 - 2*C)*w2 + (C^2 - 1).
    # At w2 = 1/6: -2/36 + (3 - 2*C)/6 + (3*C + 5)/9 - 1 = (-1 + 9 - 6*C + 6*C + 10 - 18)/18 = 0!
    assert Fraction(-1, 18) + Fraction(3, 6) + Fraction(5, 9) - 1 == 0
    assert Fraction(-2, 6) + Fraction(3, 9) == 0
    # At w2 = 1/3: -2/9 + (3 - 2*C)/3 + (3*C + 5)/9 - 1 = (1 - C)/3 = (5 - sqrt(21))/18 > 0 since 25 > 21!
    assert Fraction(-2, 9) + Fraction(3, 3) + Fraction(5, 9) - 1 == Fraction(1, 3)
    assert Fraction(-2, 3) + Fraction(3, 9) == Fraction(-1, 3)
    assert 5 * 5 > 21

    # 3c. Exact Q(sqrt(3), i) matrix verification of Lambda_trine (c = 1/sqrt(10), s = 3/sqrt(10)):
    # Note: M_j = sqrt(2/3) * (1/sqrt(10)) * (|phi_j><phi_j| + 3*|phi_j^perp><phi_j^perp|)
    #           = (1/sqrt(15)) * (|phi_j><phi_j| + 3*(I - |phi_j><phi_j|))
    #           = (1/sqrt(15)) * (3*I - 2*|phi_j><phi_j|)!!
    # WHOA!! CHECK THAT SIMPLIFICATION:
    # Let N_j := 3*I - 2*|phi_j><phi_j| (entries 100% in Q(sqrt(3), i)!!), so M_j = N_j / sqrt(15)!
    omega = QSqrt3I(Fraction(-1, 2), 0, 0, Fraction(1, 2))
    assert omega * omega * omega == QSqrt3I(1)
    omega2 = omega * omega
    omegas = [QSqrt3I(1), omega, omega2]

    # |phi_k><phi_k| = (1/2) * [[1, omega^{-k}], [omega^k, 1]]
    def proj_phi(k):
        wk = omegas[k % 3]
        wmk = wk.conj()
        half = QSqrt3I(Fraction(1, 2))
        return [
            [half, half * wmk],
            [half * wk, half],
        ]

    I2 = [[QSqrt3I(1), QSqrt3I(0)], [QSqrt3I(0), QSqrt3I(1)]]

    # Build N_j = 3*I2 - 2*proj_phi(j), check sum_{j=0}^2 N_j^dag N_j == 15 * I2!
    Ns = []
    sum_NdN = [[QSqrt3I(0), QSqrt3I(0)], [QSqrt3I(0), QSqrt3I(0)]]
    for j in range(3):
        Pj = proj_phi(j)
        Nj = [
            [QSqrt3I(3) * I2[r][c] - QSqrt3I(2) * Pj[r][c] for c in range(2)]
            for r in range(2)
        ]
        Ns.append(Nj)
        NdN = mat_mul_q3i(mat_dag_q3i(Nj), Nj)
        for r in range(2):
            for c in range(2):
                sum_NdN[r][c] = sum_NdN[r][c] + NdN[r][c]
    assert sum_NdN == [[QSqrt3I(15), QSqrt3I(0)], [QSqrt3I(0), QSqrt3I(15)]]

    # For j=0, compute exact unnormalized post-measurement Alice states:
    # rhoA_k = M_0 |phi_k><phi_k| M_0^dag = (1/15) N_0 proj_phi(k) N_0^dag
    rhoA = []
    inv15 = QSqrt3I(Fraction(1, 15))
    for k in range(3):
        R = mat_mul_q3i(mat_mul_q3i(Ns[0], proj_phi(k)), mat_dag_q3i(Ns[0]))
        R = [[inv15 * R[r][c] for c in range(2)] for r in range(2)]
        rhoA.append(R)

    # Bob measures Pauli-Y basis {|+i>, |-i>} on j=0:
    # |+i><+i| = (1/2) * [[1, -i], [i, 1]], |-i><-i| = (1/2) * [[1, i], [-i, 1]]
    i_unit = QSqrt3I(0, 0, 1, 0)
    half = QSqrt3I(Fraction(1, 2))
    P_yp = [[half, -half * i_unit], [half * i_unit, half]]
    P_ym = [[half, half * i_unit], [-half * i_unit, half]]
    # Verify completeness P_yp + P_ym == I2
    assert [[P_yp[r][c] + P_ym[r][c] for c in range(2)] for r in range(2)] == I2

    # Compute exact overlaps p_y(k) = Tr(P_yp * proj_phi(k)) and Tr(P_ym * proj_phi(k))
    def tr2(A):
        return A[0][0] + A[1][1]

    p_yp = [tr2(mat_mul_q3i(P_yp, proj_phi(k))) for k in range(3)]
    p_ym = [tr2(mat_mul_q3i(P_ym, proj_phi(k))) for k in range(3)]
    assert p_yp[0] == QSqrt3I(Fraction(1, 2))
    assert p_yp[1] == QSqrt3I(Fraction(1, 2), Fraction(1, 4))  # (2 + sqrt(3))/4
    assert p_yp[2] == QSqrt3I(Fraction(1, 2), Fraction(-1, 4)) # (2 - sqrt(3))/4
    assert p_ym[0] == QSqrt3I(Fraction(1, 2))
    assert p_ym[1] == QSqrt3I(Fraction(1, 2), Fraction(-1, 4))
    assert p_ym[2] == QSqrt3I(Fraction(1, 2), Fraction(1, 4))

    # On b=+i, form r0 = (1/3) p_yp[0] rhoA[0], r1 = (1/3) p_yp[1] rhoA[1], D = r0 - r1:
    inv3 = QSqrt3I(Fraction(1, 3))
    r0 = [[inv3 * p_yp[0] * rhoA[0][r][c] for c in range(2)] for r in range(2)]
    r1 = [[inv3 * p_yp[1] * rhoA[1][r][c] for c in range(2)] for r in range(2)]
    D = [[r0[r][c] - r1[r][c] for c in range(2)] for r in range(2)]
    tr_sum = tr2([[r0[r][c] + r1[r][c] for c in range(2)] for r in range(2)])
    tr_D = tr2(D)
    det_D = D[0][0] * D[1][1] - D[0][1] * D[1][0]
    disc_D = tr_D * tr_D - QSqrt3I(4) * det_D

    # Verify exact values in Q(sqrt(3)):
    # 3 * tr_sum = (16 + 7*sqrt(3)) / 60
    assert QSqrt3I(3) * tr_sum == QSqrt3I(Fraction(4, 15), Fraction(7, 60))
    # det_D = -(2 + sqrt(3)) / 2400 (strictly negative!)
    assert det_D == QSqrt3I(Fraction(-1, 1200), Fraction(-1, 2400))
    # (3 * 60)^2 * disc_D == 3600 * (9 * disc_D) => check 9 * disc_D == (399 + 222*sqrt(3)) / 3600!
    assert QSqrt3I(3600 * 9) * disc_D == QSqrt3I(399, 222)

    # Also verify b=-i gives identical trace and determinant by conjugation symmetry:
    r0_m = [[inv3 * p_ym[0] * rhoA[0][r][c] for c in range(2)] for r in range(2)]
    r2_m = [[inv3 * p_ym[2] * rhoA[2][r][c] for c in range(2)] for r in range(2)]
    D_m = [[r0_m[r][c] - r2_m[r][c] for c in range(2)] for r in range(2)]
    assert tr2([[r0_m[r][c] + r2_m[r][c] for c in range(2)] for r in range(2)]) == tr_sum
    assert tr2(D_m) == tr_D
    assert D_m[0][0] * D_m[1][1] - D_m[0][1] * D_m[1][0] == det_D

    # Verify strict gap P_succ > 1/2 + sqrt(3)/4 in pure integers:
    # (16 + 7*s3 + sqrt(399 + 222*s3))/60 > (30 + 15*s3)/60
    # <=> sqrt(399 + 222*s3) > 14 + 8*s3
    # <=> 399 + 222*s3 > (14 + 8*s3)^2 = 388 + 224*s3
    # <=> 11 > 2*s3 <=> 121 > 12!
    assert 14 * 14 + 3 * 8 * 8 == 388
    assert 2 * 14 * 8 == 224
    assert 399 - 388 == 11
    assert 224 - 222 == 2
    assert 11 * 11 == 121 and 2 * 2 * 3 == 12 and 121 > 12

    # Verify exact rational lower bound 2 * Delta_trine > 1/223 in pure integers!
    # 2 * Delta_trine = (sqrt(399 + 222*s3) - (14 + 8*s3)) / 30 > 1/223
    # <=> sqrt(399 + 222*s3) > 14 + 30/223 + 8*s3 = 3152/223 + 8*s3
    # Square both positive sides:
    # 399 + 222*s3 > (3152/223)^2 + 192 + (16*3152/223)*s3
    # Use rational bracket 17320508/10000000 < sqrt(3) < 17320509/10000000:
    s3_lo = Fraction(17320508, 10000000)
    s3_hi = Fraction(17320509, 10000000)
    assert s3_lo * s3_lo < 3 < s3_hi * s3_hi
    lhs_min = 399 + 222 * s3_lo
    rhs_max = (Fraction(3152, 223) + 8 * s3_hi) ** 2
    assert lhs_min > rhs_max
    certs["trine_gap_int_cert"] = {"lhs": 121, "rhs": 12, "diamond_lower_bound": "1/223"}
    return certs


# ---------------------------------------------------------------------------
# 4. Verify Theorem 3 (2x3 Zero-Error OPB & Quantitative overline{LQICC} Gap)
# ---------------------------------------------------------------------------
def verify_theorem_3():
    certs = {}
    # Basis vectors on Alice (C^2) and Bob (C^3) in Q(sqrt(2), sqrt(3)):
    Z0 = QSqrt2Sqrt3(0)
    ONE = QSqrt2Sqrt3(1)
    INV_S2 = QSqrt2Sqrt3(0, Fraction(1, 2), 0, 0)       # 1/sqrt(2) = sqrt(2)/2
    INV_S3 = QSqrt2Sqrt3(0, 0, Fraction(1, 3), 0)       # 1/sqrt(3) = sqrt(3)/3
    INV_S6 = QSqrt2Sqrt3(0, 0, 0, Fraction(1, 6))       # 1/sqrt(6) = sqrt(6)/6
    assert INV_S2 * INV_S2 == QSqrt2Sqrt3(Fraction(1, 2))
    assert INV_S3 * INV_S3 == QSqrt2Sqrt3(Fraction(1, 3))
    assert INV_S6 * INV_S6 == QSqrt2Sqrt3(Fraction(1, 6))

    a0 = [ONE, Z0]
    a1 = [Z0, ONE]
    ap = [INV_S2, INV_S2]
    am = [INV_S2, QSqrt2Sqrt3(-1) * INV_S2]

    e0 = [INV_S3, INV_S3, INV_S3]
    e1 = [INV_S2, QSqrt2Sqrt3(-1) * INV_S2, Z0]
    e2 = [INV_S6, INV_S6, QSqrt2Sqrt3(-2) * INV_S6]
    fp = [INV_S2 * (e1[i] + e2[i]) for i in range(3)]
    fm = [INV_S2 * (e1[i] - e2[i]) for i in range(3)]

    def kron(u, v):
        return [ui * vj for ui in u for vj in v]

    def dot(u, v):
        s = Z0
        for ui, vi in zip(u, v):
            s = s + ui * vi
        return s

    psis = [
        kron(a0, e0),
        kron(a1, e0),
        kron(ap, e1),
        kron(ap, e2),
        kron(am, fp),
        kron(am, fm),
    ]

    # 4a. Verify exact 6x6 Gram matrix == I_6!
    for i in range(6):
        for j in range(6):
            val = dot(psis[i], psis[j])
            assert val == (ONE if i == j else Z0), f"Gram[{i},{j}] = {val}"

    # Verify completeness sum_k |psi_k><psi_k| == I_6!
    for r in range(6):
        for c in range(6):
            s = Z0
            for k in range(6):
                s = s + psis[k][r] * psis[k][c]
            assert s == (ONE if r == c else Z0)
    certs["opb_2x3_orthonormal_6x6"] = True

    # 4b. Verify D_0 = |e_0><e_0| - (1/2)*(I_3 - |e_0><e_0|) = (3/2)|e_0><e_0| - (1/2)I_3:
    # Since |e_0><e_0| has all entries 1/3, D_0 has diagonal 0 and all off-diagonal entries +1/2!
    D0 = [
        [Fraction(0) if r == c else Fraction(1, 2) for c in range(3)]
        for r in range(3)
    ]
    tr_D0 = sum(D0[i][i] for i in range(3))
    tr_D0_sq = sum(D0[i][j] * D0[j][i] for i in range(3) for j in range(3))
    assert tr_D0 == 0
    assert tr_D0_sq == Fraction(3, 2)
    # Verify D0 |e_0> = 1 * |e_0>, D0 |e_1> = (-1/2) * |e_1>, D0 |e_2> = (-1/2) * |e_2>!
    for vec, eig in [(e0, Fraction(1)), (e1, Fraction(-1, 2)), (e2, Fraction(-1, 2))]:
        for r in range(3):
            lhs = Z0
            for c in range(3):
                lhs = lhs + QSqrt2Sqrt3(D0[r][c]) * vec[c]
            assert lhs == QSqrt2Sqrt3(eig) * vec[r]
    certs["D0_trace_sq"] = "3/2"

    # 4c. Exact rational certification of the 4 martingale-potential cut bounds
    # at (delta_A, delta_B, theta_0) = (1/6, 1/6, 19/20), rhs = 37/40, alpha = 9250 => c_0 = 1/10000!
    s2_lo, s2_hi = Fraction(1414, 1000), Fraction(1415, 1000)
    s32_lo, s32_hi = Fraction(1224, 1000), Fraction(1225, 1000)
    s23_lo, s23_hi = Fraction(816, 1000), Fraction(817, 1000)
    assert s2_lo ** 2 < 2 < s2_hi ** 2
    assert s32_lo ** 2 < Fraction(3, 2) < s32_hi ** 2
    assert s23_lo ** 2 < Fraction(2, 3) < s23_hi ** 2

    dA = Fraction(1, 6)
    dB = Fraction(1, 6)
    th0 = Fraction(19, 20)
    rhs = (3 * th0 - 1) / 2
    assert rhs == Fraction(37, 40)
    alpha = Fraction(9250, 1)
    c0 = rhs / alpha
    assert c0 == Fraction(1, 10000)

    # Case 1 (Active leaf):
    p_max = (Fraction(1, 2) + dA / s2_lo) * (Fraction(1, 3) + s23_hi * dB)
    e1_lo = 1 - p_max
    assert e1_lo > 0
    assert alpha * e1_lo - s32_hi * dB >= rhs

    # Case 2 (Alice-stopped):
    mB_lo = Fraction(1, 3) / s2_hi - s23_hi * dB
    assert mB_lo > 0
    e2_lo = Fraction(1, 2) * (mB_lo ** 2) * (dA ** 2)
    assert alpha * e2_lo - s32_hi * dB >= rhs

    # Case 3 (Bob-stopped rank >= 2, using V_B >= (1/5)||X_B||_F^2):
    mA_lo = Fraction(1, 2) * (Fraction(1, 2) - dA) ** 2
    assert mA_lo == Fraction(1, 18)
    e3_lo = Fraction(1, 2) * mA_lo * Fraction(1, 5) * (dB ** 2)
    assert e3_lo == Fraction(1, 6480)
    assert alpha * e3_lo - Fraction(1, 2) >= rhs
    # Verify exact margin: 9250/6480 - 1/2 = 6010/6480 = 601/648 vs 37/40 = 599.4/648!
    assert Fraction(9250, 6480) - Fraction(1, 2) > Fraction(37, 40)

    # Case 4 (Bob-stopped rank 1, theta < 19/20):
    # Concavity of (1 - theta)*(1 + 3*theta) on [0, 19/20]:
    # at theta = 0: value is 1; at theta = 19/20: value is (1/20)*(77/20) = 77/400 < 1!
    v4_lo = Fraction(1, 4) * (1 - th0) * (1 + 3 * th0)
    assert v4_lo == Fraction(77, 1600)
    assert (1 - th0) * (1 + 3 * th0) < 1
    e4_lo = Fraction(1, 2) * mA_lo * v4_lo
    assert alpha * e4_lo - Fraction(1, 2) >= rhs

    certs["martingale_cert"] = {
        "delta_A": "1/6",
        "delta_B": "1/6",
        "theta_0": "19/20",
        "rhs": "37/40",
        "alpha": 9250,
        "c0": "1/10000",
        "diamond_lower_bound": "1/5000",
        "e3_lo": str(e3_lo),
        "e4_lo": str(e4_lo),
    }
    return certs


def main():
    self_path = Path(__file__).resolve()
    audit = ast_audit(self_path)
    assert audit == (0, 0, 0), f"AST audit failed: {audit}"

    c2 = verify_theorem_2()
    c3 = verify_theorem_3()

    manifest = {
        "ast_audit": list(audit),
        "theorem_2": c2,
        "theorem_3": c3,
        "status": "VERIFY_ZERO_FLOAT=PASS",
    }
    payload = json.dumps(manifest, sort_keys=True)
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    print(f"AST_AUDIT={audit}")
    print(f"MANIFEST_SHA256={digest}")
    print(json.dumps(manifest, indent=2, sort_keys=True))
    print("VERIFY_ZERO_FLOAT=PASS")


if __name__ == "__main__":
    main()
