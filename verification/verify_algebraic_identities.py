#!/usr/bin/env python3
"""Exact SymPy and integer verification of the algebraic identities and structural lemmas."""
import itertools as it
import sys
import numpy as np
import sympy as sp

R = sp.Rational
S = sp.sqrt
I = sp.I


def ok(name, cond):
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        sys.exit(1)


def zero(M):
    return all(sp.simplify(sp.expand(x)) == 0 for x in M)


def E(D, a, b):
    M = sp.zeros(D)
    M[a, b] = 1
    return M


def herm_basis(D, field):
    """Orthonormal basis of Hermitian matrices over R, C, or H under Re tr(AB)."""
    Z = sp.zeros(D)
    B = [(E(D, a, a), Z, Z, Z) for a in range(D)]
    mult = {"R": 1, "C": 2, "H": 4}[field]
    for a in range(D):
        for b in range(a + 1, D):
            B.append(((E(D, a, b) + E(D, b, a)) / S(2), Z, Z, Z))
            for c in range(1, mult):
                T = [Z] * 4
                T[c] = (E(D, a, b) - E(D, b, a)) / S(2)
                B.append(tuple(T))
    return B


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def verify_theorems():
    # 1. Contraction identity basis sums over R, C, H
    for field, dim_fn, Ds in (
        ("R", lambda D: D * (D + 1) // 2, (2, 3, 5)),
        ("C", lambda D: D * D, (2, 3, 5)),
        ("H", lambda D: D * (2 * D - 1), (2, 3)),
    ):
        for D in Ds:
            B = herm_basis(D, field)
            ok(f"dim Herm_{D}({field})", len(B) == dim_fn(D))
            G = sp.Matrix(
                len(B),
                len(B),
                lambda i, j: qmul(B[i], B[j])[0].trace() if i <= j else 0,
            )
            ok(
                f"orthonormal basis {field} D={D}",
                all(G[i, j] == (i == j) for i in range(len(B)) for j in range(i, len(B))),
            )
            T = [sp.zeros(D)] * 4
            for b in B:
                T = [x + y for x, y in zip(T, qmul(b, b))]
            ok(
                f"sum E_a^2 = (dim/D) I over {field}, D={D}",
                T[0] == R(dim_fn(D), D) * sp.eye(D) and all(zero(t) for t in T[1:]),
            )

    # 2. Simplex and centered-Gram scalar identities
    D, N, k, n = sp.symbols("D N k n", positive=True)
    beta = k * (D - k) / D
    alpha = N * beta / (N - 1)
    tau = k * (N * k - D) / (D * (N - 1))
    ok("tau - k^2/D = -beta/(N-1)", sp.simplify(tau - k**2 / D + beta / (N - 1)) == 0)
    ok("Gram diagonal alpha(1-1/N) = beta", sp.simplify(alpha * (1 - 1 / N) - beta) == 0)
    ok("Gram off-diagonal -alpha/N = tau-k^2/D", sp.simplify(-alpha / N - (tau - k**2 / D)) == 0)
    p = sp.symbols("p")
    q = p - k / D
    ok(
        "Q^2 = (1-2k/D)Q + k(D-k)/D^2 mod (p^2-p)",
        sp.simplify(sp.rem(sp.expand(q**2 - (1 - 2 * k / D) * q - k * (D - k) / D**2), p**2 - p, p)) == 0,
    )
    ok("sum Q_i^2 coeff = alpha(N-1)/D", sp.simplify(N * k * (D - k) / D**2 - alpha * (N - 1) / D) == 0)
    ok("complement: n/D - 1/D - (N-1)/D = (n-N)/D", sp.simplify(n / D - 1 / D - (N - 1) / D - (n - N) / D) == 0)

    # 3. Theorem 6 pseudoinverse and recovery identity
    m = 4
    a = sp.symbols("a", positive=True)
    g = sp.symbols("g0:6")
    idx = list(it.combinations(range(m), 2))
    sol = sp.solve(
        [sum(g[idx.index(tuple(sorted((i, j))))] for j in range(m) if j != i) for i in range(m)],
        g,
        dict=True,
    )[0]
    H = sp.Matrix(m, m, lambda i, j: 0 if i == j else g[idx.index(tuple(sorted((i, j))))]).subs(sol)
    J = sp.ones(m)
    K = H + a * sp.eye(m)
    G = K - a * J / m
    ok("K 1 = alpha 1 and G 1 = 0", zero(K * sp.ones(m, 1) - a * sp.ones(m, 1)) and zero(G * sp.ones(m, 1)))
    Ki = K.inv()
    ok("I - alpha K^-1 = H K^-1", zero((sp.eye(m) - a * Ki - H * Ki).applyfunc(sp.cancel)))
    Gp = (Ki - J / (a * m)).applyfunc(sp.cancel)
    ok("G (K^-1 - J/(alpha N)) G = G", zero((G * Gp * G - G).applyfunc(sp.cancel)))

    # 4. Normal systems for c = 1, 2
    def chk_normals(name, W, dim):
        c_val = len(W)
        T = sp.zeros(dim)
        for w in W:
            T += w * w
        ok(
            name,
            all(w.H == w and sp.simplify(w.trace()) == 0 for w in W)
            and all(
                sp.simplify(sp.expand((W[i] * W[j]).trace()) - (i == j)) == 0
                for i in range(c_val)
                for j in range(c_val)
            )
            and zero(T - R(c_val, dim) * sp.eye(dim)),
        )

    for dim in (2, 4, 6, 8):
        chk_normals(
            f"c=1, D={dim}: S/sqrt(D)",
            [sp.diag(*[(1 if i < dim // 2 else -1) / S(dim) for i in range(dim)])],
            dim,
        )

    for dim in range(3, 10):
        r = S(R(2, dim))
        A = sp.zeros(dim)
        B = sp.zeros(dim)
        s = 0
        if dim % 2:
            for j in range(3):
                A[j, j] = r * sp.cos(2 * sp.pi * R(j, 3))
                B[j, j] = r * sp.sin(2 * sp.pi * R(j, 3))
            s = 3
        for i in range(s, dim, 2):
            A[i, i] = r / S(2)
            A[i + 1, i + 1] = -r / S(2)
            B[i, i + 1] = B[i + 1, i] = r / S(2)
        chk_normals(f"c=2, D={dim}", [A, B], dim)

    # 5. Theorems A, B, 3 (F1, F2, F3), 4 (EDF + MUB), bordered Singer q=5
    d_sym = sp.symbols("d", positive=True)
    v = D * d_sym + 1
    t = -1 / v
    a2 = (1 - t**2) / d_sym
    ok("Theorem A half-rank bucket value", sp.simplify(1 / (4 * d_sym) - (D / 4) / (D * d_sym)) == 0)
    ok("Theorem B bordered overlap", sp.simplify(D * t**2 - a2 + D / v) == 0 and sp.simplify(D * t + D / v) == 0)
    ok("Theorem B tight sum", sp.simplify(v * t + 1) == 0)

    for L in range(1, 61):
        mod_n = 2 * L * L + 1
        A_set = list(range(L))
        B_set = [L * j for j in range(1, L + 1)]
        diffs = sorted(
            [(b - a_v) % mod_n for a_v in A_set for b in B_set]
            + [(a_v - b) % mod_n for a_v in A_set for b in B_set]
        )
        if diffs != list(range(1, mod_n)):
            ok(f"K_ll labelling l={L}", False)
    ok("F1/F2 K_ll labelling mod 2l^2+1 for l=1..60", True)

    for blocks, mod_n in (
        ([[0, 1], [2, 4], [12, 20]], 25),
        ([[pow(35, i, 97) * b % 97 for b in (1, 3, 44, 57)] for i in range(3)], 97),
    ):
        diffs = sorted(
            (x - y) % mod_n
            for a_i in range(3)
            for b_i in range(3)
            if a_i != b_i
            for x in blocks[a_i]
            for y in blocks[b_i]
        )
        ok(f"Theorem 4 external difference family mod {mod_n}", diffs == list(range(1, mod_n)))

    aa = 8 * S(3)
    y = (1 - aa) + I * S(2 * aa - 1)
    X6 = sp.Matrix(3, 3, lambda i, j: 0 if i == j else aa)
    Y6 = sp.Matrix(3, 3, lambda i, j: aa if i == j else y)
    B6 = sp.Matrix(sp.BlockMatrix([[X6 - sp.eye(3), Y6], [Y6.H, sp.eye(3) - X6]]))
    ok("Bordered Singer (6,32,3): (31B)^2 = 961 I", zero((B6 * B6 - 961 * sp.eye(6)).applyfunc(sp.expand)))


def verify_cubes_and_quaternion():
    # Signed hypercubes Q_1 .. Q_7 (F3 induction)
    f = [0, 1]
    for d in range(1, 8):
        n = 1 << (d - 1)
        q = d * n
        low = [f[i] for i in range(2 * n) if i.bit_count() % 2 == 0]
        high = [f[i] for i in range(2 * n) if i.bit_count() % 2 == 1]
        ok(
            f"F3 cube Q_{d} alpha-labelling endpoints",
            len(set(f)) == 2 * n
            and min(f) == 0
            and max(f) == q
            and max(low) < min(high)
            and max(low) < (q + n) // 2
            and q - min(high) < (q + n) // 2,
        )
        diffs = [(f[i] - f[i ^ (1 << b)]) % (2 * q + 1) for i in range(2 * n) for b in range(d)]
        ok(f"F3 cube Q_{d} directed residues mod {2 * q + 1}", sorted(diffs) == list(range(1, 2 * q + 1)))
        ok(
            f"F3 cube Q_{d} distinguished matching",
            sorted(abs(f[i] - f[i + n]) for i in range(n)) == list(range((q - n) // 2 + 1, (q + n) // 2 + 1)),
        )
        A = np.zeros((2 * n, 2 * n), int)
        for i in range(2 * n):
            for b in range(d):
                A[i, i ^ (1 << b)] = (-1) ** ((i % (1 << b)).bit_count())
        ok(f"F3 cube Q_{d} signed adjacency A^2 = {d}I", np.array_equal(A, A.T) and np.array_equal(A @ A, d * np.eye(2 * n, dtype=int)))
        f = [v + (q + 2 * n) * (i.bit_count() % 2) for i, v in enumerate(f)] + [f[i ^ n] + (q + n) // 2 for i in range(2 * n)]

    # Quaternionic symplectic embedding D = 1..8
    units = [
        ([[1, 0], [0, 1]], [[0, 0], [0, 0]]),
        ([[0, 0], [0, 0]], [[1, 0], [0, -1]]),
        ([[0, 1], [-1, 0]], [[0, 0], [0, 0]]),
        ([[0, 0], [0, 0]], [[0, 1], [1, 0]]),
    ]
    for d in range(1, 9):
        S_mat = np.zeros((2 * d, 2 * d), int)
        T_mat = S_mat.copy()
        B = []
        for i in range(d):
            a = S_mat * 0
            a[2 * i, 2 * i] = a[2 * i + 1, 2 * i + 1] = 1
            B.append((a, a * 0, 1))
        for i, j in it.combinations(range(d), 2):
            for r_blk, t_blk in units:
                a, b = S_mat * 0, S_mat * 0
                a[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = r_blk
                b[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = t_blk
                B.append((a + a.T, b - b.T, 2))
        for a, b, m in B:
            S_mat += (2 // m) * (a @ a - b @ b)
            T_mat += (2 // m) * (a @ b + b @ a)
        F = np.array([np.r_[a.ravel(), b.ravel()] for a, b, m in B])
        ok(
            f"Quaternionic embedding D={d} (basis={len(B)})",
            len(B) == d * (2 * d - 1)
            and np.array_equal(F @ F.T, np.diag([2 * m for a, b, m in B]))
            and np.array_equal(S_mat, 2 * (2 * d - 1) * np.eye(2 * d, dtype=int))
            and not np.any(T_mat),
        )


if __name__ == "__main__":
    verify_theorems()
    verify_cubes_and_quaternion()
    print("ALL ALGEBRAIC IDENTITIES PASS")
