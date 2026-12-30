"""Independent 256 bit ball arithmetic point check of the four symmetry reduced certificates.

No import from, and no code shared with, verify_sym_cap256.py.  Differences by design:
  * every projector comes from Gram-Schmidt on explicit column vectors, not from A(A*A)^(-1)A*;
  * the order three element of dimension five is used through closed form eigenvectors;
  * the Clifford unitaries come from averaging a seed matrix over the Heisenberg group (Schur),
    not from a cyclic vector recurrence, and the cube root branch is found from the ranks;
  * all N(N-1)/2 pairs are formed from explicit D x D matrices; no orbit or omitted pair shortcut;
  * the omitted pair list is read only to measure the completion map and to report those pairs.

This checks the stored dyadic center.  It does not replace the contraction proof: it shows that the
center is a frame to about 2^-155, not that an exact frame exists.
"""
import os
for _k in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '1'
import argparse
import copy
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx

LIMIT = '1e-45'
CERTS = Path(__file__).resolve().parent.parent / 'certificates' / 'cap_reduced'
FILES = ('5_23_2_c3.json', '7_47_3_varw.json', '6_36_2_wh.json', '8_64_3_wh.json')


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(val: str) -> None:
    raise ValueError(f'Non-standard JSON numeric constant rejected: {val!r}')


def _unique_object(items):
    _require(len(dict(items)) == len(items), 'duplicate JSON key')
    return dict(items)


def _loads_strict(text: str):
    return json.loads(text, object_pairs_hook=_unique_object, parse_constant=_reject_json_constant)


def _require_int(val, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f'Expected integer for {name}, got {type(val).__name__}: {val!r}')
    return val


def _validate_cert(cert) -> tuple[int, int, int]:
    _require(isinstance(cert, dict), 'certificate must be a JSON object')
    d = _require_int(cert.get('D'), 'D')
    n = _require_int(cert.get('N'), 'N')
    k = _require_int(cert.get('k'), 'k')
    coords = cert.get('coords')
    _require(isinstance(coords, list), 'coords must be a list')
    for idx, z in enumerate(coords):
        _require_int(z, f'coords[{idx}]')
    if d in (5, 7):
        pivots = cert.get('pivots')
        _require(isinstance(pivots, list), 'pivots must be a list')
        for r_idx, row in enumerate(pivots):
            _require(isinstance(row, list), f'pivots[{r_idx}] must be a list')
            for c_idx, val in enumerate(row):
                _require_int(val, f'pivots[{r_idx}][{c_idx}]')
        omit = cert.get('omit')
        _require(isinstance(omit, list), 'omit must be a list')
        for idx, val in enumerate(omit):
            _require_int(val, f'omit[{idx}]')
        if d == 5:
            swap = cert.get('swap')
            _require(isinstance(swap, list), 'swap must be a list')
            for r_idx, row in enumerate(swap):
                _require(isinstance(row, list), f'swap[{r_idx}] must be a list')
                for c_idx, val in enumerate(row):
                    _require_int(val, f'swap[{r_idx}][{c_idx}]')
        else:
            _require_int(cert.get('tan_half'), 'tan_half')
    elif d in (6, 8):
        basis = cert.get('basis')
        _require(isinstance(basis, list), 'basis must be a list')
        for r_idx, row in enumerate(basis):
            _require(isinstance(row, list), f'basis[{r_idx}] must be a list')
            for c_idx, val in enumerate(row):
                _require_int(val, f'basis[{r_idx}][{c_idx}]')
    else:
        raise ValueError(f'Unsupported dimension D={d}')
    return d, n, k


def demand(ok, text):
    if not ok:
        raise ValueError('AUDIT FAILURE: ' + text)


def cis(num, den):
    """exp(2 pi i num/den)"""
    angle = 2 * arb.pi() * num / den
    return acb(angle.cos(), angle.sin())


# Vectors are plain lists of acb.
def inner(u, v):
    s = acb(0)
    for a, b in zip(u, v):
        s += a.conjugate() * b
    return s


def orthonormal(vectors):
    out = []
    for v in vectors:
        w = list(v)
        for q in out:
            c = inner(q, w)
            w = [a - c * b for a, b in zip(w, q)]
        n2 = inner(w, w).real
        demand(n2 > 0, 'dependent columns')          # proves the rank of the span
        n = n2.sqrt()
        out.append([a / n for a in w])
    return out


def projector(vectors):
    d = len(vectors[0])
    basis = orthonormal(vectors)
    M = acb_mat(d, d)
    for i in range(d):
        for j in range(d):
            s = acb(0)
            for q in basis:
                s += q[i] * q[j].conjugate()
            M[i, j] = s
    return M


def dagger(M):
    return acb_mat([[M[i, j].conjugate() for i in range(M.nrows())] for j in range(M.ncols())])


def ident(d, c=1):
    M = acb_mat(d, d)
    for i in range(d):
        M[i, i] = c
    return M


class Largest:
    """Maximum of rigorous upper bounds; a non finite value is fatal."""
    def __init__(self):
        self.v = arb(0)

    def see(self, z):
        u = z.abs_upper()
        demand(u.is_finite(), 'non finite value')
        if u > self.v:
            self.v = u


def matrix_max(M):
    b = Largest()
    for z in M.entries():
        b.see(z)
    return b.v


def reals(cert):
    q = arb(2) ** 160
    return [arb(_require_int(z, 'coords')) / q for z in cert['coords']]


def graph_plane(d, k, pivots, chunk):
    """Columns with the identity on the pivot rows and free entries, row by row, elsewhere."""
    free = sorted(set(range(d)) - set(pivots))
    cols = [[acb(0)] * d for _ in range(k)]
    for c, r in enumerate(pivots):
        cols[c][r] = acb(1)
    it = iter(chunk)
    for r in free:
        for c in range(k):
            re = next(it)
            cols[c][r] = acb(re, next(it))
    return cols


def frame_5_23(cert):
    x = reals(cert)
    rot = acb_mat(5, 5)
    for j in range(3):
        rot[(j + 1) % 3, j] = 1
    half = arb(3).sqrt() / 2
    rot[3, 3] = rot[4, 4] = -arb(1) / 2
    rot[3, 4], rot[4, 3] = half, -half
    demand(matrix_max(rot * rot * rot - ident(5)) < arb('1e-70'), 'C^3')
    P = []
    for b in range(7):
        A = projector(graph_plane(5, 2, cert['pivots'][b], x[12 * b:12 * b + 12]))
        P += [A, rot * A * dagger(rot), dagger(rot) * A * rot]
    # Closed form columns 0 and 3 of the spectral projector for the eigenvalue omega^j, j = 1, 2.
    def eigencolumns(j):
        w = cis(-j, 3)
        a = [acb(1) / 3, w / 3, w * w / 3, acb(0), acb(0)]
        lam = cis(j, 3)                              # rot b = lam b on span(e3,e4), b = (1/2, s i/2)
        s = 1 if j == 1 else -1
        b = [acb(0), acb(0), acb(0), acb(arb(1) / 2), acb(0, arb(s) / 2)]
        for v in (a, b):
            image = [sum((rot[r, c] * v[c] for c in range(5)), acb(0)) for r in range(5)]
            demand(all((p - lam * q).abs_upper() < arb('1e-70') for p, q in zip(image, v)), 'eigenvector')
        return a, b
    t = 84
    for f in range(2):
        lines = []
        for j in (1, 2):
            pair = eigencolumns(j)
            lead = cert['swap'][f][j - 1]
            z = acb(x[t], x[t + 1])
            t += 2
            lines.append([p + z * q for p, q in zip(pair[lead], pair[1 - lead])])
        P.append(projector(lines))
        demand(matrix_max(rot * P[-1] - P[-1] * rot) < arb('1e-70'), 'fixed plane commutes with C')
    demand(t == 92, 'coordinate count')
    # The canonical normal pair, stated directly.
    W = acb_mat(5, 5)                               # W = W1 + i W2
    for j in range(3):
        W[j, j] = cis(j, 3) * (arb(2) / 5).sqrt()
    c = 1 / arb(5).sqrt()
    W[3, 3], W[4, 4] = c, -c
    W[3, 4] = W[4, 3] = acb(0, c)
    turned = matrix_max(rot * W * dagger(rot) - W * cis(-1, 3))
    demand(turned < arb('1e-70'), 'C must rotate the normal plane by 120 degrees')
    fixed = Largest()
    fixed.see((W * P[21]).trace())
    fixed.see((W * P[22]).trace())
    return P, W, dict(C_rotates_W_by_minus_120_defect=turned, fixed_plane_normal_trace=fixed.v)


def frame_7_47(cert):
    x = reals(cert)
    P = [projector(graph_plane(7, 3, cert['pivots'][b], x[24 * b:24 * b + 24])) for b in range(47)]
    a, b = x[1128], x[1129]
    s = arb(2) / 7
    angle = 2 * (arb(_require_int(cert['tan_half'], 'tan_half')) / arb(2) ** 160).atan()    # tan half angle, recovered as an angle
    W1, W2 = acb_mat(7, 7), acb_mat(7, 7)
    for j in range(3):
        th = angle + 2 * arb.pi() * j / 3
        W1[j, j], W2[j, j] = s.sqrt() * th.cos(), s.sqrt() * th.sin()
    u = (s - a * a).sqrt()
    for r, (p, q) in ((3, (a, b)), (5, (u, -a * b / u))):
        z = (s - p * p - q * q).sqrt()
        W1[r, r], W1[r + 1, r + 1] = p, -p
        W2[r, r], W2[r + 1, r + 1] = q, -q
        W2[r, r + 1] = W2[r + 1, r] = z
    ident_err = Largest()
    ident_err.see(matrix_max(W1 * W1 + W2 * W2 - ident(7, s)))
    for M, g in ((W1.trace(), 0), (W2.trace(), 0), ((W1 * W1).trace(), 1), ((W2 * W2).trace(), 1), ((W1 * W2).trace(), 0)):
        ident_err.see(M - g)
    demand(ident_err.v < arb('1e-70'), 'normal identities')
    return P, W1 + W2 * acb(0, 1), dict(normal_identity_defect=ident_err.v)


def frame_wh(cert, images, ranks):
    """images = ((a,b,r),(c,e,s)): X -> w^r X^a Z^b, Z -> w^s X^c Z^e, w = exp(pi i/D)."""
    d = cert['D']
    X, Z = acb_mat(d, d), acb_mat(d, d)
    for j in range(d):
        X[(j + 1) % d, j] = 1
        Z[j, j] = cis(j, d)
    def power(M, n):
        R = ident(d)
        for _ in range(n % d):
            R = R * M
        return R
    def image(row):
        p, q, r = row
        return power(X, p) * power(Z, q) * cis(r, 2 * d)
    A, B = image(images[0]), image(images[1])
    small = arb('1e-65')
    demand(matrix_max(power(A, d - 1) * A - ident(d)) < small and matrix_max(power(B, d - 1) * B - ident(d)) < small, 'orders')
    demand(matrix_max(B * A - A * B * cis(1, d)) < small, 'commutation relation')
    # Schur average: T = sum A^i B^j E00 (X^i Z^j)^* intertwines; unique up to scale.
    seed = acb_mat(d, d)
    seed[0, 0] = 1
    T = acb_mat(d, d)
    for i in range(d):
        for j in range(d):
            T += power(A, i) * power(B, j) * seed * dagger(power(X, i) * power(Z, j))
    TT = (T * dagger(T))[0, 0].real
    demand(TT > 0 and T[0, 0].abs_lower() > 0, 'intertwiner vanishes')
    T = T * (T[0, 0].conjugate() / abs(T[0, 0]) / TT.sqrt())           # unitary with positive (0,0) entry
    demand(matrix_max(T * dagger(T) - ident(d)) < small and matrix_max(T * X - A * T) < small
           and matrix_max(T * Z - B * T) < small, 'Clifford unitary')
    cube = (T * T * T)[0, 0]
    demand(matrix_max(T * T * T - ident(d, cube)) < small, 'cube is scalar')
    root = cube ** (arb(-1) / 3)
    hits = []
    for branch in range(3):
        C = T * root * cis(branch, 3)
        E = [(ident(d) + C * cis(-j, 3) + C * C * cis(-2 * j, 3)) * (arb(1) / 3) for j in range(3)]
        if all((M.trace() - n).abs_upper() < small for M, n in zip(E, ranks)):
            hits.append((C, E))
    demand(len(hits) == 1, 'rank pattern must single out one cube root')
    C, E = hits[0]
    x = iter(reals(cert))
    lines = []
    for j, cols in enumerate(cert['basis']):
        if not cols:
            continue
        demand(len(cols) == ranks[j], 'eigenspace basis size')
        v = [E[j][i, cols[0]] for i in range(d)]
        for c in cols[1:]:
            re = next(x)
            z = acb(re, next(x))
            v = [p + z * E[j][i, c] for i, p in enumerate(v)]
        lines.append(v)
    demand(next(x, None) is None, 'unused coordinates')
    P0 = projector(lines)
    comm = matrix_max(C * P0 - P0 * C)
    P = []
    for a in range(d):
        for b in range(d):
            U = power(X, a) * power(Z, b)
            P.append(U * P0 * dagger(U))
    # Group sum recomputed from the explicit matrices.
    total = arb(0)
    for Q in P[1:]:
        total += (P0 * Q).trace().real
    want = Fraction(d * cert['k'] ** 2 - cert['k'])
    return P, None, dict(commutator_with_C=comm, sum_over_nonzero_labels=str(want),
                         group_sum_defect=(total - int(want)).abs_upper())


def completion_diagnostic(cert, P):
    """Floating singular values of the map sending omitted pair errors to the completion equations."""
    d, n, k = cert['D'], cert['N'], cert['k']
    Q = np.array([[[complex(float(P[a][i, j].real.mid()), float(P[a][i, j].imag.mid())) for j in range(d)] for i in range(d)] for a in range(n)])
    Q = Q - np.eye(d) * k / d
    G = np.einsum('aij,bji->ab', Q, Q).real
    K = G + k * (d - k) / (d * (n - 1))
    U = np.einsum('ab,bij->aij', np.linalg.inv(K), Q)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    if n == 23:
        turn = lambda i: i if i > 20 else i - i % 3 + (i + 1) % 3
        seen, orbits = set(), []
        for p in pairs:
            if p not in seen:
                o = {p}
                for _ in range(2):
                    p = tuple(sorted(map(turn, p)))
                    o.add(p)
                seen |= o
                orbits.append(sorted(o))
        demand(sorted(map(len, orbits)) == [1] + [3] * 84 and len(seen) == 253, 'pair orbits')
        # Orbit numbering of the certificate: increasing smallest pair.
    else:
        orbits = [[p] for p in pairs]
    omitted = [orbits[o] for o in cert['omit']]
    columns = []
    for o in omitted:
        inc = np.zeros(n)
        M = np.zeros((d, d), complex)
        for a, b in o:
            inc[a] += 1
            inc[b] += 1
            M += Q[a] @ U[b] + Q[b] @ U[a]
        columns.append(np.concatenate([inc, M.real.ravel(), M.imag.ravel()]))
    sv = np.linalg.svd(np.array(columns).T, compute_uv=False)
    sk = np.linalg.eigvalsh(K)
    demand(bool(np.isfinite(Q).all()) and bool(np.isfinite(sv).all()) and bool(np.isfinite(sk).all()), 'non finite diagnostic')
    demand(sv[-1] > 1e-3 and sk[0] > 1e-3, 'completion map must be injective')
    return omitted, dict(unknown_pair_classes=len(omitted), omitted_pairs=sum(map(len, omitted)),
                         completion_sigma_min=f'{sv[-1]:.6g}', K_eigenvalue_min=f'{sk[0]:.6g}')


def audit_cert(cert, name):
    start = time.time()
    d, n, k = _validate_cert(cert)
    if d == 5:
        P, W, extra = frame_5_23(cert)
    elif d == 7:
        P, W, extra = frame_7_47(cert)
    elif d == 6:
        P, W, extra = frame_wh(cert, ((1, 5, -1), (3, 4, -6)), (3, 1, 2))
    else:
        P, W, extra = frame_wh(cert, ((1, 3, -7), (7, 6, 4)), (3, 2, 3))
    demand(len(P) == n and all(M.nrows() == M.ncols() == d for M in P), 'projector list')
    tau = Fraction(k * (n * k - d), d * (n - 1))
    t = arb(tau.numerator) / tau.denominator
    herm, idem, trace, pair = Largest(), Largest(), Largest(), Largest()
    S = acb_mat(d, d)
    for M in P:
        herm.see(matrix_max(M - dagger(M)))
        idem.see(matrix_max(M * M - M))
        trace.see(M.trace() - k)
        S += M
    tight = matrix_max(S - ident(d, arb(n * k) / d))
    smallest, count, omitted_max = None, 0, Largest()
    omitted = set()
    if d in (5, 7):
        om, diag = completion_diagnostic(cert, P)
        extra.update(diag)
        omitted = {p for o in om for p in o}
    flat = [M.entries() for M in P]
    for i in range(n):
        for j in range(i + 1, n):
            ov = acb.dot(flat[i], [z for row in zip(*P[j].tolist()) for z in row]) if hasattr(acb, 'dot') else \
                sum((flat[i][a * d + b] * flat[j][b * d + a] for a in range(d) for b in range(d)), acb(0))
            pair.see(ov - t)
            if (i, j) in omitted:
                omitted_max.see(ov - t)
            sep = (2 * k - 2 * ov.real).lower()       # squared Frobenius distance for rank k projectors
            smallest = sep if smallest is None or sep < smallest else smallest
            count += 1
    demand(count == n * (n - 1) // 2, 'pair count')
    demand(smallest > 1, 'distinctness')
    if W is not None:
        normal = Largest()
        for M in P:
            normal.see((W * M).trace())
        extra['normal_trace_all_planes'] = normal.v
        demand(normal.v < arb(LIMIT), 'normal traces')
        extra['omitted_pair_defect'] = omitted_max.v
    bounds = dict(hermitian=herm.v, idempotent=idem.v, trace=trace.v, tight=tight, pair=pair.v)
    demand(all(v < arb(LIMIT) for v in bounds.values()), 'tolerance ' + str(bounds))
    show = lambda v: v.str(5, radius=False) if isinstance(v, arb) else v
    return dict(file=name, D=d, N=n, k=k, tau=str(tau), projectors=n, pairs_checked=count, precision=ctx.prec,
                threads=ctx.threads, rank=k, **{a + '_max': show(v) for a, v in bounds.items()},
                min_squared_distance=show(smallest), **{a: show(v) for a, v in extra.items()},
                limit=LIMIT, seconds=round(time.time() - start, 2), verdict='PASS')


def audit(name):
    cert = _loads_strict((CERTS / name).read_text())
    return audit_cert(cert, name)


def selftest():
    base = _loads_strict((CERTS / '6_36_2_wh.json').read_text())

    def must_reject(label, fn):
        try:
            fn()
        except ValueError as exc:
            print(f'audit negative {label} REJECT {exc}', flush=True)
            return
        raise RuntimeError(f'audit corruption accepted: {label}')

    must_reject('JSON NaN', lambda: _loads_strict('{"D": NaN}'))
    must_reject('JSON Infinity', lambda: _loads_strict('{"D": Infinity}'))
    must_reject('JSON -Infinity', lambda: _loads_strict('{"D": -Infinity}'))
    bad_bool_d = copy.deepcopy(base)
    bad_bool_d['D'] = True
    must_reject('bool D', lambda: audit_cert(bad_bool_d, 'bad_bool_d'))
    bad_bool_c = copy.deepcopy(base)
    bad_bool_c['coords'][0] = True
    must_reject('bool coord', lambda: audit_cert(bad_bool_c, 'bad_bool_c'))
    bad_shifted = copy.deepcopy(base)
    bad_shifted['coords'][0] += 2 ** 120
    must_reject('corrupted coordinate', lambda: audit_cert(bad_shifted, 'bad_shifted'))
    print('ALL AUDIT CONTROLS PASS', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--threads', type=int, choices=[1], default=1)
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    ctx.prec, ctx.threads = 256, 1
    if args.selftest:
        selftest()
        sys.exit(0)
    rows = [audit(f) for f in FILES]
    for r in rows:
        print(json.dumps(r))
    print(json.dumps(dict(certificates=len(rows), projectors=sum(r['projectors'] for r in rows),
                          pairs=sum(r['pairs_checked'] for r in rows), verdict='ALL PASS')))
    sys.exit(0)
