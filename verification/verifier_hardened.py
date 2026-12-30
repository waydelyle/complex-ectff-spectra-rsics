#!/usr/bin/env python3
"""
Hardened verifier, version 2, for complex equichordal tight fusion frames (D, N, k).

Hardened verification invariants:
  V1  a minimal polynomial must have degree >= 1, be squarefree and irreducible over Q
      (two implementations must agree);
  V2  the generator must be a real root that is selected explicitly, or the only real root.  The root is
      isolated by a Sturm count and by exact opposite signs at adjacent dyadics, repeated in 256 bit balls.
      Every sqrt argument must be fixed by conjugation and strictly positive at that root;
  V3  certificate strings go through a whitelist arithmetic parser.  Nothing is evaluated as code;
  V4  every norm and maximum rejects a non finite entry;
  V5  each rejection carries a gate name, and the selftest demands the intended gate;
  V6  FLINT runs on one thread.  Any other request is refused.

Exact arithmetic.  Values live in A = Q[h]/(p) [s_1,...,s_m] / (s_i^2 - r_i), a free module with basis
h^j * (product of distinct s_i).  Each s_i is I or the positive root of a radicand r_i in earlier generators.
Sending h to the selected real root and s_i to its root is a ring homomorphism from A to C which carries the
formal conjugation (I -> -I) to complex conjugation.  A residual with zero normal form is therefore exactly
zero.  A residual with nonzero normal form is never accepted, so missing relations between radicals can cause
a rejection, not a false pass.  Roots of unity use p = cyclotomic polynomial instead and I = a power of zeta.

Modes: exact, cap, cap-legacy, selftest.
"""
import os
for _k in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[_k] = '1'
import argparse
import ast
import copy
import hashlib
import json
import math
import pathlib
import re
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq, fmpq_poly, fmpz, fmpz_poly

VERSION = 'v2-hardened'
MAX_THREADS = 1


class Reject(ValueError):
    """A failed check.  The gate says which check failed."""
    def __init__(self, gate, message):
        super().__init__(f'[{gate}] {message}')
        self.gate = gate


def require(cond, gate, message):
    if not cond:
        raise Reject(gate, message)


def set_context(prec, threads):
    require(type(prec) is int and 256 <= prec <= 8192, 'precision', f'at least 256 bits required, got {prec}')
    require(type(threads) is int and 1 <= threads <= MAX_THREADS, 'threads', f'exactly one FLINT thread allowed, got {threads}')
    ctx.prec = prec
    ctx.threads = 1


def assert_context():
    require(ctx.prec >= 256, 'precision', 'precision changed during the run')
    require(ctx.threads == 1, 'threads', 'thread count changed during the run')


def triple(data, dmin, nmin):
    require(type(data) is dict, 'schema', 'certificate must be an object')
    for q in ('D', 'N', 'k'):
        require(type(data.get(q)) is int, 'schema', f'{q} must be an integer')
    D, N, k = data['D'], data['N'], data['k']
    require(dmin <= D <= 64 and 1 <= k < D and nmin <= N <= D * D and N * k >= D, 'triple', f'invalid triple {(D, N, k)}')
    tau = Fraction(k * (N * k - D), D * (N - 1))
    require(tau < k, 'triple', 'tau >= k would allow equal subspaces')
    return D, N, k, tau


# ======================================================================================================
# 1. Finite maxima (V4)
# ======================================================================================================

def max_upper(values, gate='nonfinite'):
    """Rigorous upper bound of max |x|.  A NaN or infinite entry is an error, not a skipped entry."""
    best = arb(0)
    seen = False
    for z in values:
        require(z.is_finite(), gate, 'non finite entry')
        u = z.abs_upper()
        require(u.is_finite(), gate, 'non finite bound')
        if not u <= best:
            best = u
        seen = True
    require(seen, gate, 'empty maximum')
    return best


def mat_inf_norm_upper(M):
    """Rigorous upper bound of the maximum absolute row sum."""
    sums = []
    for i in range(M.nrows()):
        s = arb(0)
        for j in range(M.ncols()):
            z = M[i, j]
            require(z.is_finite(), 'nonfinite', f'non finite matrix entry ({i},{j})')
            s += z.abs_upper()
        sums.append(s.upper())
    return max_upper(sums)


# ======================================================================================================
# 2. Strict parser (V3)
# ======================================================================================================

RESERVED = {'I', 'pi', 'sqrt', 'exp', 'Rational'}
MAX_CHARS, MAX_NODES, MAX_DEPTH, MAX_BITS, MAX_POWER = 200000, 60000, 600, 20000, 400


def parse_tree(text):
    """Return an arithmetic syntax tree or reject.  ast.parse builds a tree; it does not run anything."""
    if type(text) is int:
        return ast.Constant(text)
    require(type(text) is str, 'parser', f'entry of type {type(text).__name__} is not exact')
    require(0 < len(text) <= MAX_CHARS and text.isascii(), 'parser', 'bad length or characters')
    try:
        tree = ast.parse(text.strip(), mode='eval').body
    except (SyntaxError, ValueError, RecursionError, MemoryError) as e:
        raise Reject('parser', f'not an expression: {type(e).__name__}') from None
    stack, count = [(tree, 0)], 0
    while stack:
        node, depth = stack.pop()
        count += 1
        require(count <= MAX_NODES and depth <= MAX_DEPTH, 'parser', 'expression too large')
        if isinstance(node, ast.Constant):
            require(type(node.value) is int, 'parser', f'literal {str(node.value)[:30]!r} is not an integer')
            require(node.value.bit_length() <= MAX_BITS, 'parser', 'integer too large')
        elif isinstance(node, ast.Name):
            pass
        elif isinstance(node, ast.UnaryOp):
            require(isinstance(node.op, (ast.UAdd, ast.USub)), 'parser', 'operator not allowed')
            stack.append((node.operand, depth + 1))
        elif isinstance(node, ast.BinOp):
            require(isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)), 'parser', 'operator not allowed')
            stack += [(node.left, depth + 1), (node.right, depth + 1)]
        elif isinstance(node, ast.Call):
            require(isinstance(node.func, ast.Name) and node.func.id in ('sqrt', 'exp', 'Rational') and not node.keywords,
                    'parser', 'call not allowed')
            require(len(node.args) == (2 if node.func.id == 'Rational' else 1)
                    and not any(isinstance(a, ast.Starred) for a in node.args), 'parser', 'bad argument count')
            stack += [(a, depth + 1) for a in node.args]
        else:
            raise Reject('parser', f'syntax {type(node).__name__} not allowed')
    return tree


def small_int(node):
    sign = 1
    while isinstance(node, ast.UnaryOp):
        sign = -sign if isinstance(node.op, ast.USub) else sign
        node = node.operand
    require(isinstance(node, ast.Constant), 'parser', 'exponent must be an integer literal')
    require(abs(node.value) <= MAX_POWER, 'parser', 'exponent too large')
    return sign * node.value


def walk_arith(node, leaf, call, inverse):
    """Shared evaluation of + - * / ** for ring valued trees."""
    def ev(n):
        if isinstance(n, ast.UnaryOp):
            v = ev(n.operand)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            if isinstance(n.op, ast.Pow):
                e, b = small_int(n.right), ev(n.left)
                if e < 0:
                    b, e = inverse(b), -e
                return b ** e
            a, b = ev(n.left), ev(n.right)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            return a * inverse(b)
        if isinstance(n, ast.Call):
            return call(n, ev)
        return leaf(n)
    return ev(node)


def rational_phase(node):
    """exp argument: a product or quotient of integers with exactly one I and one pi.  Returns r in r*pi*I."""
    r, names = Fraction(1), []
    stack = [(node, False)]
    while stack:
        n, inv = stack.pop()
        if isinstance(n, ast.UnaryOp):
            r = -r if isinstance(n.op, ast.USub) else r
            stack.append((n.operand, inv))
        elif isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Mult, ast.Div)):
            stack += [(n.left, inv), (n.right, inv != isinstance(n.op, ast.Div))]
        elif isinstance(n, ast.Constant):
            require(not inv or n.value != 0, 'division', 'zero denominator in exp')
            r = r / n.value if inv else r * n.value
        elif isinstance(n, ast.Name) and n.id in ('I', 'pi') and not inv:
            names.append(n.id)
        else:
            raise Reject('parser', 'exp argument must be a rational multiple of pi*I')
    require(sorted(names) == ['I', 'pi'], 'parser', 'exp argument must be a rational multiple of pi*I')
    return r


# ======================================================================================================
# 3. Minimal polynomial and selected real root (V1, V2)
# ======================================================================================================

def parse_minpoly(text, var):
    x = fmpq_poly([0, 1])

    def leaf(n):
        if isinstance(n, ast.Constant):
            return fmpq_poly([n.value])
        require(n.id == var, 'minpoly', f'unknown name {n.id} in minimal polynomial')
        return x

    def inverse(p):
        require(p.degree() == 0, 'minpoly', 'only division by a nonzero rational is allowed')
        return fmpq_poly([1 / p[0]])

    def call(n, ev):
        require(n.func.id == 'Rational', 'minpoly', 'coefficients must be rational')
        return ev(n.args[0]) * inverse(ev(n.args[1]))

    p = walk_arith(parse_tree(text), leaf, call, inverse)
    require(p.degree() >= 1, 'minpoly', f'minimal polynomial must have degree >= 1, got {p}')
    require(p.degree() <= 128, 'minpoly', 'degree above 128')
    require(p.gcd(p.derivative()).degree() == 0, 'minpoly', 'minimal polynomial is not squarefree')
    _, factors = p.numer().factor()
    import sympy as sp
    other = sp.Poly([int(c) for c in reversed(p.numer().coeffs())], sp.Symbol('x'), domain='QQ')
    require(len(factors) == 1 and factors[0][1] == 1 and bool(other.is_irreducible), 'minpoly',
            'minimal polynomial is reducible over Q')
    return p / p.leading_coefficient()


def sturm_chain(p):
    chain = [p, p.derivative()]
    while chain[-1].degree() > 0:
        chain.append(-(chain[-2] % chain[-1]))
    return chain


def sgn(q):
    return (q > 0) - (q < 0)


def sturm_count(chain, lo=None, hi=None):
    """Number of real roots in (lo, hi].  None means an infinite endpoint."""
    def variations(t, side):
        if t is None:
            s = [sgn(c.leading_coefficient()) * (side if c.degree() % 2 else 1) for c in chain]
        else:
            s = [sgn(c(t)) for c in chain]
        s = [a for a in s if a]
        return sum(a != b for a, b in zip(s, s[1:]))
    return variations(lo, -1) - variations(hi, 1)


def read_rational(s):
    require(type(s) in (int, str), 'root-selector', 'endpoint must be a string or integer')
    m = re.fullmatch(r'\s*([+-]?\d{1,2000})(?:/(\d{1,2000})|\.(\d{1,2000}))?\s*', str(s), re.ASCII)
    require(m and not (m[2] and int(m[2]) == 0), 'root-selector', f'bad rational {str(s)[:40]!r}')
    if m[3]:
        return fmpq(int(m[1] + m[3]), 10 ** len(m[3]))
    return fmpq(int(m[1]), int(m[2] or 1))


def selector_interval(raw):
    """Accept {"interval": [lo, hi]} or a decimal approximation with at least eight places."""
    if type(raw) is dict:
        require(set(raw) == {'interval'} and type(raw['interval']) is list and len(raw['interval']) == 2, 'root-selector', 'bad selector')
        lo, hi = map(read_rational, raw['interval'])
    else:
        require(type(raw) is str and re.fullmatch(r'[+-]?\d+\.\d{8,}', raw, re.ASCII), 'root-selector', 'decimal selector needs eight places')
        eps = fmpq(1, 10 ** min(len(raw.split('.')[1]) - 1, 40))
        lo, hi = read_rational(raw) - eps, read_rational(raw) + eps
    require(lo < hi, 'root-selector', 'empty selector interval')
    return lo, hi


def select_real_root(p, selectors):
    """Return (ball, report) for exactly one certified real root."""
    chain = sturm_chain(p)
    total = sturm_count(chain)
    require(total >= 1, 'real-root', 'minimal polynomial has no real root')
    if p.degree() == 1:
        q = -p[0]
        for raw in selectors:
            lo, hi = selector_interval(raw)
            require(lo < q < hi, 'root-selector', 'selector misses the root')
        return arb(q), dict(degree=1, real_roots=1, root=str(q))
    if selectors:
        spans = [selector_interval(s) for s in selectors]
        for lo, hi in spans:
            require(sturm_count(chain, lo, hi) == 1, 'root-selector', 'selector interval must contain exactly one real root')
        lo, hi = max(s[0] for s in spans), min(s[1] for s in spans)
        require(lo < hi and sturm_count(chain, lo, hi) == 1, 'root-selector', 'selectors disagree')
        how = 'explicit'
    else:
        require(total == 1, 'root-selector', f'{total} real roots and no selector')
        bound = 1 + max(abs(c) for c in p.coeffs())
        lo, hi, how = -bound, bound, 'unique real root'
    # An irreducible polynomial of degree >= 2 has no rational root, so no exact sign below can be zero.
    bits = 200
    den = fmpz(2) ** bits
    a = -((-lo.p * den) // lo.q)
    b = (hi.p * den) // hi.q
    require(a < b, 'root-selector', 'selector interval too narrow')
    sa, sb = sgn(p(fmpq(a, den))), sgn(p(fmpq(b, den)))
    require(sa * sb == -1, 'root-selector', 'no exact sign change')
    while b - a > 1:
        c = (a + b) // 2
        if sgn(p(fmpq(c, den))) == sa:
            a = c
        else:
            b = c
    require(sturm_count(chain, fmpq(a, den), fmpq(b, den)) == 1, 'real-root', 'Sturm count on the final bracket')
    for n, s in ((a, sa), (b, sb)):
        v = eval_poly(p, arb(n) / arb(den)) * s
        require(v > 0, 'real-root', '256 bit ball sign disagrees with the exact sign')
    ball = arb(arb(a + b).mid(), 1) / arb(2 * den)
    return ball, dict(degree=int(p.degree()), real_roots=total, selection=how, denominator=f'2^{bits}',
                      bracket=[str(a), str(b)], root=ball.str(20, radius=False))


def eval_poly(p, x):
    v = x * 0
    for c in reversed(p.coeffs()):
        v = v * x + arb(c)
    return v


# ======================================================================================================
# 4. Exact ring
# ======================================================================================================

class Ring:
    def __init__(self, modulus=None, root=None, cyclotomic=0):
        self.mod, self.root, self.cyclo = modulus, root, cyclotomic
        self.sq, self.val, self.scalar = [], [], []
        self.primes, self.nested = {}, []
        self.sqrt_count, self.min_radicand = 0, None
        if cyclotomic:
            self.i = self.zeta(Fraction(1, 2))
            self.i_bit = None
        else:
            self.i_bit = self.add_generator(self.const(-1), acb(0, 1))
            self.i = El(self, {1: fmpq_poly([1])})

    def reduce(self, p):
        return p % self.mod if self.mod is not None and p.degree() >= self.mod.degree() else p

    def const(self, c):
        p = fmpq_poly([c])
        return El(self, {0: p} if p else {})

    def variable(self):
        return El(self, {0: self.reduce(fmpq_poly([0, 1]))}).clean()

    def zeta(self, r):
        """exp(r*pi*I) as a power of zeta_n"""
        e = r * self.cyclo / 2
        require(self.cyclo and e.denominator == 1, 'parser', 'root of unity outside the declared field')
        return El(self, {0: self.reduce(fmpq_poly([0] * (int(e) % self.cyclo) + [1]))}).clean()

    def add_generator(self, square, value):
        require(len(self.sq) < 40, 'radicand', 'too many radicals')
        self.sq.append(square)
        self.val.append(value)
        self.scalar.append(square.t[0][0] if set(square.t) == {0} and square.t[0].degree() == 0 else None)
        return len(self.sq) - 1

    def rational_root(self, q):
        """Positive square root of a positive rational through square roots of primes."""
        n = fmpz(q.p * q.q)
        require(n > 0, 'radicand', 'rational radicand not positive')
        outside, mask = fmpq(1, q.q), 0
        r = math.isqrt(int(n))
        if r * r == int(n):
            return self.const(outside * r)
        require(int(n).bit_length() <= 200, 'radicand', 'rational radicand too large to factor')
        for p, e in n.factor():
            outside *= fmpz(p) ** (e // 2)
            if e % 2:
                p = int(p)
                if p not in self.primes:
                    self.primes[p] = self.add_generator(self.const(p), acb(arb(p).sqrt()))
                mask |= 1 << self.primes[p]
        return El(self, {mask: fmpq_poly([outside])})

    def sqrt(self, x):
        require(x.conj() == x, 'radicand', 'square root of a value that is not real')
        v = x.value().real
        require(v.is_finite() and v > 0, 'radicand', f'radicand is not strictly positive: {v.str(8)}')
        self.sqrt_count += 1
        low = v.lower()
        if self.min_radicand is None or low < self.min_radicand:
            self.min_radicand = low
        if set(x.t) == {0} and x.t[0].degree() == 0:
            return self.rational_root(x.t[0][0])
        den = fmpz(1)
        for p in x.t.values():
            for c in p.coeffs():
                den = den.lcm(c.q)
        y = x * self.const(fmpq(den * den))             # integral radicand; sqrt(x) = sqrt(y)/den
        outside = self.const(fmpq(1, den))
        for bit in self.nested:
            if self.sq[bit] == y:
                return outside * El(self, {1 << bit: fmpq_poly([1])})
            w = y * self.sq[bit]                        # sqrt(y) sqrt(r) = sqrt(w) for positive reals
            if set(w.t) == {0} and w.t[0].degree() == 0:
                return outside * self.rational_root(w.t[0][0]) * El(self, {1 << bit: fmpq_poly([1])}) * self.sq[bit].inverse()
        bit = self.add_generator(y, acb(v.sqrt() * arb(den)))
        self.nested.append(bit)
        return outside * El(self, {1 << bit: fmpq_poly([1])})

    def dot(self, pairs):
        """Sum of products.  Products are grouped by the set of nested radicals that occur squared; each such
        square is then replaced once per group, largest generator first."""
        groups = {}
        for a, b in pairs:
            for ma, pa in a.t.items():
                for mb, pb in b.t.items():
                    c, common, deep = pa * pb, ma & mb, 0
                    while common:
                        bit = common.bit_length() - 1
                        common ^= 1 << bit
                        if self.scalar[bit] is None:
                            deep |= 1 << bit
                        else:
                            c = c * self.scalar[bit]
                    acc, m = groups.setdefault(deep, {}), ma ^ mb
                    acc[m] = acc[m] + c if m in acc else c
        while groups:
            deep = max(groups)
            e = El(self, {m: self.reduce(p) for m, p in groups.pop(deep).items()}).clean()
            if deep == 0:
                return e
            top = 1 << (deep.bit_length() - 1)
            acc = groups.setdefault(deep ^ top, {})
            for m, p in (e * self.sq[deep.bit_length() - 1]).t.items():     # radicand uses earlier generators only
                acc[m] = acc[m] + p if m in acc else p
        return self.const(0)


class El:
    __slots__ = ('r', 't')

    def __init__(self, ring, terms):
        self.r, self.t = ring, terms

    def clean(self):
        self.t = {m: p for m, p in self.t.items() if p}
        return self

    def __add__(self, o):
        t = dict(self.t)
        for m, p in o.t.items():
            t[m] = t[m] + p if m in t else p
        return El(self.r, t).clean()

    def __neg__(self):
        return El(self.r, {m: -p for m, p in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        return self.r.dot([(self, o)])

    def __pow__(self, n):
        out, base = self.r.const(1), self
        while n:
            if n & 1:
                out = out * base
            base = base * base
            n >>= 1
        return out

    def __eq__(self, o):
        return isinstance(o, El) and self.r is o.r and not (self - o).t

    __hash__ = None

    def conj(self):
        R = self.r
        if R.cyclo:
            n, t = R.cyclo, {}
            for m, p in self.t.items():
                c = [fmpq(0)] * n
                for j, a in enumerate(p.coeffs()):
                    c[-j % n] += a
                t[m] = R.reduce(fmpq_poly(c))
            return El(R, t).clean()
        return El(R, {m: -p if m & 1 else p for m, p in self.t.items()})      # bit 0 is I; h and all roots are real

    def value(self):
        s = acb(0)
        for m, p in self.t.items():
            v = eval_poly(p, self.r.root) if p.degree() > 0 else arb(p[0])
            v = acb(v)
            bit = 0
            while m:
                if m & 1:
                    v = v * self.r.val[bit]
                m >>= 1
                bit += 1
            s += v
        return s

    def inverse(self):
        R = self.r
        require(bool(self.t), 'division', 'division by zero')
        top = max(self.t).bit_length() - 1
        if top < 0:
            p = self.t[0]
            if p.degree() == 0:
                return R.const(1 / p[0])
            g, s, _ = p.xgcd(R.mod)
            require(g.degree() == 0, 'division', 'divisor is not invertible')
            out = El(R, {0: R.reduce(s / g[0])})
        else:
            b = 1 << top
            u = El(R, {m: p for m, p in self.t.items() if not m & b})
            v = El(R, {m ^ b: p for m, p in self.t.items() if m & b})
            norm = u * u - v * v * R.sq[top]
            out = (u - v * El(R, {b: fmpq_poly([1])})) * norm.inverse()
        require(self * out == R.const(1), 'division', 'inverse check failed')
        return out


SYMBOL_FORMS = ('SYMBOL', 'REAL_ROOT')


class ExactContext:
    """Names, root selection and matrix parsing for one certificate."""
    def __init__(self, data, extra_selector=None):
        symbols = data.get('symbols', {})
        require(type(symbols) is dict, 'schema', 'symbols must be an object')
        free = []
        for name, d in symbols.items():
            require(type(name) is str and re.fullmatch(r'[A-Za-z_]\w{0,30}', name, re.ASCII) and name not in RESERVED, 'schema', 'bad symbol name')
            require(type(d) is str, 'schema', 'definition must be a string')
            if d in SYMBOL_FORMS or d == f"Symbol('{name}', real=True)":       # literal marker, compared and never evaluated
                free.append(name)
        selectors = [data[q] for q in ('real_root', 'root_selector') if q in data] + ([extra_selector] if extra_selector is not None else [])
        self.root_report = None
        modulus = root = None
        if 'minpoly' in data:
            mp = data['minpoly']
            require(type(mp) is dict and set(mp) == {'var', 'poly'} and free == [mp['var']], 'minpoly', 'one declared symbol required')
            modulus = parse_minpoly(mp['poly'], mp['var'])
            root, self.root_report = select_real_root(modulus, selectors)
        else:
            require(not free and not selectors, 'minpoly', 'free symbol or selector without a minimal polynomial')
        self.trees = {}
        order = self.phase_order(data)
        require(not (order and modulus is not None), 'parser', 'exp together with a minimal polynomial is unsupported')
        if order:
            order = math.lcm(order, 4)
            require(order <= 2000, 'parser', 'root of unity order too large')
            z = 2 * arb.pi() / order
            self.R = Ring(fmpq_poly(fmpz_poly.cyclotomic(order)), acb(z.cos(), z.sin()), order)
        else:
            self.R = Ring(modulus, root)
        self.ns = {'I': self.R.i}
        self.cache = {}
        for name, d in symbols.items():
            self.ns[name] = self.R.variable() if name in free else self.entry(d)

    def phase_order(self, data):
        order = 0
        stack = [data.get(q) for q in ('symbols', 'projectors', 'isometries', 'P0', 'X0', 'unitaries')]
        while stack:
            z = stack.pop()
            if type(z) is dict:
                stack += list(z.values())
            elif type(z) is list:
                stack += z
            elif type(z) is str and 'exp' in z:
                for n in ast.walk(parse_tree(z)):
                    if isinstance(n, ast.Call) and n.func.id == 'exp':
                        order = math.lcm(order or 1, (rational_phase(n.args[0]) / 2).denominator)
        return order

    def entry(self, text):
        key = (type(text), text) if type(text) in (int, str) else None
        if key in self.cache:
            return self.cache[key]
        R = self.R

        def leaf(n):
            if isinstance(n, ast.Constant):
                return R.const(n.value)
            require(n.id in self.ns, 'parser', f'unknown name {n.id[:30]!r}')
            return self.ns[n.id]

        def call(n, ev):
            if n.func.id == 'exp':
                return R.zeta(rational_phase(n.args[0]))
            if n.func.id == 'Rational':
                a, b = small_or_big(n.args[0]), small_or_big(n.args[1])
                require(b != 0, 'division', 'zero denominator')
                return R.const(fmpq(a, b))
            return R.sqrt(ev(n.args[0]))

        v = walk_arith(parse_tree(text), leaf, call, El.inverse)
        self.cache[key] = v
        return v

    def matrix(self, rows, nr, nc):
        require(type(rows) is list and len(rows) == nr and all(type(r) is list and len(r) == nc for r in rows), 'schema', f'matrix must be {nr} by {nc}')
        return [[self.entry(z) for z in r] for r in rows]


def small_or_big(node):
    sign = 1
    while isinstance(node, ast.UnaryOp):
        sign = -sign if isinstance(node.op, ast.USub) else sign
        node = node.operand
    require(isinstance(node, ast.Constant), 'parser', 'Rational takes integer literals')
    return sign * node.value


# ======================================================================================================
# 5. Exact verification
# ======================================================================================================

def zero(e, gate, message):
    if e.t:
        v = e.value()
        raise Reject(gate, message + (' (certified nonzero)' if not v.contains(0) else ' (normal form not zero, undecided)'))


def mstar(M):
    return [[M[i][j].conj() for i in range(len(M))] for j in range(len(M[0]))]


def mmul(R, A, B):
    cols = list(zip(*B))
    return [[R.dot(zip(r, c)) for c in cols] for r in A]


def mident(R, n, c=1):
    return [[R.const(c if i == j else 0) for j in range(n)] for i in range(n)]


def mzero(A, B, gate, message):
    for i, (r, s) in enumerate(zip(A, B)):
        for j, (a, b) in enumerate(zip(r, s)):
            zero(a - b, gate, f'{message} at ({i},{j})')


def verify_exact_cert(data, selector=None, prec=256, threads=1):
    set_context(prec, threads)
    D, N, k, tau = triple(data, 2, 2)
    X = ExactContext(data, selector)
    R = X.R
    rat = lambda q: R.const(fmpq(q.numerator, q.denominator))
    fmt = data.get('format', 'projectors')

    def from_isometry(rows, label):
        A = X.matrix(rows, D, k)
        mzero(mmul(R, mstar(A), A), mident(R, k), 'isometry', label)
        return mmul(R, A, mstar(A))

    def listing(name):
        v = data.get(name)
        require(type(v) is list and len(v) == N, 'schema', f'expected {N} {name}')
        return v

    def base():
        require(('P0' in data) != ('X0' in data), 'schema', 'exactly one of P0 and X0 required')
        return X.matrix(data['P0'], D, D) if 'P0' in data else from_isometry(data['X0'], 'X0')

    def projection(P, label):
        mzero(mstar(P), P, 'hermitian', label)
        mzero(mmul(R, P, P), P, 'idempotent', label)
        zero(sum((P[i][i] for i in range(D)), R.const(-k)), 'trace', label)

    largest = []

    def embedding(P):
        M = acb_mat([[z.value() for z in r] for r in P])
        for z in (M * M - M).entries() + (M - M.conjugate().transpose()).entries() + [M.trace() - k]:
            require(z.contains(0), 'embedding', 'numerical value contradicts the exact identity')
            largest.append(z)

    if fmt == 'cyclic_harmonic':
        f = data.get('frequencies')
        require(type(f) is list and len(f) == D and all(type(a) is int for a in f), 'schema', 'frequencies')
        f = [a % N for a in f]
        require(len(set(f)) == D, 'frequencies', 'frequencies must be distinct modulo N')
        P = base()
        projection(P, 'P0')
        for a in range(D):
            zero(P[a][a] - rat(Fraction(k, D)), 'tight', f'diagonal entry {a}')
        buckets = {r: [] for r in range(1, N)}
        for u in range(D):
            for v in range(D):
                if u != v:
                    buckets[(f[u] - f[v]) % N].append((P[u][v], P[u][v].conj()))
        target = rat(Fraction(k * (D - k), D * (N - 1)))
        for r, terms in buckets.items():
            zero(R.dot(terms) - target, 'equichordal', f'difference {r}')
        embedding(P)
        checked = 1
    else:
        if fmt == 'projectors':
            Ps = [X.matrix(m, D, D) for m in listing('projectors')]
        elif fmt == 'isometries':
            Ps = [from_isometry(m, f'isometry {i}') for i, m in enumerate(listing('isometries'))]
        elif fmt == 'group_orbit':
            P, Ps = base(), []
            for i, m in enumerate(listing('unitaries')):
                U = X.matrix(m, D, D)
                mzero(mmul(R, mstar(U), U), mident(R, D), 'unitary', f'U_{i}')
                Ps.append(mmul(R, mmul(R, U, P), mstar(U)))
        else:
            raise Reject('schema', f'unknown format {str(fmt)[:40]!r}')
        for i, P in enumerate(Ps):
            projection(P, f'P_{i}')
            embedding(P)
        S = [[sum((P[a][b] for P in Ps), R.const(0)) for b in range(D)] for a in range(D)]
        mzero(S, [[rat(Fraction(N * k, D) if a == b else Fraction(0)) for b in range(D)] for a in range(D)], 'tight', 'frame sum')
        flat = [[z for r in P for z in r] for P in Ps]
        turned = [[z for c in zip(*P) for z in c] for P in Ps]
        t = rat(tau)
        for i in range(N):
            for j in range(i + 1, N):
                zero(R.dot(zip(flat[i], turned[j])) - t, 'equichordal', f'pair ({i},{j})')
        checked = N * (N - 1) // 2
    bound = max_upper(largest)
    require(bound < arb('1e-40'), 'embedding', 'enclosures at the selected root are too wide')
    assert_context()
    known = {'D', 'N', 'k', 'format', 'symbols', 'minpoly', 'real_root', 'root_selector', 'projectors', 'isometries',
             'P0', 'X0', 'unitaries', 'frequencies', 'note'}
    return dict(mode='exact', format=fmt, D=D, N=N, k=k, tau=str(tau), chordal_sq=str(k - tau), root=X.root_report,
                radicals=len(R.sq) - (0 if R.cyclo else 1), cyclotomic_order=R.cyclo or None, sqrt_checks=R.sqrt_count,
                min_radicand=R.min_radicand.str(5, radius=False) if R.min_radicand is not None else None,
                embedding_defect=bound.str(3, radius=False), pair_identities=checked if fmt != 'cyclic_harmonic' else f'{N - 1} differences',
                ignored_fields=sorted(set(data) - known), threads=ctx.threads, verdict='PASS')


# ======================================================================================================
# 6. Contraction proof
# ======================================================================================================

def probes(n):
    out = []
    for a in range(n):
        for b in range(a + 1):
            for im in range(1 + (a != b)):
                E = acb_mat(n, n)
                E[a, b] = acb(0, 1) if im else acb(1)
                E[b, a] = E[a, b].conjugate()
                out.append(E)
    return out


def check_normals(D, W):
    """Traceless, orthonormal, sum of squares (c/D) I."""
    tol, entries = arb(2) ** -200, []
    S = acb_mat(D, D)
    for i, A in enumerate(W):
        entries += [A.trace()] + (A - A.conjugate().transpose()).entries()
        S += A * A
        entries += [(A * B).trace() - (1 if i == j else 0) for j, B in enumerate(W)]
    for i in range(D):
        S[i, i] -= arb(len(W)) / D
    entries += S.entries()
    require(max_upper(entries) < tol, 'normal-identity', 'normal matrices violate their identities')


def build_normals(D, c, spec):
    if c == 0:
        return []
    if c == 1:
        require(D % 2 == 0, 'normal-domain', 'one normal is impossible in odd dimension')
        H = acb_mat(D, D)
        for i in range(D):
            H[i, i] = (-1 if i < D // 2 else 1) / arb(D).sqrt()
        W = [H]
    else:
        require(c == 2 and type(spec) is dict and type(spec.get('params')) is list, 'schema', 'two normals need W_spec')
        bits, raw, phi = spec.get('scale_bits', 60), spec['params'], spec.get('phi', 0)
        require(type(bits) is int and 30 <= bits <= 1024 and type(phi) is int and all(type(z) is int and abs(z) < 2 ** (bits + 4) for z in raw),
                'schema', 'W_spec integers')
        scale = arb(2) ** bits
        odd = 3 if D % 2 else 0
        blocks = (D - odd) // 2
        require(blocks >= 1 and len(raw) == 2 * (blocks - 1), 'schema', f'expected {2 * (blocks - 1)} normal parameters')
        A, B = acb_mat(D, D), acb_mat(D, D)
        for j in range(odd):
            ang = arb(phi) / scale + 2 * arb.pi() * j / 3
            A[j, j], B[j, j] = (arb(2) / D).sqrt() * ang.cos(), (arb(2) / D).sqrt() * ang.sin()
        target, aa, ab = arb(D - odd) / (2 * D), arb(0), arb(0)
        for b in range(blocks):
            i = odd + 2 * b
            if b == blocks - 1:
                require(aa < target, 'normal-domain', 'last normal block has no real solution')
                x = (target - aa).sqrt()
                y = -ab / x
            else:
                x, y = arb(raw[2 * b]) / scale, arb(raw[2 * b + 1]) / scale
            zz = arb(2) / D - x * x - y * y
            require(zz > 0, 'normal-domain', 'normal block has no real square root')
            z = zz.sqrt()
            A[i, i], A[i + 1, i + 1] = x, -x
            B[i, i], B[i + 1, i + 1] = y, -y
            B[i, i + 1] = B[i + 1, i] = z
            aa += x * x
            ab += x * y
        W = [A, B]
    check_normals(D, W)
    return W


def system(A, D, N, k, mode, W, omitted, pk, pd, tau, values):
    """Equations (optional) and real Jacobian at a point or on a box."""
    width = 2 * D * k
    edges = [(i, j) for j in range(N) for i in range(j)]
    if mode == 'high':
        m = N * k * k + D * D - 1 + (N - 1) * len(W) + len(edges) - len(omitted)
    else:
        m = N * k * k + D * D - 1 + (N - 1) * (N - 2) // 2 - 1
    P = [X * X.conjugate().transpose() for X in A]
    J, F, row = arb_mat(m, N * width), [], 0

    def add(value, parts):
        nonlocal row
        require(row < m, 'internal', 'too many equations')
        if values:
            F.append(value())
        for i, M in parts:
            for e, z in enumerate(M.entries()):
                J[row, i * width + 2 * e] = z.real
                J[row, i * width + 2 * e + 1] = z.imag
        row += 1

    for i, X in enumerate(A):
        H = X.conjugate().transpose() * X
        for E in pk:
            add(lambda: ((E * H).trace() - E.trace()).real, [(i, X * E * 2)])
    S = sum(P, acb_mat(D, D))
    for E in pd:
        add(lambda: ((E * S).trace() - E.trace() * (arb(N * k) / D)).real, [(i, E * X * 2) for i, X in enumerate(A)])
    for H in W:
        for i in range(N - 1):
            add(lambda: (H * P[i]).trace().real, [(i, H * A[i] * 2)])
    for z, (i, j) in enumerate(edges):
        # Standard mode omits a star at the last vertex and the edge (0,1): one odd cycle, invertible incidence.
        skip = z in omitted if mode == 'high' else (j == N - 1 or (i, j) == (0, 1))
        if not skip:
            add(lambda: (P[i] * P[j]).trace().real - tau, [(i, P[j] * A[i] * 2), (j, P[i] * A[j] * 2)])
    require(row == m, 'internal', f'equation count {row} differs from {m}')
    return F, J, P


def right_inverse(J):
    """Exact dyadic proposal for a right inverse.  Only a proposal: the contraction test decides."""
    m, p = J.nrows(), J.ncols()
    A = np.array([[float(J[i, j].mid()) for j in range(p)] for i in range(m)])
    require(np.isfinite(A).all(), 'nonfinite', 'non finite Jacobian midpoint')
    with np.errstate(all='ignore'):
        try:
            L = np.linalg.cholesky(A @ A.T)
            B = np.linalg.solve(L.T, np.linalg.solve(L, A)).T
        except np.linalg.LinAlgError:
            B = np.linalg.pinv(A)
        good = np.isfinite(B).all() and np.abs(np.eye(m) - A @ B).sum(1).max() < 1e-4
    if good:
        return arb_mat(B.tolist())
    old = ctx.prec
    try:
        ctx.prec = 128
        M = arb_mat(m, p, [arb(z.mid()) for z in J.entries()])
        try:
            Q = M.transpose() * (M * M.transpose()).inv()
        except ZeroDivisionError:
            raise Reject('jacobian', 'Jacobian is numerically rank deficient') from None
    finally:
        ctx.prec = old
    require(all(z.is_finite() for z in Q.entries()), 'nonfinite', 'non finite right inverse')
    return arb_mat(p, m, [arb(z.mid()) for z in Q.entries()])


def prove_invertible(M, gate):
    """Every matrix in the ball matrix M is invertible.  Y is an exact dyadic proposal; ||Y M - I|| < 1/2 is the proof."""
    n = M.nrows()
    try:
        Y = arb_mat(n, n, [arb(z.mid()) for z in M.entries()]).inv()
    except ZeroDivisionError:
        raise Reject(gate, 'matrix not provably invertible on the box') from None
    require(all(z.is_finite() for z in Y.entries()), gate, 'non finite midpoint inverse')
    T = arb_mat(n, n, [arb(z.mid()) for z in Y.entries()]) * M
    for i in range(n):
        T[i, i] -= 1
    d = mat_inf_norm_upper(T)
    require(d < arb(1) / 2, gate, f'invertibility not proved on the box, defect {d.str(4, radius=False)}')
    return d


def recover_omitted(P, D, N, k, omitted, pd):
    """Invertible K and L on the box force the errors of all omitted pairs to vanish."""
    Q = []
    for M in P:
        M = acb_mat(M)
        for i in range(D):
            M[i, i] -= arb(k) / D
        Q.append(M)
    beta = arb(k * (D - k)) / (D * (N - 1))
    K = arb_mat(N, N, [(x * y).trace().real + beta for x in Q for y in Q])
    dk = prove_invertible(K, 'completion-K')
    try:
        K = K.inv()                                      # ball enclosure of the inverse of every matrix in K
    except ZeroDivisionError:
        raise Reject('completion-K', 'no inverse enclosure') from None
    require(all(z.is_finite() for z in K.entries()), 'nonfinite', 'non finite inverse enclosure')
    U = [sum((Q[l] * K[l, j] for l in range(N)), acb_mat(D, D)) for j in range(N)]
    edges = [(i, j) for j in range(N) for i in range(j)]
    L = arb_mat(len(omitted), len(omitted))
    for c, z in enumerate(sorted(omitted)):
        i, j = edges[z]
        L[i, c] = L[j, c] = 1
        T = Q[i] * U[j] + Q[j] * U[i]
        for l, E in enumerate(pd):
            L[N + l, c] = (T * E).trace().real
    return dk, prove_invertible(L, 'completion-L')


def verify_cap_cert(data, prec=256, threads=1):
    set_context(prec, threads)
    start = time.time()
    D, N, k, tau_q = triple(data, 3, 4)
    require(N * k > D, 'triple', 'Nk must exceed D')
    bits, raw = data.get('scale_bits', 60), data.get('coords')
    require(type(bits) is int and 30 <= bits <= 1024, 'schema', 'scale_bits')
    width = 2 * D * k
    require(type(raw) is list and len(raw) == N * width, 'schema', f'expected {N * width} coordinates')
    require(all(type(z) is int and abs(z) < 2 ** (bits + 4) for z in raw), 'schema', 'coordinates must be bounded integers')
    c = D * D - N
    mode = data.get('mode', 'high' if c <= 2 else 'standard')
    require(mode in ('standard', 'high'), 'schema', 'unknown mode')
    omitted, W = set(), []
    if mode == 'high':
        require(c in (0, 1, 2), 'schema', 'high mode needs D^2 - N in {0,1,2}')
        piv = data.get('pivots')
        require(type(piv) is list and all(type(z) is int and 0 <= z < N * (N - 1) // 2 for z in piv), 'pivots', 'pivot list')
        omitted = set(piv)
        require(len(piv) == len(omitted) == N + D * D - 1, 'pivots', 'wrong number of pivots or a duplicate')
        W = build_normals(D, c, data.get('W_spec'))
    scale = arb(2) ** bits
    pk, pd = probes(k), probes(D)[:-1]
    tau = arb(tau_q.numerator) / tau_q.denominator

    def frames(coords):
        return [acb_mat(D, k, [acb(coords[a], coords[a + 1]) for a in range(i * width, (i + 1) * width, 2)]) for i in range(N)]

    centre = [arb(z) / scale for z in raw]
    F, J, _ = system(frames(centre), D, N, k, mode, W, omitted, pk, pd, tau, True)
    m, p = J.nrows(), J.ncols()
    eta = max_upper(F)
    require(eta < arb('1e-8'), 'residual', f'residual too large: {eta.str(4, radius=False)}')
    R = right_inverse(J)
    row_sums = []
    for s in range(p):
        row_sums.append(sum((R[s, j].abs_upper() for j in range(m)), arb(0)).upper())
    r_norm = max_upper(row_sums)
    floor = arb(2) ** -200
    r = (eta * 4).upper()
    r = r if r > floor else floor
    radius = (r * r_norm).upper()
    require(radius.is_finite() and radius < arb('1e-2'), 'box', f'box too large: {radius.str(4, radius=False)}')
    box = [arb(z, (r * w).upper()) for z, w in zip(centre, row_sums)]
    _, J, P = system(frames(box), D, N, k, mode, W, omitted, pk, pd, tau, False)
    T = J * R
    for i in range(m):
        T[i, i] -= 1
    kappa = mat_inf_norm_upper(T)
    require(kappa < arb(1) / 2, 'contraction', f'kappa = {kappa.str(4, radius=False)} is not below 1/2')
    require((eta + kappa * r).upper() < r, 'selfmap', 'box is not mapped into itself')
    defects = recover_omitted(P, D, N, k, omitted, pd) if mode == 'high' else None
    assert_context()
    known = {'D', 'N', 'k', 'mode', 'scale_bits', 'coords', 'pivots', 'W_spec'}
    show = lambda z: f'{float(z):.4e}'
    return dict(mode='cap', cap_type=mode, prec_bits=prec, D=D, N=N, k=k, rows_m=m, vars_p=p, eta_inf=show(eta), r_y=show(r),
                coord_rad_max=show(radius), R_inf_norm=show(r_norm), kappa_krawczyk=show(kappa), tau=str(tau_q), chordal_sq=str(k - tau_q),
                omitted_pairs=len(omitted) if mode == 'high' else N,
                completion_defects=[show(z) for z in defects] if defects else None, ignored_fields=sorted(set(data) - known), threads=ctx.threads,
                elapsed_s=round(time.time() - start, 3), verdict='PASS')


# ======================================================================================================
# 7. Files
# ======================================================================================================

def unique_object(items):
    require(len(dict(items)) == len(items), 'schema', 'duplicate JSON key')
    return dict(items)


def refuse_constant(s):
    raise Reject('schema', f'JSON constant {s} not allowed')


def load_json(path):
    return json.loads(pathlib.Path(path).read_text(), object_pairs_hook=unique_object, parse_constant=refuse_constant)


def load_legacy(path):
    path = pathlib.Path(path)
    D, N, k = map(int, path.stem.split('_'))
    data = dict(D=D, N=N, k=k, scale_bits=60, coords=[int(z) for z in path.read_text().split()])
    c = D * D - N
    data['mode'] = 'high' if c <= 2 and D == 2 * k else 'standard'
    if data['mode'] == 'high':
        normals, pivots = path.with_suffix('.aux').read_text().splitlines()
        data['pivots'] = [int(z) for z in pivots.split()]
        if c == 2:
            data['W_spec'] = dict(scale_bits=60, params=[int(z) for z in normals.split()])
    return data


# ======================================================================================================
# 8. Selftest (V5)
# ======================================================================================================

def selftest():
    here = pathlib.Path(__file__).resolve().parent
    fx = here / 'fixtures'
    load = lambda name: load_json(fx / name)
    exact, cap = verify_exact_cert, verify_cap_cert
    positives, negatives = [], []

    tetra = [[['0' if a % 2 != b else f'({1 - 2 * (bin(i & (1 + a // 2)).count("1") % 2)})/sqrt(3)' for b in range(2)]
              for a in range(6)] for i in range(4)]
    iso = dict(D=6, N=4, k=2, format='isometries', isometries=tetra)
    vecs = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    comp = [[[f'({int(a == b)}) - ({v[a] * v[b]})/3' for b in range(3)] for a in range(3)] for v in vecs]
    simplex = dict(D=3, N=4, k=2, format='projectors', projectors=comp)
    singer = dict(D=3, N=7, k=1, format='cyclic_harmonic', frequencies=[0, 1, 3], P0=[['1/3'] * 3 for _ in range(3)])
    fourier = dict(D=3, N=9, k=1, format='projectors', projectors=[])
    # (3,9,1): two entries 1/sqrt(2), third zero, all shifts and cube root phases (uses exp and conjugation).
    for s in range(3):
        for t in range(3):
            M = [['0'] * 3 for _ in range(3)]
            a, b = (s + 1) % 3, (s + 2) % 3
            M[a][a] = M[b][b] = '1/2'
            M[a][b], M[b][a] = f'-exp(2*pi*I*{t}/3)/2', f'-exp(-2*pi*I*{t}/3)/2'
            fourier['projectors'].append(M)
    x3 = dict(symbols={'x': "Symbol('x', real=True)"}, minpoly={'var': 'x', 'poly': 'x**2 - 3'})
    algebraic = dict(D=6, N=4, k=2, format='isometries', real_root='1.73205080756887',
                     isometries=json.loads(json.dumps(tetra).replace('/sqrt(3)', '*x/3'), parse_constant=refuse_constant), **x3)
    cubic = copy.deepcopy(simplex)                       # x is the only real root of x^3 - 2, entries use x^3 = 2
    cubic.update(symbols={'x': 'REAL_ROOT', 's': 'sqrt(x)'}, minpoly={'var': 'x', 'poly': 'x**3 - 2'})
    cubic['projectors'][0][0][0] = 's**6/3'
    nested = copy.deepcopy(simplex)                      # sqrt(3+sqrt5) sqrt(3-sqrt5) = 2
    nested['projectors'][0][0][0] = 'sqrt(3+sqrt(5))*sqrt(3-sqrt(5))/3'

    C4 = np.array([[0, 1, 1, 1], [-1, 0, 1, -1], [-1, -1, 0, 1], [-1, 1, -1, 0]], complex)
    w, v = np.linalg.eigh(0.5 * (np.eye(4) + 1j / math.sqrt(3) * C4))
    v = v[:, w > 0.5]
    coords = []
    for t in range(5):
        for z in (np.exp(2j * math.pi * t * np.arange(1, 5) / 5)[:, None] * v).ravel():
            coords += [round(z.real * 2 ** 60), round(z.imag * 2 ** 60)]
    std = dict(D=4, N=5, k=2, scale_bits=60, coords=coords, mode='standard')

    def pos(name, fn):
        positives.append((name, fn))

    def neg(gate, name, fn):
        negatives.append((gate, name, fn))

    def edit(base, *changes):
        d = copy.deepcopy(base)
        for path, val in changes:
            z = d
            for q in path[:-1]:
                z = z[q]
            if val is None:
                del z[path[-1]]
            else:
                z[path[-1]] = val(z[path[-1]]) if callable(val) else val
        return d

    pos('exact radicals, isometries (6,4,2)', lambda: exact(iso))
    pos('exact rational projectors (3,4,2)', lambda: exact(simplex))
    pos('exact cyclic harmonic (3,7,1)', lambda: exact(singer))
    pos('exact roots of unity (3,9,1)', lambda: exact(fourier))
    pos('exact nested radicals', lambda: exact(nested))
    pos('exact minpoly with selected root (6,4,2)', lambda: exact(algebraic))
    pos('exact minpoly with selected negative root', lambda: exact(edit(algebraic, (['real_root'], '-1.73205080756887'))))
    pos('exact minpoly with unique real root', lambda: exact(cubic))
    pos('exact minpoly degree 6, sidecar selector (4,10,2)', lambda: exact(load('F2_4_10_2.json'), {'interval': ['19/10', '2']}))
    pos('cap standard (4,5,2)', lambda: cap(std))
    pos('cap high, no normal (5,25,2)', lambda: cap(load('5_25_2.json')))
    pos('cap high, one normal (4,15,2)', lambda: cap(load('4_15_2.json')))
    pos('cap high, two normals (4,14,2)', lambda: cap(load('4_14_2.json')))
    pos('cap high, two normals (6,34,3)', lambda: cap(load('6_34_3.json')))
    pos('odd dimension normal pair, D=7', lambda: dict(verdict='PASS' if len(build_normals(7, 2, dict(scale_bits=60, params=[2 ** 58, 2 ** 57]))) == 2 else 'FAIL'))

    zeros = dict(D=5, N=24, k=2, format='projectors', projectors=[[['0'] * 5 for _ in range(5)] for _ in range(24)],
                 symbols={'x': "Symbol('x', real=True)"}, minpoly={'var': 'x', 'poly': '1'})
    neg('minpoly', 'V1 constant minimal polynomial 1 with zero matrices as (5,24,2)', lambda: exact(zeros))
    neg('minpoly', 'V1 zero polynomial', lambda: exact(edit(zeros, (['minpoly', 'poly'], 'x-x'))))
    neg('minpoly', 'V1 reducible x^2-1', lambda: exact(edit(zeros, (['minpoly', 'poly'], 'x**2-1'))))
    neg('minpoly', 'V1 square (x^2-3)^2', lambda: exact(edit(zeros, (['minpoly', 'poly'], '(x**2-3)**2'))))
    neg('minpoly', 'V1 irrational coefficient', lambda: exact(edit(zeros, (['minpoly', 'poly'], 'x**2-sqrt(2)'))))
    neg('idempotent', 'V1 same zero matrix attack with a valid polynomial', lambda: exact(edit(simplex, (['projectors', 0], comp[1]), (['projectors', 0, 0, 0], '1/3'))))
    noreal = dict(D=2, N=2, k=1, format='projectors', symbols={'x': "Symbol('x', real=True)"}, minpoly={'var': 'x', 'poly': 'x**2+2'},
                  projectors=[[['2', 'x'], ['x', '-1']], [['-1', '-x'], ['-x', '2']]])
    neg('real-root', 'V2 x^2 = -2 declared real, all formal identities hold', lambda: exact(noreal))
    neg('root-selector', 'V2 several real roots and no selector', lambda: exact(edit(algebraic, (['real_root'], None))))
    neg('root-selector', 'V2 selector misses every root', lambda: exact(edit(algebraic, (['real_root'], '1.50000000'))))
    neg('root-selector', 'V2 selector covers two roots', lambda: exact(edit(algebraic, (['real_root'], None)), {'interval': ['-2', '2']}))
    neg('minpoly', 'V2 free symbol without a minimal polynomial', lambda: exact(edit(algebraic, (['minpoly'], None), (['real_root'], None))))
    neg('radicand', 'V2 sqrt(-1)', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '2/3+0*sqrt(-1)'))))
    neg('radicand', 'V2 sqrt(0)', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '2/3+sqrt(0)'))))
    neg('radicand', 'V2 sqrt(I)', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '2/3+0*sqrt(I)'))))
    neg('radicand', 'V2 nested sqrt(1-sqrt(2))', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '2/3+0*sqrt(1-sqrt(2))'))))
    signed = dict(algebraic, symbols={**algebraic['symbols'], 's': 'sqrt(x)'})
    pos('radicand sqrt(x) at the positive root', lambda: exact(signed))
    neg('radicand', 'V2 radicand sqrt(x) at the negative root', lambda: exact(edit(signed, (['real_root'], '-1.73205080756887'))))
    marker = here / 'INJECTION_MARKER'
    inj = f"__import__('pathlib').Path({str(marker)!r}).write_text('x')"
    neg('parser', 'V3 code injection through an entry', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], inj))))
    neg('parser', 'V3 code injection through a symbol', lambda: exact(dict(simplex, symbols={'q': inj})))
    neg('parser', 'V3 code injection through the minimal polynomial', lambda: exact(edit(zeros, (['minpoly', 'poly'], inj))))
    neg('parser', 'V3 attribute access', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '(1).__class__'))))
    neg('parser', 'V3 lambda', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '(lambda: 1)()'))))
    neg('parser', 'V3 huge power', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '9**9**9'))))
    neg('parser', 'V3 floating literal', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '0.6666666666666666'))))
    neg('parser', 'V3 JSON float entry', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], 0.5))))
    neg('division', 'division by zero', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '1/(sqrt(4)-2)'))))
    neg('idempotent', 'non idempotent', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], '2/3+1/1000'))))
    neg('hermitian', 'non Hermitian', lambda: exact(edit(simplex, (['projectors', 0, 0, 1], '-1/3+I/100'))))
    neg('trace', 'rank drop', lambda: exact(edit(simplex, (['projectors', 0], [['1', '0', '0'], ['0'] * 3, ['0'] * 3]))))
    neg('isometry', 'isometry of wrong length', lambda: exact(edit(iso, (['isometries', 0, 0, 0], '1'))))
    neg('tight', 'duplicated projector', lambda: exact(edit(simplex, (['projectors', 1], comp[0]))))
    coord = lambda *s: [[str(int(a == b and a in s)) for b in range(4)] for a in range(4)]
    neg('equichordal', 'tight frame with unequal overlaps', lambda: exact(dict(D=4, N=4, k=2, projectors=[coord(0, 1), coord(2, 3), coord(0, 2), coord(1, 3)])))
    neg('equichordal', 'harmonic with a bad difference set', lambda: exact(edit(singer, (['frequencies'], [0, 1, 2]))))
    neg('frequencies', 'harmonic with a repeated frequency', lambda: exact(edit(singer, (['frequencies'], [0, 1, 8]))))

    nan, inf = arb('nan'), arb('inf')
    neg('nonfinite', 'V4 row norm of [[nan],[0]]', lambda: mat_inf_norm_upper(arb_mat(2, 1, [nan, 0])))
    neg('nonfinite', 'V4 row norm of [[0],[nan]]', lambda: mat_inf_norm_upper(arb_mat(2, 1, [0, nan])))
    neg('nonfinite', 'V4 row norm with an infinite entry', lambda: mat_inf_norm_upper(arb_mat(1, 2, [1, inf])))
    neg('nonfinite', 'V4 maximum with NaN last', lambda: max_upper([arb(1), nan]))
    neg('nonfinite', 'V4 maximum with NaN first', lambda: max_upper([nan, arb(1)]))
    neg('nonfinite', 'V4 Jacobian with a NaN', lambda: right_inverse(arb_mat(1, 2, [nan, 1])))

    neg('residual', 'cap coordinate moved by 2^-23', lambda: cap(edit(std, (['coords', 0], lambda z: z + 2 ** 37))))
    neg('residual', 'cap all zero coordinates', lambda: cap(dict(std, coords=[0] * 80)))
    neg('schema', 'cap Boolean coordinate', lambda: cap(edit(std, (['coords', 0], True))))
    neg('jacobian', 'cap zero Jacobian given directly to the preconditioner', lambda: right_inverse(arb_mat(2, 3)))
    neg('precision', 'cap precision below 256', lambda: cap(std, prec=112))
    neg('threads', 'V6 four FLINT threads', lambda: cap(std, threads=4))
    neg('threads', 'V6 two FLINT threads in exact mode', lambda: exact(simplex, threads=2))
    h34, h14, h25 = load('6_34_3.json'), load('4_14_2.json'), load('5_25_2.json')

    neg('contraction', 'cap residual accepted, contraction fails (6,34,3), one coordinate moved by 2^-29',
        lambda: cap(edit(h34, (['coords', 0], lambda z: z + 2 ** (h34['scale_bits'] - 29)))))
    def pivots_without(base, vertex):
        d = copy.deepcopy(base)
        N, need = d['N'], len(d['pivots'])
        edges = [(i, j) for j in range(N) for i in range(j)]
        keep = [z for z in d['pivots'] if vertex not in edges[z]]
        spare = [z for z, e in enumerate(edges) if vertex not in e and z not in set(keep)]
        d['pivots'] = keep + spare[:need - len(keep)]
        return d
    neg('box', 'cap bad pivot set avoiding vertex 0, full run (6,34,3): Jacobian degenerates', lambda: cap(pivots_without(h34, 0)))
    neg('completion-L', 'cap bad pivot set on good planes: singular L (4,14,2)', lambda: recover_at_centre(pivots_without(h14, 0)))
    neg('completion-L', 'cap bad pivot set on good planes: singular L (6,34,3)', lambda: recover_at_centre(pivots_without(h34, 0)))
    pos('completion step alone with the true pivots (6,34,3)', lambda: recover_at_centre(h34))
    neg('completion-K', 'cap duplicated planes in the completion step', lambda: duplicate_planes(std))
    neg('pivots', 'cap duplicated pivot', lambda: cap(edit(h14, (['pivots', 0], h14['pivots'][1]))))
    neg('pivots', 'cap pivot out of range', lambda: cap(edit(h14, (['pivots', 0], 10 ** 6))))
    neg('residual', 'cap altered W normal by 2^-20 (4,14,2)', lambda: cap(edit(h14, (['W_spec', 'params', 0], lambda z: z + 2 ** 40))))
    neg('contraction', 'cap altered W normal by 2^-29 (6,34,3)', lambda: cap(edit(h34, (['W_spec', 'params', 0], lambda z: z + 2 ** 31))))
    neg('normal-domain', 'cap W normal without a real square root', lambda: cap(edit(h14, (['W_spec', 'params', 0], 2 ** 60))))
    neg('normal-domain', 'one normal in odd dimension 5', lambda: build_normals(5, 1, None))
    def bent():
        W = build_normals(6, 1, None)
        W[0][0, 0] += arb(2) ** -100
        check_normals(6, W)
    neg('normal-identity', 'normal matrix with one entry moved by 2^-100', bent)
    neg('schema', 'cap missing normals (4,14,2)', lambda: cap(edit(h14, (['W_spec'], None))))
    neg('schema', 'duplicate JSON key', lambda: json.loads('{"D":1,"D":2}', object_pairs_hook=unique_object, parse_constant=refuse_constant))
    neg('schema', 'JSON NaN', lambda: json.loads('[NaN]', parse_constant=refuse_constant))
    neg('schema', 'JSON Infinity', lambda: json.loads('[Infinity]', parse_constant=refuse_constant))
    neg('schema', 'JSON -Infinity', lambda: json.loads('[-Infinity]', parse_constant=refuse_constant))
    neg('schema', 'exact Boolean D', lambda: exact(edit(simplex, (['D'], True))))
    neg('parser', 'V3 Boolean matrix entry', lambda: exact(edit(simplex, (['projectors', 0, 0, 0], True))))
    neg('schema', 'cap NaN coordinate', lambda: cap(edit(std, (['coords', 0], float('nan')))))
    neg('schema', 'cap Infinity coordinate', lambda: cap(edit(std, (['coords', 0], float('inf')))))

    bad = 0
    print(f'=== {VERSION}: positive controls ===')
    for name, fn in positives:
        try:
            ok = fn()['verdict'] == 'PASS'
            text = 'PASS'
        except Exception as e:
            ok, text = False, f'{type(e).__name__}: {e}'
        bad += not ok
        print(f'  [{"OK" if ok else "FAIL"}] {name}: {text}', flush=True)
    print('=== hostile controls: the intended gate must fire ===')
    for gate, name, fn in negatives:
        try:
            fn()
            ok, text = False, 'ACCEPTED'
        except Reject as e:
            ok, text = e.gate == gate, str(e)
        except Exception as e:
            ok, text = False, f'unexpected {type(e).__name__}: {e}'
        bad += not ok
        print(f'  [{"OK" if ok else "FAIL"}] {name} -> {text[:150]}', flush=True)
    clean = not marker.exists()
    print(f'  [{"OK" if clean else "FAIL"}] no injected code ran')
    bad += not clean
    gates = sorted({g for g, _, _ in negatives})
    print(f'gates exercised: {", ".join(gates)}')
    print(f'FLINT threads {ctx.threads}, precision {ctx.prec}')
    print(f'=== {"SELFTEST COMPLETE" if not bad else "SELFTEST FAILED"}: {len(positives)} positive, {len(negatives)} hostile, {bad} failures ===')
    return bad


def recover_at_centre(d):
    set_context(256, 1)
    D, N, k = d['D'], d['N'], d['k']
    x = [arb(z) / arb(2) ** d['scale_bits'] for z in d['coords']]
    w = 2 * D * k
    P = []
    for i in range(N):
        A = acb_mat(D, k, [acb(x[a], x[a + 1]) for a in range(i * w, (i + 1) * w, 2)])
        P.append(A * A.conjugate().transpose())
    recover_omitted(P, D, N, k, set(d['pivots']), probes(D)[:-1])
    return dict(verdict='PASS')


def duplicate_planes(std):
    set_context(256, 1)
    D, N, k = std['D'], std['N'], std['k']
    A = acb_mat(D, k, [acb(1 if i == j else 0) for i in range(D) for j in range(k)])
    P = A * A.conjugate().transpose()
    recover_omitted([P] * N, D, N, k, set(range(1)), [])


def main():
    ap = argparse.ArgumentParser(description='Hardened verifier v2 for complex equichordal tight fusion frames')
    ap.add_argument('--mode', choices=['exact', 'cap', 'cap-legacy', 'selftest'], required=True)
    ap.add_argument('--prec', type=int, default=256)
    ap.add_argument('--threads', type=int, default=1, help='only 1 is accepted')
    ap.add_argument('--root-selectors', type=pathlib.Path, help='JSON object: certificate SHA-256 to root selector')
    ap.add_argument('files', nargs='*', type=pathlib.Path)
    a = ap.parse_args()
    if a.threads != 1:
        ap.error('--threads must be 1 (see V6)')
    if a.mode == 'selftest':
        return int(selftest() > 0)
    if not a.files:
        ap.error('no certificate given')
    selectors = load_json(a.root_selectors) if a.root_selectors else {}
    bad = 0
    for f in a.files:
        out = dict(file=str(f), verifier=VERSION)
        t = time.time()
        try:
            out['sha256'] = hashlib.sha256(f.read_bytes()).hexdigest()
            if a.mode == 'exact':
                extra = selectors.get(out['sha256'])
                out.update(verify_exact_cert(load_json(f), extra['selector'] if extra else None, a.prec, a.threads))
            else:
                data = load_legacy(f) if a.mode == 'cap-legacy' or f.suffix == '.txt' else load_json(f)
                out.update(verify_cap_cert(data, a.prec, a.threads))
            out['elapsed_s'] = round(time.time() - t, 3)
        except Exception as e:                            # any failure is a rejection, never a pass
            out.update(verdict='REJECT', gate=getattr(e, 'gate', type(e).__name__), error=str(e)[:300])
            bad += 1
        print(json.dumps(out), flush=True)
    return int(bad > 0)


if __name__ == '__main__':
    sys.exit(main())
