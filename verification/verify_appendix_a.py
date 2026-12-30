#!/usr/bin/env python3
"""Parse Appendix A of paper/APPENDICES.md and verify every sporadic generator against its shipped JSON certificate.

Checks performed for all 7 sporadic stems in Appendix A:
  1. Exact whitelist AST parsing (zero eval) into SymPy expressions.
  2. Exact coverage of all strictly upper-triangular entries (i, j) for 0 <= i < k, i < j < D.
  3. Exact symbolic equality of every printed entry against certificates/exact/<stem>.json.
  4. Full Schur-complement reconstruction P = [[A, B], [B^*, B^* A^{-1} B]] in 256-bit Arb
     arithmetic (using the certified real root for H_7_31_3), verifying that the reconstructed
     matrix matches the full JSON generator and satisfies P^2 = P, P = P^*, tr(P) = k (< 1e-55).
  5. Regression negative control confirming a single-digit typo (such as 197662720 -> 19766272
     in H_7_31_3 entry (1,3)) is caught by both symbolic equality and idempotency checks.
"""
import os
for _k in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import ast
import json
import math
import re
import sys
from pathlib import Path

import sympy as sp
from flint import arb, acb, acb_mat, ctx

ROOT = Path(__file__).resolve().parent.parent
APPENDICES = ROOT / "paper" / "APPENDICES.md"
EXACT_DIR = ROOT / "certificates" / "exact"

EXPECTED_STEMS = [
    "G_6_16_2",
    "H_6_18_3",
    "H_6_19_2",
    "H_6_21_3",
    "H_7_29_3",
    "H_7_31_3",
    "H_8_41_4_0",
]

H_SYM = sp.Symbol("h", real=True)


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(val: str) -> None:
    raise ValueError(f"Non-standard JSON numeric constant rejected: {val!r}")


def _loads_strict(text: str):
    return json.loads(text, parse_constant=_reject_json_constant)


def _require_int(val, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"Expected integer for {name}, got {type(val).__name__}: {val!r}")
    return val


def parse_sympy_safe(expr_str: str) -> sp.Expr:
    """Safely parse an arithmetic expression with integers, sqrt, I, and h using AST whitelist."""
    _require(isinstance(expr_str, str), f"Expression must be a string, got {type(expr_str).__name__}")
    tree = ast.parse(expr_str.strip(), mode="eval")

    def _eval(node):
        if isinstance(node, ast.Expression):
            return _eval(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, int) and not isinstance(node.value, bool):
            return sp.Integer(node.value)
        if isinstance(node, ast.Name):
            if node.id == "I":
                return sp.I
            if node.id == "h":
                return H_SYM
            raise ValueError(f"Disallowed symbol: {node.id}")
        if isinstance(node, ast.UnaryOp):
            v = _eval(node.operand)
            if isinstance(node.op, ast.UAdd):
                return v
            if isinstance(node.op, ast.USub):
                return -v
            raise ValueError(f"Disallowed unary op: {type(node.op)}")
        if isinstance(node, ast.BinOp):
            l = _eval(node.left)
            r = _eval(node.right)
            if isinstance(node.op, ast.Add):
                return l + r
            if isinstance(node.op, ast.Sub):
                return l - r
            if isinstance(node.op, ast.Mult):
                return l * r
            if isinstance(node.op, ast.Div):
                return l / r
            if isinstance(node.op, ast.Pow):
                if not isinstance(r, sp.Integer):
                    raise ValueError(f"Non-integer exponent: {r}")
                return l ** r
            raise ValueError(f"Disallowed binary op: {type(node.op)}")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "sqrt" and len(node.args) == 1 and not node.keywords:
                return sp.sqrt(_eval(node.args[0]))
            raise ValueError(f"Disallowed call: {ast.dump(node)}")
        raise ValueError(f"Disallowed AST node: {ast.dump(node)}")

    return _eval(tree)


def eval_acb_safe(expr_str: str, h_ball: arb | None = None) -> acb:
    """Safely evaluate an expression in 256-bit Acb ball arithmetic using AST whitelist."""
    _require(isinstance(expr_str, str), f"Expression must be a string, got {type(expr_str).__name__}")
    tree = ast.parse(expr_str.strip(), mode="eval")

    def _eval(node) -> acb:
        if isinstance(node, ast.Expression):
            return _eval(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, int) and not isinstance(node.value, bool):
            return acb(node.value)
        if isinstance(node, ast.Name):
            if node.id == "I":
                return acb(0, 1)
            if node.id == "h":
                if h_ball is None:
                    raise ValueError("Unexpected symbol h without root ball")
                return acb(h_ball)
            raise ValueError(f"Disallowed symbol: {node.id}")
        if isinstance(node, ast.UnaryOp):
            v = _eval(node.operand)
            if isinstance(node.op, ast.UAdd):
                return v
            if isinstance(node.op, ast.USub):
                return -v
            raise ValueError(f"Disallowed unary op: {type(node.op)}")
        if isinstance(node, ast.BinOp):
            l = _eval(node.left)
            r = _eval(node.right)
            if isinstance(node.op, ast.Add):
                return l + r
            if isinstance(node.op, ast.Sub):
                return l - r
            if isinstance(node.op, ast.Mult):
                return l * r
            if isinstance(node.op, ast.Div):
                return l / r
            if isinstance(node.op, ast.Pow):
                if (
                    isinstance(node.right, ast.Constant)
                    and isinstance(node.right.value, int)
                    and not isinstance(node.right.value, bool)
                ):
                    return l ** node.right.value
                raise ValueError("Non-integer exponent")
            raise ValueError(f"Disallowed binary op: {type(node.op)}")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "sqrt" and len(node.args) == 1 and not node.keywords:
                arg = _eval(node.args[0])
                _require(arg.imag.contains(0) and arg.real > 0, f"Non-positive radicand: {arg}")
                return acb(arg.real.sqrt())
            raise ValueError(f"Disallowed call: {ast.dump(node)}")
        raise ValueError(f"Disallowed AST node: {ast.dump(node)}")

    return _eval(tree)


def parse_appendix_a(md_text: str) -> dict[str, dict[tuple[int, int], str]]:
    """Extract all stems and (i, j) -> expression strings from Appendix A."""
    m = re.search(
        r"## Appendix A\..*?```text\n(.*?)\n```",
        md_text,
        flags=re.DOTALL,
    )
    if not m:
        raise RuntimeError("Could not locate Appendix A text block in paper/APPENDICES.md")
    block = m.group(1)

    stems: dict[str, dict[tuple[int, int], str]] = {}
    cur_stem = None
    cur_key = None
    for raw_line in block.splitlines():
        if not raw_line.strip():
            continue
        if not raw_line.startswith(" "):
            cur_stem = raw_line.strip()
            if cur_stem in stems:
                raise RuntimeError(f"Duplicate stem in Appendix A: {cur_stem}")
            stems[cur_stem] = {}
            cur_key = None
            continue
        m_entry = re.match(r"^\s+(\d+),(\d+)\s+(.*)$", raw_line)
        if m_entry:
            if cur_stem is None:
                raise RuntimeError(f"Entry before stem header: {raw_line}")
            i, j = int(m_entry.group(1)), int(m_entry.group(2))
            cur_key = (i, j)
            if cur_key in stems[cur_stem]:
                raise RuntimeError(f"Duplicate entry {cur_key} in {cur_stem}")
            stems[cur_stem][cur_key] = m_entry.group(3).strip()
        else:
            if cur_stem is None or cur_key is None:
                raise RuntimeError(f"Continuation line without entry: {raw_line}")
            stems[cur_stem][cur_key] += raw_line.strip()
    return stems


def certify_sextic_root(d: dict) -> arb:
    """Isolate and certify the real root h of H_7_31_3 in 256-bit Arb via Newton refinement + IVT."""
    poly_expr = parse_sympy_safe(d["minpoly"]["poly"])
    poly = sp.Poly(poly_expr, H_SYM)
    coeffs = [int(c) for c in poly.all_coeffs()]

    def eval_p(x: arb) -> arb:
        acc = arb(0)
        for c in coeffs:
            acc = acc * x + c
        return acc

    def eval_dp(x: arb) -> arb:
        deg = len(coeffs) - 1
        acc = arb(0)
        for idx, c in enumerate(coeffs[:-1]):
            acc = acc * x + c * (deg - idx)
        return acc

    raw_root = d.get("real_root")
    if isinstance(raw_root, bool) or not isinstance(raw_root, (str, int, float)):
        raise ValueError(f"Invalid real_root type: {type(raw_root).__name__}")
    if isinstance(raw_root, float) and not math.isfinite(raw_root):
        raise ValueError(f"Non-finite real_root: {raw_root!r}")
    x = arb(raw_root)
    _require(x.is_finite(), f"Non-finite Arb real_root: {raw_root!r}")
    for _ in range(8):
        x = x - eval_p(x) / eval_dp(x)
    mid = x.mid()
    eps = arb(2) ** (-230)
    lo = mid - eps
    hi = mid + eps
    _require(eval_p(lo) * eval_p(hi) < 0, "Failed sign change bracket for sextic root")
    box = lo.union(hi)
    dp_box = eval_dp(box)
    _require(not dp_box.contains(0), "Derivative contains 0 on root bracket")
    return box


def adj(M: acb_mat) -> acb_mat:
    return acb_mat([[M[j, i].conjugate() for j in range(M.nrows())] for i in range(M.ncols())])


def reconstruct_from_appendix(D: int, k: int, entries: dict[tuple[int, int], str], h_ball: arb | None) -> acb_mat:
    """Build full D x D matrix P = [[A, B], [B^*, B^* A^{-1} B]] in 256-bit Acb."""
    diag_val = acb(arb(k) / arb(D))
    A = acb_mat(k, k)
    B = acb_mat(k, D - k)
    for i in range(k):
        A[i, i] = diag_val
        for j in range(i + 1, k):
            val = eval_acb_safe(entries[(i, j)], h_ball)
            A[i, j] = val
            A[j, i] = val.conjugate()
        for j in range(k, D):
            B[i, j - k] = eval_acb_safe(entries[(i, j)], h_ball)
    Bh = adj(B)
    Ainv_B = A.solve(B)
    C_blk = Bh * Ainv_B

    P = acb_mat(D, D)
    for i in range(k):
        for j in range(k):
            P[i, j] = A[i, j]
        for j in range(D - k):
            P[i, k + j] = B[i, j]
            P[k + j, i] = Bh[j, i]
    for i in range(D - k):
        for j in range(D - k):
            P[k + i, k + j] = C_blk[i, j]
    return P


def verify_stem(stem: str, entries: dict[tuple[int, int], str], strict_check: bool = True) -> dict:
    cert_path = EXACT_DIR / f"{stem}.json"
    if not cert_path.is_file():
        raise RuntimeError(f"Missing exact certificate JSON: {cert_path}")
    d = _loads_strict(cert_path.read_text())
    _require(isinstance(d, dict), f"{stem}: certificate JSON must be an object")
    D = _require_int(d.get("D"), f"{stem}.D")
    N = _require_int(d.get("N"), f"{stem}.N")
    k = _require_int(d.get("k"), f"{stem}.k")
    P_json_str = d["projectors"][0] if d["format"] == "projectors" else d["P0"]

    expected_keys = {(i, j) for i in range(k) for j in range(i + 1, D)}
    _require(
        set(entries.keys()) == expected_keys,
        f"{stem}: key mismatch: missing={expected_keys - set(entries.keys())}, "
        f"extra={set(entries.keys()) - expected_keys}",
    )

    # 1. Exact symbolic comparison of every printed entry against shipped JSON
    mismatches = []
    for (i, j) in sorted(expected_keys):
        e_app = parse_sympy_safe(entries[(i, j)])
        e_json = parse_sympy_safe(P_json_str[i][j])
        diff = sp.expand(e_app - e_json)
        if diff != 0:
            diff = sp.simplify(diff)
        if diff != 0:
            mismatches.append((i, j, str(diff)))
    if strict_check:
        _require(not mismatches, f"{stem}: symbolic mismatch vs JSON at {mismatches[:3]}")

    # 2. 256-bit Arb Schur-complement reconstruction and full matrix check
    h_ball = certify_sextic_root(d) if "minpoly" in d else None
    P_app = reconstruct_from_appendix(D, k, entries, h_ball)
    P_json = acb_mat([[eval_acb_safe(P_json_str[i][j], h_ball) for j in range(D)] for i in range(D)])

    max_json_diff = max(abs(P_app[i, j] - P_json[i, j]).upper() for i in range(D) for j in range(D))
    idem_err = max(abs(z).upper() for z in (P_app * P_app - P_app).entries())
    herm_err = max(abs(z).upper() for z in (P_app - adj(P_app)).entries())
    tr_err = abs(P_app.trace() - acb(k)).upper()

    _require(
        max_json_diff.is_finite() and idem_err.is_finite() and herm_err.is_finite() and tr_err.is_finite(),
        f"{stem}: non-finite error bound encountered",
    )

    tol = arb("1e-55")
    if strict_check:
        _require(max_json_diff < tol, f"{stem}: reconstructed matrix differs from JSON by {max_json_diff}")
        _require(idem_err < tol, f"{stem}: idempotency error {idem_err}")
        _require(herm_err < tol, f"{stem}: Hermiticity error {herm_err}")
        _require(tr_err < tol, f"{stem}: trace error {tr_err}")
        _require(
            all((P_app[i, j] - P_json[i, j]).contains(0) for i in range(D) for j in range(D)),
            f"{stem}: reconstructed matrix enclosure misses JSON entry",
        )
        _require(
            all(z.contains(0) for z in (P_app * P_app - P_app).entries()),
            f"{stem}: idempotency residual enclosure misses 0",
        )

    return {
        "stem": stem,
        "triple": [D, N, k],
        "printed_entries": len(expected_keys),
        "symbolic_mismatches": len(mismatches),
        "max_json_diff": float(max_json_diff),
        "idempotency_err": float(idem_err),
        "hermiticity_err": float(herm_err),
        "trace_err": float(tr_err),
    }


def _run_hardening_negative_controls(stems: dict[str, dict[tuple[int, int], str]]) -> None:
    """Negative controls verified active even under python3 -O."""
    def must_reject(label: str, fn) -> None:
        try:
            fn()
        except ValueError:
            return
        raise ValueError(f"Negative control failed to reject: {label}")

    # 1. Regression negative control: reintroduce the v1.0.0 typo (197662720 -> 19766272) in H_7_31_3 (1,3)
    corrupted = dict(stems["H_7_31_3"])
    orig_13 = corrupted[(1, 3)]
    _require("197662720" in orig_13, "Expected denominator 197662720 in H_7_31_3 (1,3)")
    corrupted[(1, 3)] = orig_13.replace("197662720", "19766272", 1)
    must_reject("strict H_7_31_3 typo rejection", lambda: verify_stem("H_7_31_3", corrupted, strict_check=True))
    neg = verify_stem("H_7_31_3", corrupted, strict_check=False)
    _require(neg["symbolic_mismatches"] == 1 and neg["idempotency_err"] > 0.1, f"Unexpected negative control metrics: {neg}")
    print(
        f"  [OK] negative control H_7_31_3 (1,3) typo caught: "
        f"symbolic_mismatches={neg['symbolic_mismatches']}, idempotency_err={neg['idempotency_err']:.3f}",
        flush=True,
    )

    # 2. Strict JSON and numeric validation negative controls
    must_reject("JSON NaN constant", lambda: _loads_strict('{"D": NaN}'))
    must_reject("JSON Infinity constant", lambda: _loads_strict('{"D": Infinity}'))
    must_reject("JSON -Infinity constant", lambda: _loads_strict('{"D": -Infinity}'))
    must_reject("bool where integer D expected", lambda: _require_int(True, "D"))
    must_reject("bool literal in SymPy parser", lambda: parse_sympy_safe("True"))
    must_reject("bool literal in Acb evaluator", lambda: eval_acb_safe("True"))
    print("  [OK] negative controls NaN/Infinity/-Infinity/bool rejected under active runtime checks", flush=True)


def main():
    ctx.prec, ctx.threads = 256, 1
    stems = parse_appendix_a(APPENDICES.read_text())
    _require(list(stems.keys()) == EXPECTED_STEMS, f"Expected stems {EXPECTED_STEMS}, got {list(stems.keys())}")

    total_entries = 0
    for stem in EXPECTED_STEMS:
        res = verify_stem(stem, stems[stem], strict_check=True)
        total_entries += res["printed_entries"]
        print(
            f"  PASS {stem:10s} ({res['triple'][0]},{res['triple'][1]},{res['triple'][2]}) "
            f"entries={res['printed_entries']:2d} sym_diff=0 "
            f"schur_vs_json<{res['max_json_diff']:.2e} idem<{res['idempotency_err']:.2e}",
            flush=True,
        )

    _run_hardening_negative_controls(stems)
    print(
        f"PASS Appendix A consistency: {len(EXPECTED_STEMS)}/7 sporadic stems "
        f"({total_entries} printed entries) match shipped JSON certificates exactly.",
        flush=True,
    )


if __name__ == "__main__":
    main()
