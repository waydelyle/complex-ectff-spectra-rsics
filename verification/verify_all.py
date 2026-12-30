#!/usr/bin/env python3
"""Portable end-to-end verification suite for the complex ECTFF archive.

Runs cleanly from any working directory using repository-relative paths.
Verifies:
  1. Manifest & census deduplication (178 distinct triples = 117 strictly complex + 61 low-N;
     4 complete spectra covering 170 cardinalities = 164 certified + 6 impossible).
  2. Hostile negative controls (61 hardened CAP/exact hostile controls + 12 reduced-CAP hostile controls
     + explicit lex/colex decoding mismatch controls).
  3. All 4/4 symmetry-reduced 256-bit Arb Krawczyk CAPs + independent all-pairs check (170 projectors, 3,980 pairs).
  4. All 36/36 exact symbolic certificates (28 algebraic/control/alternate + 8 small spectrum witnesses)
     plus compact radical (5, 13, 2) check.
  5. All 241/241 ordinary 256-bit Arb Krawczyk CAPs (204 JSON + 37 dyadic .txt with .aux sidecars).
  6. Exact SymPy and integer verification of all algebraic theorem identities and hypercube/quaternionic lemmas.
  7. Appendix A vs JSON consistency check (parses all 7 sporadic generator tables in paper/APPENDICES.md
     and verifies exact symbolic equality and 256-bit Arb Schur-complement reconstruction against JSON).

Usage:
  python3 verification/verify_all.py --mode all      # Full 245 CAP + 36 exact + controls + manifests + identities + appendix
  python3 verification/verify_all.py --mode fast     # Manifests + controls + 4 reduced + 36 exact + sample CAPs + identities + appendix
  python3 verification/verify_all.py --mode manifests
  python3 verification/verify_all.py --mode controls
  python3 verification/verify_all.py --mode reduced
  python3 verification/verify_all.py --mode exact
  python3 verification/verify_all.py --mode caps
  python3 verification/verify_all.py --mode identities
  python3 verification/verify_all.py --mode appendix
"""
import os
for _k in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import argparse
import csv
import hashlib
import itertools
import json
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np

VDIR = Path(__file__).resolve().parent
ROOT = VDIR.parent
CERTS = ROOT / "certificates"
DATA = ROOT / "data"

ANTICIPATED = (
    {(4, n, 2) for n in range(11, 17)}
    | {(6, n, 3) for n in (12, 13, 14, 16, 17, 19, 31, 36)}
    | {(6, 15, 2)}
)
THEOREMS = ((5, 2, {2, 3, 24}), (6, 3, set()), (7, 3, {2, 3, 48}), (8, 4, set()))


def tau_q(D, N, k):
    return Fraction(k * (N * k - D), D * (N - 1))


def cert_triple(path: Path):
    if path.suffix == ".json":
        d = json.loads(path.read_text())
        return int(d["D"]), int(d["N"]), int(d["k"])
    return tuple(map(int, path.stem.split("_")))


def verify_manifests():
    print("\n=== [1/7] MANIFESTS AND CENSUS DEDUPLICATION ===", flush=True)
    cat = list(csv.DictReader((DATA / "master_catalog.csv").open(newline="")))
    ts = [(int(r["D"]), int(r["N"]), int(r["k"])) for r in cat]
    assert len(cat) == len(set(ts)) == 178, f"Expected 178 distinct triples, got {len(cat)}"
    cls = Counter(r["class"] for r in cat)
    assert cls == {"STRICTLY_COMPLEX": 117, "LOW_N_COMPLEX": 61}, cls
    assert len(ANTICIPATED & set(ts)) == 0, "Anticipated triple leaked into census"

    checked_paths = 0
    for r in cat:
        D, N, k = t = (int(r["D"]), int(r["N"]), int(r["k"]))
        assert (r["class"] == "STRICTLY_COMPLEX") == (2 * N > D * (D + 1))
        assert Fraction(r["tau"]) == tau_q(D, N, k)
        assert Fraction(r["d_c2"]) == k - tau_q(D, N, k)
        assert r["kappa_or_exact"] == "exact" or 0 < float(r["kappa_or_exact"]) < 0.5
        paths = [p for p in (r["exact_cert_path"], r["cap_cert_path"]) if p]
        assert paths, f"No cert path for {t}"
        for rel in paths:
            assert not Path(rel).is_absolute(), f"Absolute path not allowed: {rel}"
            fp = ROOT / rel
            assert fp.is_file(), f"Missing file: {rel}"
            assert cert_triple(fp) == t, f"Triple mismatch in {rel}"
            if fp.suffix == ".txt" and D * D - N <= 2 and D == 2 * k:
                assert fp.with_suffix(".aux").is_file(), f"Missing .aux for {rel}"
            checked_paths += 1

    spec = list(csv.DictReader((DATA / "complete_spectra_manifest.csv").open(newline="")))
    want = [(D, N, k) for D, k, _ in THEOREMS for N in range(2, D * D + 1)]
    assert [(int(r["D"]), int(r["N"]), int(r["k"])) for r in spec] == want and len(spec) == 170
    for D, k, imp in THEOREMS:
        rows = [r for r in spec if int(r["D"]) == D]
        no = {int(r["N"]) for r in rows if r["status"] == "IMPOSSIBLE"}
        yes = {int(r["N"]) for r in rows if r["status"] == "CERTIFIED"}
        assert no == imp and yes == set(range(2, D * D + 1)) - imp
    for r in spec:
        D, N, k = t = (int(r["D"]), int(r["N"]), int(r["k"]))
        if r["status"] == "IMPOSSIBLE":
            assert not r["cert_path"] and r["notes"]
        else:
            assert r["cert_path"]
            assert Fraction(r["tau"]) == tau_q(D, N, k)
            assert Fraction(r["d_c2"]) == k - tau_q(D, N, k)
            for rel in (r["cert_path"], r["second_cert_path"]):
                if rel:
                    assert not Path(rel).is_absolute(), f"Absolute path not allowed: {rel}"
                    fp = ROOT / rel
                    assert fp.is_file(), f"Missing file: {rel}"
                    assert cert_triple(fp) == t, f"Triple mismatch in {rel}"
                    checked_paths += 1

    ord_caps = sorted(
        list((CERTS / "cap_ordinary").glob("*.json"))
        + list((CERTS / "cap_ordinary").glob("*.txt"))
    )
    red_caps = sorted((CERTS / "cap_reduced").glob("*.json"))
    ex_certs = sorted((CERTS / "exact").glob("*.json"))
    assert len(ord_caps) == 241, len(ord_caps)
    assert len(red_caps) == 4, len(red_caps)
    assert len(ex_certs) == 36, len(ex_certs)

    selectors = json.loads((CERTS / "root_selectors.json").read_text())
    assert len(selectors) == 5
    for sha_hex, info in selectors.items():
        fp = CERTS / "exact" / info["certificate"]
        assert fp.is_file() and hashlib.sha256(fp.read_bytes()).hexdigest() == sha_hex

    summary = json.loads((DATA / "summary.json").read_text())
    assert summary["prior_art_status"] == "0 census triples; Theorem 5 anticipated at rank 1"
    print(
        f"PASS manifests: 178 distinct triples (117 strictly complex + 61 low-N), "
        f"170 spectrum rows (164 certified + 6 impossible), {checked_paths} relative paths checked, "
        f"245 CAP + 36 exact files present.",
        flush=True,
    )


def verify_lex_colex_controls():
    """Hostile decoding controls: verify that swapping lex vs colex yields singular incidence matrices."""
    print("\n--- Lex vs Colex hostile decoding controls ---", flush=True)
    # 1. High-mode ordinary CAPs use COLEX; decoding them with LEX must isolate a vertex (rank drop)
    for stem, expected_isolated in [("7_49_3", 29), ("8_62_4", 43), ("8_64_4", 20)]:
        d = json.loads((CERTS / "cap_ordinary" / f"{stem}.json").read_text())
        N = d["N"]
        piv = d["pivots"]
        colex_edges = [(i, j) for j in range(N) for i in range(j)]
        lex_edges = list(itertools.combinations(range(N), 2))
        deg_colex = [0] * N
        for p in piv:
            i, j = colex_edges[p]
            deg_colex[i] += 1
            deg_colex[j] += 1
        assert all(deg > 0 for deg in deg_colex), f"Unexpected zero degree under colex for {stem}"
        deg_lex = [0] * N
        for p in piv:
            i, j = lex_edges[p]
            deg_lex[i] += 1
            deg_lex[j] += 1
        isolated = [v for v, deg in enumerate(deg_lex) if deg == 0]
        assert expected_isolated in isolated, f"Expected vertex {expected_isolated} isolated under lex for {stem}, got {isolated}"
        print(f"  [OK] {stem}: colex covers all {N} vertices; wrong lex decoding isolates vertex {isolated} (singular)", flush=True)

    # 2. Variable-W (7, 47, 3) uses LEX; decoding with COLEX makes vertices 13 and 19 an isolated edge (rank 46 < 47)
    d47 = json.loads((CERTS / "cap_reduced" / "7_47_3_varw.json").read_text())
    N = d47["N"]
    omit = d47["omit"]
    lex_edges = list(itertools.combinations(range(N), 2))
    colex_edges = [(i, j) for j in range(N) for i in range(j)]

    def inc_rank(edge_list):
        M = np.zeros((N, len(omit)), float)
        for col, idx in enumerate(omit):
            i, j = edge_list[idx]
            M[i, col] = M[j, col] = 1.0
        return int(np.linalg.matrix_rank(M))

    r_lex = inc_rank(lex_edges)
    r_colex = inc_rank(colex_edges)
    assert r_lex == 47 and r_colex == 46, (r_lex, r_colex)
    print(f"  [OK] 7_47_3_varw: lex incidence rank = {r_lex}; wrong colex decoding drops incidence rank to {r_colex} (singular)", flush=True)


def verify_controls():
    print("\n=== [2/7] HOSTILE NEGATIVE AND POSITIVE CONTROLS ===", flush=True)
    subprocess.run(
        [sys.executable, "-B", str(VDIR / "verifier_hardened.py"), "--mode", "selftest", "--threads", "1"],
        check=True,
    )
    subprocess.run(
        [sys.executable, "-B", str(VDIR / "verify_sym_cap256.py"), "--threads", "1", "--selftest"],
        check=True,
    )
    verify_lex_colex_controls()
    print("PASS controls: 61 + 12 + 4 = 77 hostile negative controls and 21 positive controls passed.", flush=True)


def verify_reduced():
    print("\n=== [3/7] SYMMETRY-REDUCED 256-BIT ARB KRAWCZYK CAPS (4/4) ===", flush=True)
    res = subprocess.run(
        [sys.executable, "-B", str(VDIR / "verify_sym_cap256.py"), "--threads", "1"],
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [json.loads(s) for s in res.stdout.strip().splitlines()]
    assert len(lines) == 4 and all(r["verdict"] == "PASS" for r in lines), lines
    for r in lines:
        print(f"  PASS ({r['D']},{r['N']},{r['k']}) mode={r['mode']} dim={r['dimension']} kappa={r['kappa']}", flush=True)

    res2 = subprocess.run(
        [sys.executable, "-B", str(VDIR / "audit_sym4_independent.py"), "--threads", "1"],
        check=True,
        capture_output=True,
        text=True,
    )
    lines2 = [json.loads(s) for s in res2.stdout.strip().splitlines()]
    summary = lines2[-1]
    assert summary == {"certificates": 4, "projectors": 170, "pairs": 3980, "verdict": "ALL PASS"}, summary
    print("PASS reduced CAPs: 4/4 Krawczyk contracted + 4/4 independent all-pairs check (170 projectors, 3,980 pairs).", flush=True)


def verify_compact_5_13_2():
    """Verify the closed-form radical formula for (5, 13, 2) in 256-bit Arb arithmetic."""
    from flint import arb, acb, acb_mat, ctx
    ctx.prec, ctx.threads = 256, 1

    def cis(c):
        assert -1 < c < 1
        return acb(c, (1 - c * c).sqrt())

    def block(s):
        h = (234 + 8 * s).sqrt()
        p, r, q, t, u = (26 + s) / 60, -h / 60, arb(7) / 20, (-13 + s + h) / 60, (13 - s) / 30
        a, b = ((p + r) * u / 2).sqrt(), ((q + t) * u / 2).sqrt()
        m, L = a * b / u, ((p - r) * (q - t)).sqrt() / 2
        c = (arb(13) / 120 - a * a - m * m - L * L) / (2 * m * L)
        assert (arb(".22") < c < arb(".23")) if s > 0 else (arb(".38") < c < arb(".39"))
        v = m + L * cis(c)
        w = 2 * m - v
        return acb_mat([
            [p, r, v, w, a],
            [r, p, w, v, a],
            [v.conjugate(), w.conjugate(), q, t, b],
            [w.conjugate(), v.conjugate(), t, q, b],
            [a, a, b, b, u],
        ])

    def conj(P, z):
        return acb_mat([[P[i, j] * z[i] * acb(z[j]).conjugate() for j in range(5)] for i in range(5)])

    A, B = block(arb(65).sqrt()), block(-arb(65).sqrt())
    e = ((A[2, 3] * B[2, 3] - A[0, 1] * B[0, 1]) / (2 * A[2, 4] * B[2, 4])).real
    assert arb("-.77") < e < arb("-.76")
    y = cis(e)
    T = A[0, 4] * B[0, 4] + A[0, 2] * B[0, 2].conjugate() * y
    assert T.imag > arb(".06")
    x = acb(0, 1) * T / abs(T)
    V = [x, x, y, y, 1]
    planes = [acb_mat([[int(i == j and i in (2, 3)) for j in range(5)] for i in range(5)])]
    for P, shift in [(A, 0), (conj(B, V), 1)]:
        for j in range(6):
            planes.append(conj(P, [acb(0, arb.pi() * f * (2 * j - shift) / 6).exp() for f in (1, -1, 2, -2, 0)]))
    for i, P in enumerate(planes):
        for z in (P * P - P).entries():
            assert z.contains(0) and abs(z) < arb("1e-60")
        for M in planes[:i]:
            z = (P * M).trace() - arb(7) / 10
            assert z.contains(0) and abs(z) < arb("1e-60")
    total = sum(planes, acb_mat(5, 5))
    for i in range(5):
        for j in range(5):
            z = total[i, j] - (i == j) * arb(26) / 5
            assert z.contains(0) and abs(z) < arb("1e-60")
    print("  PASS compact radical formula (5, 13, 2) in 256-bit Arb (< 1e-60)", flush=True)


def verify_exact():
    print("\n=== [4/7] EXACT SYMBOLIC CERTIFICATES (36/36) ===", flush=True)
    files = sorted((CERTS / "exact").glob("*.json"))
    assert len(files) == 36
    t0 = time.time()
    res = subprocess.run(
        [
            sys.executable,
            "-B",
            str(VDIR / "verifier_hardened.py"),
            "--mode",
            "exact",
            "--threads",
            "1",
            "--root-selectors",
            str(CERTS / "root_selectors.json"),
            *map(str, files),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    rows = [json.loads(s) for s in res.stdout.strip().splitlines()]
    assert len(rows) == 36 and all(r["verdict"] == "PASS" for r in rows), rows
    verify_compact_5_13_2()
    print(f"PASS exact symbolic: 36/36 certificates verified in {time.time() - t0:.2f}s.", flush=True)


def verify_caps(sample_only=False):
    label = "SAMPLE ORDINARY CAPS (6)" if sample_only else "ALL ORDINARY 256-BIT ARB KRAWCZYK CAPS (241/241)"
    print(f"\n=== [5/7] {label} ===", flush=True)
    json_files = sorted((CERTS / "cap_ordinary").glob("*.json"))
    txt_files = sorted((CERTS / "cap_ordinary").glob("*.txt"))
    assert len(json_files) == 204 and len(txt_files) == 37
    if sample_only:
        pick_j = {f"{s}.json" for s in ("5_13_2", "7_18_2", "8_31_4", "8_64_4")}
        pick_t = {f"{s}.txt" for s in ("5_12_2", "6_34_3")}
        files = [p for p in json_files if p.name in pick_j] + [p for p in txt_files if p.name in pick_t]
    else:
        files = txt_files + json_files
    t0 = time.time()
    passed = 0
    high_cnt = 0
    std_cnt = 0
    max_kappa = 0.0
    # Run in batches of 25 to stream progress cleanly
    batch = 25
    for idx in range(0, len(files), batch):
        chunk = files[idx : idx + batch]
        res = subprocess.run(
            [
                sys.executable,
                "-B",
                str(VDIR / "verifier_hardened.py"),
                "--mode",
                "cap",
                "--prec",
                "256",
                "--threads",
                "1",
                *map(str, chunk),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        rows = [json.loads(s) for s in res.stdout.strip().splitlines()]
        assert len(rows) == len(chunk)
        for r in rows:
            assert r["verdict"] == "PASS", r
            passed += 1
            if r["cap_type"] == "high":
                high_cnt += 1
            else:
                std_cnt += 1
            max_kappa = max(max_kappa, float(r["kappa_krawczyk"]))
        print(f"  progress: {passed}/{len(files)} CAPs passed ({time.time() - t0:.1f}s)", flush=True)
    if not sample_only:
        assert passed == 241 and std_cnt == 233 and high_cnt == 8, (passed, std_cnt, high_cnt)
    print(
        f"PASS ordinary CAPs: {passed}/{len(files)} (standard={std_cnt}, high={high_cnt}, "
        f"max kappa={max_kappa:.4e}) in {time.time() - t0:.1f}s.",
        flush=True,
    )


def verify_identities():
    print("\n=== [6/7] EXACT ALGEBRAIC THEOREM IDENTITIES ===", flush=True)
    subprocess.run([sys.executable, "-B", str(VDIR / "verify_algebraic_identities.py")], check=True)


def verify_appendix():
    print("\n=== [7/7] APPENDIX A VS JSON CONSISTENCY ===", flush=True)
    subprocess.run([sys.executable, "-B", str(VDIR / "verify_appendix_a.py")], check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--mode",
        choices=["all", "fast", "manifests", "controls", "reduced", "exact", "caps", "identities", "appendix"],
        default="all",
    )
    args = ap.parse_args()
    t0 = time.time()
    if args.mode in ("all", "fast", "manifests"):
        verify_manifests()
    if args.mode in ("all", "fast", "controls"):
        verify_controls()
    if args.mode in ("all", "fast", "reduced"):
        verify_reduced()
    if args.mode in ("all", "fast", "exact"):
        verify_exact()
    if args.mode in ("all", "caps"):
        verify_caps(sample_only=False)
    elif args.mode == "fast":
        verify_caps(sample_only=True)
    if args.mode in ("all", "fast", "identities"):
        verify_identities()
    if args.mode in ("all", "fast", "appendix"):
        verify_appendix()
    print(f"\nALL REQUESTED VERIFICATION STAGES PASSED ({args.mode}) in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
