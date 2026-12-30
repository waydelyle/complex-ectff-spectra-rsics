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
import math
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


def _require_finite_float(val, name: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"Expected finite number for {name}, got {type(val).__name__}: {val!r}")
    out = float(val)
    if not math.isfinite(out):
        raise ValueError(f"Non-finite number for {name}: {val!r}")
    return out


def _parse_finite_float_str(val: str, name: str) -> float:
    if not isinstance(val, str):
        raise ValueError(f"Expected numeric string for {name}, got {type(val).__name__}")
    out = float(val)
    if not math.isfinite(out):
        raise ValueError(f"Non-finite numeric value for {name}: {val!r}")
    return out


def _py_cmd(*args: str) -> list[str]:
    flags = ["-B"] + (["-O"] * sys.flags.optimize if sys.flags.optimize else [])
    return [sys.executable, *flags, *args]


def tau_q(D, N, k):
    return Fraction(k * (N * k - D), D * (N - 1))


def cert_triple_from_dict(d) -> tuple[int, int, int]:
    _require(isinstance(d, dict), "Certificate JSON must be a JSON object")
    return _require_int(d.get("D"), "D"), _require_int(d.get("N"), "N"), _require_int(d.get("k"), "k")


def cert_triple(path: Path):
    if path.suffix == ".json":
        d = _loads_strict(path.read_text())
        return cert_triple_from_dict(d)
    parts = path.stem.split("_")
    _require(len(parts) == 3, f"Expected D_N_k stem in {path}")
    return tuple(int(p) for p in parts)


def _validate_spectrum_row(r: dict) -> tuple[int, int, int]:
    _require(isinstance(r, dict), "Spectrum row must be a dict")
    D, N, k = t = (int(r["D"]), int(r["N"]), int(r["k"]))
    status = r.get("status")
    _require(status in ("IMPOSSIBLE", "CERTIFIED"), f"Invalid spectrum status for {t}: {status!r}")
    if status == "IMPOSSIBLE":
        _require(not r.get("cert_path") and not r.get("cert_kind") and not r.get("kappa_or_exact") and bool(r.get("notes")), f"Invalid impossible row for {t}")
        return t
    _require(bool(r.get("cert_path")), f"Missing cert_path for {t}")
    cert_kind = r.get("cert_kind")
    _require(cert_kind in ("exact", "cap256", "sym_cap256"), f"Invalid spectrum cert_kind for {t}: {cert_kind!r}")
    expected_prefix = {
        "exact": "certificates/exact/",
        "cap256": "certificates/cap_ordinary/",
        "sym_cap256": "certificates/cap_reduced/",
    }[cert_kind]
    _require(
        r["cert_path"].startswith(expected_prefix),
        f"Spectrum cert_kind/path mismatch for {t}: cert_kind={cert_kind!r} requires prefix {expected_prefix!r}, got {r['cert_path']!r}",
    )
    if cert_kind == "exact":
        _require(r.get("kappa_or_exact") == "exact", f"Exact spectrum row must have kappa_or_exact='exact' for {t}, got {r.get('kappa_or_exact')!r}")
    else:
        kappa_val = _parse_finite_float_str(r.get("kappa_or_exact"), f"spectrum kappa_or_exact for {t}")
        _require(0.0 < kappa_val < 0.5, f"Spectrum kappa out of range for {t}: {kappa_val}")
    _require(Fraction(r["tau"]) == tau_q(D, N, k), f"Spectrum tau mismatch for {t}")
    _require(Fraction(r["d_c2"]) == k - tau_q(D, N, k), f"Spectrum d_c2 mismatch for {t}")
    return t


def _validate_summary(
    summary: object,
    *,
    cat_total: int,
    cat_strict: int,
    cat_low: int,
    breakdown_expected: dict[str, int],
    ord_count: int,
    ord_std_expected: int,
    ord_high_expected: int,
    ord_supp_expected: int,
    red_count: int,
    ex_expected: dict[str, int],
    spec_total: int,
    spec_cert: int,
    spec_imp: int,
) -> None:
    _require(isinstance(summary, dict), "summary.json must be a JSON object")
    _require(
        summary.get("prior_art_status") == "0 census triples; Theorem 5 anticipated at rank 1",
        f"Unexpected prior_art_status: {summary.get('prior_art_status')!r}",
    )
    metrics = summary.get("metrics")
    _require(isinstance(metrics, dict), "summary.json metrics must be a JSON object")
    _require(
        _require_int(metrics.get("distinct_census_triples_total"), "metrics.distinct_census_triples_total") == cat_total,
        f"summary distinct_census_triples_total mismatch (expected {cat_total})",
    )
    _require(
        _require_int(metrics.get("distinct_census_strictly_complex"), "metrics.distinct_census_strictly_complex") == cat_strict,
        f"summary distinct_census_strictly_complex mismatch (expected {cat_strict})",
    )
    _require(
        _require_int(metrics.get("distinct_census_low_n_complex"), "metrics.distinct_census_low_n_complex") == cat_low,
        f"summary distinct_census_low_n_complex mismatch (expected {cat_low})",
    )
    _require(
        _require_int(metrics.get("total_cap256_certificates"), "metrics.total_cap256_certificates") == ord_count + red_count,
        f"summary total_cap256_certificates mismatch (expected {ord_count + red_count})",
    )
    _require(
        _require_int(metrics.get("symmetry_reduced_cap256_certificates"), "metrics.symmetry_reduced_cap256_certificates") == red_count,
        f"summary symmetry_reduced_cap256_certificates mismatch (expected {red_count})",
    )
    ord_m = metrics.get("ordinary_cap256_certificates")
    _require(isinstance(ord_m, dict), "summary metrics.ordinary_cap256_certificates must be a JSON object")
    ord_tot = _require_int(ord_m.get("total"), "metrics.ordinary_cap256_certificates.total")
    ord_std = _require_int(ord_m.get("standard_mode"), "metrics.ordinary_cap256_certificates.standard_mode")
    ord_hi = _require_int(ord_m.get("high_mode"), "metrics.ordinary_cap256_certificates.high_mode")
    ord_supp = _require_int(
        ord_m.get("supplementary_low_n_and_anchor_certificates"),
        "metrics.ordinary_cap256_certificates.supplementary_low_n_and_anchor_certificates",
    )
    _require(ord_tot == ord_count, f"summary ordinary_cap256_certificates.total mismatch: {ord_tot} != {ord_count}")
    _require(ord_std == ord_std_expected, f"summary ordinary_cap256_certificates.standard_mode mismatch: {ord_std} != {ord_std_expected}")
    _require(ord_hi == ord_high_expected, f"summary ordinary_cap256_certificates.high_mode mismatch: {ord_hi} != {ord_high_expected}")
    _require(ord_supp == ord_supp_expected, f"summary ordinary_cap256_certificates.supplementary mismatch: {ord_supp} != {ord_supp_expected}")
    _require(ord_std + ord_hi == ord_count, f"summary ordinary_cap256_certificates sum mismatch: {ord_std}+{ord_hi} != {ord_count}")

    ex_m = metrics.get("exact_symbolic_certificates")
    _require(isinstance(ex_m, dict), "summary metrics.exact_symbolic_certificates must be a JSON object")
    for k, expected in ex_expected.items():
        actual = _require_int(ex_m.get(k), f"metrics.exact_symbolic_certificates.{k}")
        _require(actual == expected, f"summary exact_symbolic_certificates.{k} mismatch: {actual} != {expected}")

    brk = metrics.get("census_disjoint_breakdown")
    _require(isinstance(brk, dict), "summary metrics.census_disjoint_breakdown must be a JSON object")
    disjoint_keys = (
        "baseline_dyadic_upgraded_cap256",
        "ordinary_cap256_new_triples",
        "exact_only_higher_dimension_triples",
        "complex_existence_open_real_cohn_cells_cap256",
        "symmetry_reduced_cap256_triples",
    )
    for k, expected in breakdown_expected.items():
        actual = _require_int(brk.get(k), f"metrics.census_disjoint_breakdown.{k}")
        _require(actual == expected, f"summary census_disjoint_breakdown.{k} mismatch: {actual} != {expected}")
    disjoint_sum = sum(_require_int(brk.get(k), f"metrics.census_disjoint_breakdown.{k}") for k in disjoint_keys)
    _require(disjoint_sum == cat_total, f"summary census_disjoint_breakdown sum {disjoint_sum} != {cat_total}")

    spec_m = metrics.get("complete_existence_spectra")
    _require(isinstance(spec_m, dict), "summary metrics.complete_existence_spectra must be a JSON object")
    _require(_require_int(spec_m.get("count"), "metrics.complete_existence_spectra.count") == len(THEOREMS), "summary spectra count mismatch")
    _require(_require_int(spec_m.get("total_cardinalities_tested"), "metrics.complete_existence_spectra.total_cardinalities_tested") == spec_total, "summary spectra total mismatch")
    _require(_require_int(spec_m.get("feasible_certified"), "metrics.complete_existence_spectra.feasible_certified") == spec_cert, "summary spectra certified mismatch")
    _require(_require_int(spec_m.get("proved_impossible"), "metrics.complete_existence_spectra.proved_impossible") == spec_imp, "summary spectra impossible mismatch")

    overlap = summary.get("related_work_self_overlap")
    _require(isinstance(overlap, dict), "summary.json related_work_self_overlap must be a JSON object")
    _require(_require_int(overlap.get("real_grassmannian_packings_cells"), "related_work_self_overlap.real_grassmannian_packings_cells") == 90, "summary overlap cells mismatch")
    _require(_require_int(overlap.get("shared_parameter_triples_with_census"), "related_work_self_overlap.shared_parameter_triples_with_census") == 22, "summary overlap shared triples mismatch")
    _require(_require_int(overlap.get("result_overlap_with_census"), "related_work_self_overlap.result_overlap_with_census") == 0, "summary overlap result_overlap_with_census mismatch")


def verify_manifests():
    print("\n=== [1/7] MANIFESTS AND CENSUS DEDUPLICATION ===", flush=True)
    cat = list(csv.DictReader((DATA / "master_catalog.csv").open(newline="")))
    ts = [(int(r["D"]), int(r["N"]), int(r["k"])) for r in cat]
    _require(len(cat) == len(set(ts)) == 178, f"Expected 178 distinct triples, got {len(cat)}")
    cls = Counter(r["class"] for r in cat)
    _require(cls == {"STRICTLY_COMPLEX": 117, "LOW_N_COMPLEX": 61}, f"Unexpected class counts: {cls}")
    _require(len(ANTICIPATED & set(ts)) == 0, "Anticipated triple leaked into census")

    checked_paths = 0
    for r in cat:
        D, N, k = t = (int(r["D"]), int(r["N"]), int(r["k"]))
        _require((r["class"] == "STRICTLY_COMPLEX") == (2 * N > D * (D + 1)), f"Class mismatch for {t}")
        _require(Fraction(r["tau"]) == tau_q(D, N, k), f"tau mismatch for {t}")
        _require(Fraction(r["d_c2"]) == k - tau_q(D, N, k), f"d_c2 mismatch for {t}")
        if r["kappa_or_exact"] != "exact":
            kappa_val = _parse_finite_float_str(r["kappa_or_exact"], f"kappa_or_exact for {t}")
            _require(0.0 < kappa_val < 0.5, f"kappa out of range for {t}: {kappa_val}")
        paths = [p for p in (r["exact_cert_path"], r["cap_cert_path"]) if p]
        _require(bool(paths), f"No cert path for {t}")
        for rel in paths:
            _require(not Path(rel).is_absolute(), f"Absolute path not allowed: {rel}")
            fp = ROOT / rel
            _require(fp.is_file(), f"Missing file: {rel}")
            _require(cert_triple(fp) == t, f"Triple mismatch in {rel}")
            if fp.suffix == ".txt" and D * D - N <= 2 and D == 2 * k:
                _require(fp.with_suffix(".aux").is_file(), f"Missing .aux for {rel}")
            checked_paths += 1

    spec = list(csv.DictReader((DATA / "complete_spectra_manifest.csv").open(newline="")))
    want = [(D, N, k) for D, k, _ in THEOREMS for N in range(2, D * D + 1)]
    _require(
        [(int(r["D"]), int(r["N"]), int(r["k"])) for r in spec] == want and len(spec) == 170,
        f"Unexpected spectrum manifest rows: {len(spec)}",
    )
    for D, k, imp in THEOREMS:
        rows = [r for r in spec if int(r["D"]) == D]
        no = {int(r["N"]) for r in rows if r["status"] == "IMPOSSIBLE"}
        yes = {int(r["N"]) for r in rows if r["status"] == "CERTIFIED"}
        _require(no == imp and yes == set(range(2, D * D + 1)) - imp, f"Spectrum status mismatch for D={D}")
    for r in spec:
        t = _validate_spectrum_row(r)
        if r["status"] == "CERTIFIED":
            for rel in (r["cert_path"], r["second_cert_path"]):
                if rel:
                    _require(not Path(rel).is_absolute(), f"Absolute path not allowed: {rel}")
                    fp = ROOT / rel
                    _require(fp.is_file(), f"Missing file: {rel}")
                    _require(cert_triple(fp) == t, f"Triple mismatch in {rel}")
                    checked_paths += 1

    ord_caps = sorted(
        list((CERTS / "cap_ordinary").glob("*.json"))
        + list((CERTS / "cap_ordinary").glob("*.txt"))
    )
    red_caps = sorted((CERTS / "cap_reduced").glob("*.json"))
    ex_certs = sorted((CERTS / "exact").glob("*.json"))
    _require(len(ord_caps) == 241, f"Expected 241 ordinary CAPs, got {len(ord_caps)}")
    _require(len(red_caps) == 4, f"Expected 4 reduced CAPs, got {len(red_caps)}")
    _require(len(ex_certs) == 36, f"Expected 36 exact certs, got {len(ex_certs)}")

    selectors = _loads_strict((CERTS / "root_selectors.json").read_text())
    _require(isinstance(selectors, dict) and len(selectors) == 5, f"Expected 5 root selectors, got {len(selectors) if isinstance(selectors, dict) else type(selectors).__name__}")
    for sha_hex, info in selectors.items():
        _require(isinstance(info, dict) and isinstance(info.get("certificate"), str), f"Invalid root selector entry for {sha_hex}")
        fp = CERTS / "exact" / info["certificate"]
        _require(fp.is_file() and hashlib.sha256(fp.read_bytes()).hexdigest() == sha_hex, f"Root selector hash mismatch for {sha_hex}")

    summary = _loads_strict((DATA / "summary.json").read_text())
    spec_cert_count = sum(1 for r in spec if r["status"] == "CERTIFIED")
    spec_imp_count = sum(1 for r in spec if r["status"] == "IMPOSSIBLE")

    aux_stems = {p.stem for p in (CERTS / "cap_ordinary").glob("*.aux")}
    ord_high_count = 0
    for fp in ord_caps:
        if fp.suffix == ".json":
            doc = _loads_strict(fp.read_text())
            if isinstance(doc, dict) and doc.get("mode") == "high":
                ord_high_count += 1
        elif fp.stem in aux_stems:
            ord_high_count += 1
    ord_std_count = len(ord_caps) - ord_high_count

    cat_ord_paths = {r["cap_cert_path"] for r in cat if r["cap_cert_path"].startswith("certificates/cap_ordinary/")}
    spec_ord_paths = {
        p for r in spec for p in (r["cert_path"], r["second_cert_path"]) if p.startswith("certificates/cap_ordinary/")
    }
    ord_supp_count = len(spec_ord_paths - cat_ord_paths)

    breakdown_expected = {
        "baseline_dyadic_upgraded_cap256": sum(1 for r in cat if r["notes"].startswith("baseline dyadic center upgraded")),
        "ordinary_cap256_new_triples": sum(1 for r in cat if r["notes"].startswith("256-bit Arb Krawczyk CAP")),
        "exact_only_higher_dimension_triples": sum(1 for r in cat if r["status"] == "CERTIFIED_EXACT"),
        "complex_existence_open_real_cohn_cells_cap256": sum(1 for r in cat if "real tightness remains open" in r["notes"]),
        "symmetry_reduced_cap256_triples": sum(1 for r in cat if r["status"] == "CERTIFIED_SYMMETRY_REDUCED_CAP256"),
        "exact_upgrades_of_cap_triples_not_double_counted": sum(1 for r in cat if r["status"] == "CERTIFIED_EXACT_AND_CAP256"),
    }

    cat_ex_paths = {r["exact_cert_path"] for r in cat if r["exact_cert_path"]}
    spec_ex_paths = {
        p for r in spec for p in (r["cert_path"], r["second_cert_path"]) if p.startswith("certificates/exact/")
    }
    alt_ex_paths = set()
    for r in cat:
        if "further exact witnesses:" in r["notes"]:
            tail = r["notes"].split("further exact witnesses:", 1)[1].strip()
            for tok in tail.split():
                alt_ex_paths.add(f"certificates/exact/{tok}")
    all_ex_paths = {f"certificates/exact/{fp.name}" for fp in ex_certs}
    small_spec_ex_paths = {
        p for p in (spec_ex_paths - cat_ex_paths - alt_ex_paths) if Path(p).stem[0].isdigit()
    }
    control_ex_paths = all_ex_paths - cat_ex_paths - alt_ex_paths - small_spec_ex_paths
    ex_expected = {
        "total_files": len(ex_certs),
        "census_algebraic_triples": len(cat_ex_paths),
        "census_strictly_complex_exact_triples": sum(
            1 for r in cat if r["exact_cert_path"] and r["class"] == "STRICTLY_COMPLEX"
        ),
        "alternate_witness_files": len(alt_ex_paths & all_ex_paths),
        "small_spectrum_witness_files": len(small_spec_ex_paths),
        "control_witness_files": len(control_ex_paths),
    }

    _validate_summary(
        summary,
        cat_total=len(cat),
        cat_strict=cls["STRICTLY_COMPLEX"],
        cat_low=cls["LOW_N_COMPLEX"],
        breakdown_expected=breakdown_expected,
        ord_count=len(ord_caps),
        ord_std_expected=ord_std_count,
        ord_high_expected=ord_high_count,
        ord_supp_expected=ord_supp_count,
        red_count=len(red_caps),
        ex_expected=ex_expected,
        spec_total=len(spec),
        spec_cert=spec_cert_count,
        spec_imp=spec_imp_count,
    )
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
        d = _loads_strict((CERTS / "cap_ordinary" / f"{stem}.json").read_text())
        _require(isinstance(d, dict), f"Certificate {stem} must be a JSON object")
        N = _require_int(d.get("N"), f"{stem}.N")
        piv = d.get("pivots")
        _require(isinstance(piv, list), f"{stem}.pivots must be a list")
        colex_edges = [(i, j) for j in range(N) for i in range(j)]
        lex_edges = list(itertools.combinations(range(N), 2))
        deg_colex = [0] * N
        for p_raw in piv:
            p = _require_int(p_raw, f"{stem}.pivot")
            i, j = colex_edges[p]
            deg_colex[i] += 1
            deg_colex[j] += 1
        _require(all(deg > 0 for deg in deg_colex), f"Unexpected zero degree under colex for {stem}")
        deg_lex = [0] * N
        for p_raw in piv:
            p = _require_int(p_raw, f"{stem}.pivot")
            i, j = lex_edges[p]
            deg_lex[i] += 1
            deg_lex[j] += 1
        isolated = [v for v, deg in enumerate(deg_lex) if deg == 0]
        _require(expected_isolated in isolated, f"Expected vertex {expected_isolated} isolated under lex for {stem}, got {isolated}")
        print(f"  [OK] {stem}: colex covers all {N} vertices; wrong lex decoding isolates vertex {isolated} (singular)", flush=True)

    # 2. Variable-W (7, 47, 3) uses LEX; decoding with COLEX makes vertices 13 and 19 an isolated edge (rank 46 < 47)
    d47 = _loads_strict((CERTS / "cap_reduced" / "7_47_3_varw.json").read_text())
    _require(isinstance(d47, dict), "7_47_3_varw must be a JSON object")
    N = _require_int(d47.get("N"), "7_47_3_varw.N")
    omit = d47.get("omit")
    _require(isinstance(omit, list), "7_47_3_varw.omit must be a list")
    omit_ints = [_require_int(idx, "7_47_3_varw.omit") for idx in omit]
    lex_edges = list(itertools.combinations(range(N), 2))
    colex_edges = [(i, j) for j in range(N) for i in range(j)]

    def inc_rank(edge_list):
        M = np.zeros((N, len(omit_ints)), float)
        for col, idx in enumerate(omit_ints):
            i, j = edge_list[idx]
            M[i, col] = M[j, col] = 1.0
        return int(np.linalg.matrix_rank(M))

    r_lex = inc_rank(lex_edges)
    r_colex = inc_rank(colex_edges)
    _require(r_lex == 47 and r_colex == 46, f"Unexpected incidence ranks: lex={r_lex}, colex={r_colex}")
    print(f"  [OK] 7_47_3_varw: lex incidence rank = {r_lex}; wrong colex decoding drops incidence rank to {r_colex} (singular)", flush=True)


def verify_hardening_controls():
    """Explicit -O-safe negative controls for non-assert checks, strict JSON, and numeric validation."""
    print("\n--- Runtime hardening negative controls (active under -O) ---", flush=True)

    def must_reject(name: str, fn) -> None:
        try:
            fn()
        except ValueError as exc:
            print(f"  [OK] {name} -> REJECT ({exc})", flush=True)
            return
        raise ValueError(f"Hardening control failed to reject: {name}")

    must_reject("corrupted expected result via _require", lambda: _require(False, "corrupted expected result"))
    must_reject("JSON NaN constant", lambda: _loads_strict('{"D": NaN, "N": 4, "k": 2}'))
    must_reject("JSON Infinity constant", lambda: _loads_strict('{"D": Infinity, "N": 4, "k": 2}'))
    must_reject("JSON -Infinity constant", lambda: _loads_strict('{"D": -Infinity, "N": 4, "k": 2}'))
    must_reject("bool where integer D expected", lambda: cert_triple_from_dict({"D": True, "N": 4, "k": 2}))
    must_reject("bool where integer N expected", lambda: cert_triple_from_dict({"D": 5, "N": False, "k": 2}))
    must_reject("bool where finite float expected", lambda: _require_finite_float(True, "kappa"))
    must_reject("NaN float value", lambda: _require_finite_float(float("nan"), "kappa"))
    must_reject("Infinity float value", lambda: _require_finite_float(float("inf"), "kappa"))
    must_reject("NaN numeric string", lambda: _parse_finite_float_str("NaN", "kappa_krawczyk"))
    must_reject("Infinity numeric string", lambda: _parse_finite_float_str("Infinity", "kappa_krawczyk"))

    # Regression controls for summary census totals and spectrum contraction bounds
    base_summary = _loads_strict((DATA / "summary.json").read_text())
    summary_kwargs = dict(
        cat_total=178,
        cat_strict=117,
        cat_low=61,
        breakdown_expected={
            "baseline_dyadic_upgraded_cap256": 37,
            "ordinary_cap256_new_triples": 125,
            "exact_only_higher_dimension_triples": 8,
            "complex_existence_open_real_cohn_cells_cap256": 4,
            "symmetry_reduced_cap256_triples": 4,
            "exact_upgrades_of_cap_triples_not_double_counted": 15,
        },
        ord_count=241,
        ord_std_expected=233,
        ord_high_expected=8,
        ord_supp_expected=74,
        red_count=4,
        ex_expected={
            "total_files": 36,
            "census_algebraic_triples": 23,
            "census_strictly_complex_exact_triples": 8,
            "alternate_witness_files": 3,
            "control_witness_files": 2,
            "small_spectrum_witness_files": 8,
        },
        spec_total=170,
        spec_cert=164,
        spec_imp=6,
    )
    for label, bad_val in (
        ("summary census total True", True),
        ("summary census total False", False),
        ("summary census total overflow Inf", float("inf")),
        ("summary census total wrong count 179", 179),
    ):
        bad_summary = _loads_strict(json.dumps(base_summary))
        bad_summary["metrics"]["distinct_census_triples_total"] = bad_val
        must_reject(label, lambda s=bad_summary: _validate_summary(s, **summary_kwargs))

    for label, section, key in (
        ("summary exact_upgrades bool", "census_disjoint_breakdown", "exact_upgrades_of_cap_triples_not_double_counted"),
        ("summary supplementary_low_n bool", "ordinary_cap256_certificates", "supplementary_low_n_and_anchor_certificates"),
        ("summary exact census_algebraic_triples bool", "exact_symbolic_certificates", "census_algebraic_triples"),
        ("summary exact strictly_complex bool", "exact_symbolic_certificates", "census_strictly_complex_exact_triples"),
        ("summary exact alternate_witness_files bool", "exact_symbolic_certificates", "alternate_witness_files"),
        ("summary exact control_witness_files bool", "exact_symbolic_certificates", "control_witness_files"),
        ("summary exact small_spectrum_witness_files bool", "exact_symbolic_certificates", "small_spectrum_witness_files"),
    ):
        bad_summary = _loads_strict(json.dumps(base_summary))
        bad_summary["metrics"][section][key] = True
        must_reject(label, lambda s=bad_summary: _validate_summary(s, **summary_kwargs))

    bad_comp_ord = _loads_strict(json.dumps(base_summary))
    bad_comp_ord["metrics"]["ordinary_cap256_certificates"]["standard_mode"] = 232
    bad_comp_ord["metrics"]["ordinary_cap256_certificates"]["high_mode"] = 9
    must_reject("summary compensating ordinary standard/high swap", lambda: _validate_summary(bad_comp_ord, **summary_kwargs))

    bad_comp_brk = _loads_strict(json.dumps(base_summary))
    bad_comp_brk["metrics"]["census_disjoint_breakdown"]["ordinary_cap256_new_triples"] = 124
    bad_comp_brk["metrics"]["census_disjoint_breakdown"]["symmetry_reduced_cap256_triples"] = 5
    must_reject("summary compensating breakdown swap", lambda: _validate_summary(bad_comp_brk, **summary_kwargs))

    base_cap_row = {
        "D": "5",
        "N": "5",
        "k": "2",
        "status": "CERTIFIED",
        "cert_kind": "cap256",
        "cert_path": "certificates/cap_ordinary/5_5_2.json",
        "tau": "1/2",
        "d_c2": "3/2",
        "kappa_or_exact": "6.5511e-12",
        "notes": "test",
    }
    for label, bad_kappa in (
        ("spectrum kappa NaN", "NaN"),
        ("spectrum kappa Infinity", "Infinity"),
        ("spectrum kappa -Infinity", "-Infinity"),
        ("spectrum kappa true", "true"),
        ("spectrum kappa false", "false"),
        ("spectrum kappa 1e999", "1e999"),
        ("spectrum kappa 0.9 >= 0.5", "0.9"),
    ):
        bad_row = dict(base_cap_row, kappa_or_exact=bad_kappa)
        must_reject(label, lambda row=bad_row: _validate_spectrum_row(row))

    bad_kind_row = dict(base_cap_row, cert_kind="sym_cap256")
    must_reject("spectrum cert_kind/directory mismatch", lambda: _validate_spectrum_row(bad_kind_row))
    bad_exact_row = dict(base_cap_row, cert_kind="exact", cert_path="certificates/exact/5_4_2.json", kappa_or_exact="0.1")
    must_reject("spectrum exact row with numeric kappa", lambda: _validate_spectrum_row(bad_exact_row))
    bad_imp_row = {"D": "5", "N": "2", "k": "2", "status": "IMPOSSIBLE", "cert_kind": "", "cert_path": "", "kappa_or_exact": "0.1", "notes": "imp"}
    must_reject("spectrum impossible row with kappa", lambda: _validate_spectrum_row(bad_imp_row))


def verify_controls():
    print("\n=== [2/7] HOSTILE NEGATIVE AND POSITIVE CONTROLS ===", flush=True)
    subprocess.run(
        _py_cmd(str(VDIR / "verifier_hardened.py"), "--mode", "selftest", "--threads", "1"),
        check=True,
    )
    subprocess.run(
        _py_cmd(str(VDIR / "verify_sym_cap256.py"), "--threads", "1", "--selftest"),
        check=True,
    )
    subprocess.run(
        _py_cmd(str(VDIR / "audit_sym4_independent.py"), "--threads", "1", "--selftest"),
        check=True,
    )
    verify_lex_colex_controls()
    verify_hardening_controls()
    print(
        "PASS controls: 67 + 18 + 6 + 4 + 34 = 129 hostile negative controls "
        "(including -O-verified NaN/Infinity/bool/corrupted checks) and 21 positive controls passed.",
        flush=True,
    )


def verify_reduced():
    print("\n=== [3/7] SYMMETRY-REDUCED 256-BIT ARB KRAWCZYK CAPS (4/4) ===", flush=True)
    res = subprocess.run(
        _py_cmd(str(VDIR / "verify_sym_cap256.py"), "--threads", "1"),
        check=True,
        capture_output=True,
        text=True,
    )
    lines = [_loads_strict(s) for s in res.stdout.strip().splitlines()]
    _require(
        len(lines) == 4 and all(isinstance(r, dict) and r.get("verdict") == "PASS" for r in lines),
        f"Unexpected reduced CAP output: {lines}",
    )
    for r in lines:
        print(f"  PASS ({r['D']},{r['N']},{r['k']}) mode={r['mode']} dim={r['dimension']} kappa={r['kappa']}", flush=True)

    res2 = subprocess.run(
        _py_cmd(str(VDIR / "audit_sym4_independent.py"), "--threads", "1"),
        check=True,
        capture_output=True,
        text=True,
    )
    lines2 = [_loads_strict(s) for s in res2.stdout.strip().splitlines()]
    summary = lines2[-1]
    _require(
        summary == {"certificates": 4, "projectors": 170, "pairs": 3980, "verdict": "ALL PASS"},
        f"Unexpected independent audit summary: {summary}",
    )
    print("PASS reduced CAPs: 4/4 Krawczyk contracted + 4/4 independent all-pairs check (170 projectors, 3,980 pairs).", flush=True)


def verify_compact_5_13_2():
    """Verify the closed-form radical formula for (5, 13, 2) in 256-bit Arb arithmetic."""
    from flint import arb, acb, acb_mat, ctx
    ctx.prec, ctx.threads = 256, 1

    def cis(c):
        _require(-1 < c < 1, f"cos argument out of (-1, 1): {c}")
        return acb(c, (1 - c * c).sqrt())

    def block(s):
        h = (234 + 8 * s).sqrt()
        p, r, q, t, u = (26 + s) / 60, -h / 60, arb(7) / 20, (-13 + s + h) / 60, (13 - s) / 30
        a, b = ((p + r) * u / 2).sqrt(), ((q + t) * u / 2).sqrt()
        m, L = a * b / u, ((p - r) * (q - t)).sqrt() / 2
        c = (arb(13) / 120 - a * a - m * m - L * L) / (2 * m * L)
        _require(
            (arb(".22") < c < arb(".23")) if s > 0 else (arb(".38") < c < arb(".39")),
            f"Unexpected block parameter c={c}",
        )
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
    _require(arb("-.77") < e < arb("-.76"), f"Unexpected phase parameter e={e}")
    y = cis(e)
    T = A[0, 4] * B[0, 4] + A[0, 2] * B[0, 2].conjugate() * y
    _require(T.imag > arb(".06"), f"Unexpected T.imag={T.imag}")
    x = acb(0, 1) * T / abs(T)
    V = [x, x, y, y, 1]
    planes = [acb_mat([[int(i == j and i in (2, 3)) for j in range(5)] for i in range(5)])]
    for P, shift in [(A, 0), (conj(B, V), 1)]:
        for j in range(6):
            planes.append(conj(P, [acb(0, arb.pi() * f * (2 * j - shift) / 6).exp() for f in (1, -1, 2, -2, 0)]))
    for i, P in enumerate(planes):
        for z in (P * P - P).entries():
            _require(z.contains(0) and abs(z) < arb("1e-60"), f"Idempotency failed for plane {i}: {z}")
        for M in planes[:i]:
            z = (P * M).trace() - arb(7) / 10
            _require(z.contains(0) and abs(z) < arb("1e-60"), f"Pair overlap failed for plane {i}: {z}")
    total = sum(planes, acb_mat(5, 5))
    for i in range(5):
        for j in range(5):
            z = total[i, j] - (i == j) * arb(26) / 5
            _require(z.contains(0) and abs(z) < arb("1e-60"), f"Tightness failed at ({i},{j}): {z}")
    print("  PASS compact radical formula (5, 13, 2) in 256-bit Arb (< 1e-60)", flush=True)


def verify_exact():
    print("\n=== [4/7] EXACT SYMBOLIC CERTIFICATES (36/36) ===", flush=True)
    files = sorted((CERTS / "exact").glob("*.json"))
    _require(len(files) == 36, f"Expected 36 exact certificates, got {len(files)}")
    t0 = time.time()
    res = subprocess.run(
        _py_cmd(
            str(VDIR / "verifier_hardened.py"),
            "--mode",
            "exact",
            "--threads",
            "1",
            "--root-selectors",
            str(CERTS / "root_selectors.json"),
            *map(str, files),
        ),
        check=True,
        capture_output=True,
        text=True,
    )
    rows = [_loads_strict(s) for s in res.stdout.strip().splitlines()]
    _require(
        len(rows) == 36 and all(isinstance(r, dict) and r.get("verdict") == "PASS" for r in rows),
        f"Exact certificate verification failed: {rows}",
    )
    verify_compact_5_13_2()
    print(f"PASS exact symbolic: 36/36 certificates verified in {time.time() - t0:.2f}s.", flush=True)


def verify_caps(sample_only=False):
    label = "SAMPLE ORDINARY CAPS (6)" if sample_only else "ALL ORDINARY 256-BIT ARB KRAWCZYK CAPS (241/241)"
    print(f"\n=== [5/7] {label} ===", flush=True)
    json_files = sorted((CERTS / "cap_ordinary").glob("*.json"))
    txt_files = sorted((CERTS / "cap_ordinary").glob("*.txt"))
    _require(
        len(json_files) == 204 and len(txt_files) == 37,
        f"Expected 204 JSON and 37 txt CAPs, got {len(json_files)} and {len(txt_files)}",
    )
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
            _py_cmd(
                str(VDIR / "verifier_hardened.py"),
                "--mode",
                "cap",
                "--prec",
                "256",
                "--threads",
                "1",
                *map(str, chunk),
            ),
            check=True,
            capture_output=True,
            text=True,
        )
        rows = [_loads_strict(s) for s in res.stdout.strip().splitlines()]
        _require(len(rows) == len(chunk), f"Expected {len(chunk)} rows, got {len(rows)}")
        for r in rows:
            _require(isinstance(r, dict) and r.get("verdict") == "PASS", f"Ordinary CAP failed: {r}")
            passed += 1
            if r["cap_type"] == "high":
                high_cnt += 1
            else:
                std_cnt += 1
            kappa_val = _parse_finite_float_str(r["kappa_krawczyk"], "kappa_krawczyk")
            _require(0.0 <= kappa_val < 0.5, f"Invalid kappa_krawczyk: {kappa_val}")
            max_kappa = max(max_kappa, kappa_val)
        print(f"  progress: {passed}/{len(files)} CAPs passed ({time.time() - t0:.1f}s)", flush=True)
    if not sample_only:
        _require(passed == 241 and std_cnt == 233 and high_cnt == 8, f"Unexpected CAP counts: {(passed, std_cnt, high_cnt)}")
    print(
        f"PASS ordinary CAPs: {passed}/{len(files)} (standard={std_cnt}, high={high_cnt}, "
        f"max kappa={max_kappa:.4e}) in {time.time() - t0:.1f}s.",
        flush=True,
    )


def verify_identities():
    print("\n=== [6/7] EXACT ALGEBRAIC THEOREM IDENTITIES ===", flush=True)
    subprocess.run(_py_cmd(str(VDIR / "verify_algebraic_identities.py")), check=True)


def verify_appendix():
    print("\n=== [7/7] APPENDIX A VS JSON CONSISTENCY ===", flush=True)
    subprocess.run(_py_cmd(str(VDIR / "verify_appendix_a.py")), check=True)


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
