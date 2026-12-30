# Complex Equichordal Tight Fusion Frames: Complete Spectra, Open Non-Half-Rank r-SICs, Infinite Families, and 245 Krawczyk-Certified Proofs

**Author:** Wayde Lyle, Independent (Isle of Man), ORCID [0009-0002-3379-4540](https://orcid.org/0009-0002-3379-4540)

This repository contains the manuscript, complete machine-verifiable certificate archive, census datasets, and single-threaded 256-bit Arb verification suite for complex equichordal tight fusion frames $\operatorname{ECTFF}_{\mathbb C}(D, N, k)$.

## Main Results

1. **Four complete complex existence spectra (Theorem 1):** Exact necessary and sufficient cardinality spectra across 170 tested cardinalities (164 certified, 6 proved impossible):
   - $(5, N, 2)$: $4 \le N \le 25$, $N \ne 24$
   - $(6, N, 3)$: $2 \le N \le 36$
   - $(7, N, 3)$: $4 \le N \le 49$, $N \ne 48$
   - $(8, N, 4)$: $2 \le N \le 64$
2. **Two unconditional non-half-rank $r$-SICs (Theorem 2):** Rigorous 256-bit Arb Krawczyk existence proofs for $\operatorname{ECTFF}_{\mathbb C}(6, 36, 2)$ ($\tau = 22/35$, $d_c^2 = 48/35$, $6 \times 6$ system, $\kappa < 9.77 \cdot 10^{-16}$) and $\operatorname{ECTFF}_{\mathbb C}(8, 64, 3)$ ($\tau = 23/21$, $d_c^2 = 40/21$, $10 \times 10$ system, $\kappa < 1.29 \cdot 10^{-15}$). Both lie outside the admissible ranks covered by known SIC divisibility theory ($8 \nmid 35$, $15 \nmid 63$; cf. Ozols, October 2026 Lean formalization `marozols/SIC-existence` for admissible ranks).
3. **Three unconditional infinite complex families (Theorem 3) and EDF/MUB construction (Theorem 4):**
   - $\mathrm{F1}$: $(2\ell, 2\ell^2 + 1, \ell)$ for all $\ell \ge 1$ (real instances $\ell = 3$ and $\ell = 11$ already known over $\mathbb R$: Bentley `doi:10.5281/zenodo.25573035`, Fadeev `golay243`)
   - $\mathrm{F2}$: $(2\ell, 2\ell^2 + 2, \ell)$ for all $\ell \ge 1$ (using the Ge `QBD-003` bordered-involution mechanism)
   - $\mathrm{F3}$: $(2^d, d 2^d + 1, 2^{d-1})$ and $(2^d, d 2^d + 2, 2^{d-1})$ for all $d \ge 1$ (via Kotzig / Rosa cube $\alpha$-labellings)
   - External difference families + mutually unbiased bases for $m \ge 2$ blocks: $(m\ell, m(m-1)\ell^2 + 1, \ell)$ (strictly complex for $m \ge 3$), realized explicitly at $(6, 25, 2)$ and rational-generator $(12, 97, 4)$.
4. **Higher-rank codimension-one obstruction (Theorem 5):** Extension of the known rank-one codimension-one nonexistence theorem (van den Berg `doi:10.5281/zenodo.24910517`, Kobayashi `endpoint-tight-simplices-flat`, Fickus, Jasper, & Mixon `arXiv:2605.28738`, Cohn, Kumar, & Minton Conjecture 4.13) to all higher ranks $2 \le k \le D - 2$ in odd dimensions $D \ge 5$ over $\mathbb R, \mathbb C, \mathbb H$.
5. **178-triple deduplicated complex census (`data/master_catalog.csv`):**
   - **117** strictly complex triples ($2N > D(D+1)$) and **61** low-$N$ complex existence triples (including complex existence proofs for the four open real Grassmannian table cells $(8, 31, 4)$, $(8, 32, 4)$, $(7, 18, 2)$, $(8, 29, 3)$, where real tightness remains open; cf. Fadeev `notbound`, Kremer $99.99994\%$ bound at $(8, 31, 4)$, Vos `doi:10.5281/zenodo.21640498`, Bentley `doi:10.5281/zenodo.25573035`).
   - **23** triples with explicit exact algebraic realizations (`36` exact symbolic certificate files in total including alternates, controls, and 8 small spectrum witnesses).
   - **245** 256-bit Arb Krawczyk CAP certificates (`241` ordinary + `4` symmetry-reduced).
   - **Self-overlap:** `0/90` shared triples with Lyle (`doi:10.5281/zenodo.25779545`, real Grassmannian packings). The 37 baseline dyadic `.txt` certificates were carried forward and upgraded from an earlier unpublished computational stage of this project.
   - **Unread-paper disclosure:** Applied and Computational Harmonic Analysis 2024, *"Naimark-spatial families of equichordal tight fusion frames"* (`doi:10.1016/j.acha.2024.101720`), was consulted by metadata only; readers with access should compare its parameter list against the census.

![Cardinality spectra by ambient dimension and rank](figures/FIG_spectrum_frontier.png)

## Critical Decoding Note (Lex vs Colex Pair Indexing)

Independent readers implementing their own verifier must observe the pair-indexing distinction documented in [certificates/README.md](certificates/README.md) and [paper/APPENDICES.md](paper/APPENDICES.md):

- **High-mode ordinary CAPs (`certificates/cap_ordinary/`, `mode == "high"`):** `pivots` uses **colexicographic (colex) order** `p = j*(j - 1)//2 + i` (`[(i, j) for j in range(N) for i in range(j)]`). Decoding in lex order isolates vertices `29`, `43`, and `20` in `(7, 49, 3)`, `(8, 62, 4)`, and `(8, 64, 4)`, yielding singular recovery matrices.
- **Variable-`W` reduced CAP (`certificates/cap_reduced/7_47_3_varw.json`):** `omit` uses **lexicographic (lex) order** `[(i, j) for i in range(47) for j in range(i + 1, 47)]`. Decoding in colex order isolates edge `(13, 19)` and drops incidence rank from `47` to `46`, yielding a singular recovery matrix.

## Repository Layout

- [paper/MANUSCRIPT.md](paper/MANUSCRIPT.md) and [paper/APPENDICES.md](paper/APPENDICES.md): Full paper, proofs, sporadic generators, dyadic centers, and decoding schemas.
- [data/master_catalog.csv](data/master_catalog.csv), [data/complete_spectra_manifest.csv](data/complete_spectra_manifest.csv), [data/summary.json](data/summary.json): Portable repo-relative census and spectrum tables.
- [certificates/](certificates/): All 245 Krawczyk CAPs (`cap_ordinary/`, `cap_reduced/`), all 36 exact symbolic JSON certificates (`exact/`), `root_selectors.json`, and [certificates/README.md](certificates/README.md).
- [verification/](verification/): Portable single-threaded 256-bit Arb verifiers, independent all-pairs checker, exact SymPy identity checker, and 77 hostile negative controls.
- [figures/](figures/): High-DPI `FIG_spectrum_frontier.png` and generator script `generate_figures.py`.
- [SHA256SUMS](SHA256SUMS): SHA-256 digests for all non-manifest files.

## Quick Verification

Requires Python 3.11+ with `python-flint` (Arb/Acb), `numpy`, `scipy`, and `sympy`.

```sh
# 1. Verify file integrity
shasum -a 256 -c SHA256SUMS

# 2. Fast verification (manifests, 77 hostile controls, 4/4 reduced CAPs, 36/36 exact, 6 sample CAPs, algebraic identities)
python3 verification/verify_all.py --mode fast

# 3. Full verification (all 245/245 256-bit Arb Krawczyk CAPs + 36/36 exact + 77 hostile controls + manifests + identities)
python3 verification/verify_all.py --mode all
```

## License

MIT License. Copyright (c) 2026 Wayde Lyle. See [LICENSE](LICENSE).
