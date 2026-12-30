# Certificate Archive and Decoding Specifications

This directory holds all **245** 256-bit Arb Krawczyk computer-assisted proof (CAP) certificates and all **36** exact symbolic certificates supporting [paper/MANUSCRIPT.md](../paper/MANUSCRIPT.md).

## Inventory

| Subdirectory / File | Count | Description |
| --- | ---: | --- |
| `cap_ordinary/` | 241 (+ 2 `.aux`) | Ordinary 256-bit Arb Krawczyk CAPs: 233 standard-mode + 8 high-mode (`204` JSON + `37` dyadic `.txt` with `2` `.aux` sidecars `6_34_3.aux`, `6_35_3.aux`) |
| `cap_reduced/` | 4 | Symmetry-reduced 256-bit Arb Krawczyk CAPs: `5_23_2_c3.json`, `7_47_3_varw.json`, `6_36_2_wh.json`, `8_64_3_wh.json` |
| `exact/` | 36 | Exact symbolic JSON witnesses: 23 census algebraic triples + 3 alternate witnesses (`H_6_19_2b.json`, `H_8_41_4_1.json`, `H_8_41_4_2.json`) + 2 controls (`F2_4_10_2.json`, `F3_8_25_4.json`) + 8 small spectrum witnesses (`5_4_2.json`, `6_2_3.json`, `6_3_3.json`, `6_4_3.json`, `7_4_3.json`, `8_2_4.json`, `8_3_4.json`, `8_4_4.json`) |
| `root_selectors.json` | 5 entries | Isolating rational intervals keyed by certificate SHA-256 for the five non-sextic cyclotomic minimal polynomials (`B_6_26_3`, `B_6_32_3`, `F2_4_10_2`, `F2_6_20_3`, `F2_8_34_4`) |

## Critical Decoding Warning: Lex vs Colex Pair Indexing

Two different unordered-pair indexings are used across the archive. **Mismatched decoding yields singular recovery matrices:**

1. **High-mode ordinary CAPs (`cap_ordinary/` with `mode == "high"`):**
   Every integer pivot `p` in `pivots` (or line 2 of `.aux`) denotes the unordered pair `(i, j)` with zero-based `0 <= i < j < N` in **colexicographic (colex) order**:
   ```python
   edges = [(i, j) for j in range(N) for i in range(j)]   # p = j*(j - 1)//2 + i
   ```
   **Warning:** Decoding high-mode ordinary CAPs with lexicographic order isolates vertices `29`, `43`, and `20` in `(7, 49, 3)`, `(8, 62, 4)`, and `(8, 64, 4)`, respectively, making the Theorem 6 recovery matrix `L` singular.

2. **Variable-`W` symmetry-reduced CAP (`cap_reduced/7_47_3_varw.json`):**
   Every integer index in `omit` denotes the unordered pair `(i, j)` with zero-based `0 <= i < j < 47` in **lexicographic (lex) order**:
   ```python
   edges = [(i, j) for i in range(47) for j in range(i + 1, 47)]
   ```
   **Warning:** Decoding `7_47_3_varw.json` with colex order places `(13, 19)` in an isolated edge, making incidence rows `13` and `19` identical and dropping incidence rank from `47` to `46` (singular recovery matrix).

Both failure modes are tested directly by `verification/verify_all.py --mode controls`.

## Ordinary CAP Coordinate Schema (`cap_ordinary/`)

* Each frame is an isometry `X_i` of shape `(D, k)` over `C`.
* `coords` contains `2 * D * N * k` signed integers divided by `2^scale_bits` (`scale_bits = 60` for `.txt` files).
* Adjacent pairs `(coords[2*m], coords[2*m + 1])` give `(Re, Im)` in frame-major, row-major, column-major order: `m = (i * D + r) * k + c`.
* Standard mode omits the star at vertex `N - 1` plus edge `(0, 1)` (unsigned incidence determinant `+/- 2`).
* High mode (`D^2 - N in {0, 1, 2}`) omits the `N + D^2 - 1` pairs listed in `pivots` (colex order) and recovers them via Theorem 6 using interval inverses of `K` and `L`. For `c = 2`, `W_spec` provides `2 * (blocks - 1)` scaled integer parameters (`blocks = (D - s) // 2`, `s = 3` if `D` odd else `0`); the last `2 x 2` normal block is reconstructed from `sum a^2 = (D - s)/(2D)` and `sum a*b = 0`, with off-diagonal `z = sqrt(2/D - a^2 - b^2)`.

## Symmetry-Reduced CAP Schema (`cap_reduced/`)

All four reduced certificates use coordinate denominator `2^160`, contraction box radius `r = 2^-100`, and zero-based frozen indices `fixed`:

* **Graph-chart planes (`5_23_2_c3.json`, `7_47_3_varw.json`):** For each pivot list `piv` of length `k`, place the `k x k` identity on rows `piv[0], ..., piv[k - 1]` in the recorded order (`A[piv[j], j] = 1`). Take the remaining `D - k` rows in strictly ascending order (`[i for i in range(D) if i not in piv]`) and fill entries in row-major order across columns `0..k - 1`, consuming consecutive `(Re, Im)` integer pairs divided by `2^160`. Form `P = A (A^* A)^(-1) A^*`.
* **`5_23_2_c3.json` (`D=5, N=23, k=2`, `fixed=[27, 89]`):**
  * `coords[0..83]` give 7 free graph planes (12 integers each), generating consecutive triples `(P_b, C P_b C^*, C^2 P_b C^{*2})` for frames `0..20`.
  * `coords[84..91]` give 2 `C`-fixed planes (frames `21, 22`): each sums one eigenline from the `omega` eigenspace and one from the `omega^2` eigenspace using spectral projector columns `[0, 3]` (reversed to `[3, 0]` when `swap[f][j] == 1`) with coefficient vector `(1, z)`.
  * Pair orbits (85 total) are ordered by first-encounter lexicographic pair `(i, j)`.
  * **Completion-row ordering (`rows`, 17 indices in `0..46`):** indices `0..22` are vertex incidence rows `0..22`; indices `23..46` are the 24 Hermitian probes `probes(5)[:-1]` produced by `for i in range(5): for j in range(i + 1): for c in ([1, 1j] if i != j else [1])` (upper-triangular colex order interleaving real and imaginary parts, omitting diagonal `(4, 4)`). Using diagonal-first lex probe ordering with the recorded `rows` indices fails invertibility.
* **`7_47_3_varw.json` (`D=7, N=47, k=3`, `fixed=[202, 389, 617, 713]`):**
  * `coords[0..1127]` give 47 graph planes (24 integers each); `coords[1128..1129]` divided by `2^160` give the moving normal block `(x, y)`.
  * `tan_half` divided by `2^160` gives `h` for the equilateral scalar sector `sqrt(2/7) * ((1 - h^2 + 2ih)/(1 + h^2)) * omega^j` (`j = 0, 1, 2`).
  * The second `2 x 2` normal block is reconstructed deterministically as `u = sqrt(2/7 - x^2)`, `v = -x*y/u`, and `z = sqrt(2/7 - a^2 - b^2)` in each block.
  * `omit` (length 95) uses **lexicographic** pair order; completion uses all 95 rows (`0..46` incidences + `47..94` `probes(7)[:-1]`).
* **`6_36_2_wh.json` (`D=6, N=36, k=2`) and `8_64_3_wh.json` (`D=8, N=64, k=3`):**
  * `fixed = []`, `coords` has length `6` (`D=6`) or `10` (`D=8`), denominator `2^160`.
  * `basis` gives column lists in the `1, omega, omega^2` spectral projectors of the order-3 Clifford unitary `C`; each nonempty list of length `b` forms `B (1, z_1, ..., z_{b-1})^T` consuming `2(b - 1)` integers.
  * Nonzero displacement orbits under negation and the Clifford matrix `M` are ordered by smallest lexicographic representative; the final orbit (`(2, 0)` for `D=6`, `(2, 7)` for `D=8`) is recovered from the exact displacement sum `Dk^2 - k`.
