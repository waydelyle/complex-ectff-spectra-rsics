# Appendices to Complex Equichordal Tight Fusion Frames

**Author:** Wayde Lyle, Independent (Isle of Man), ORCID [0009-0002-3379-4540](https://orcid.org/0009-0002-3379-4540)

Companion to [MANUSCRIPT.md](MANUSCRIPT.md).

## Appendix A. Compact data for the sporadic orbits

For each stem below take the labels of Section 3 in [MANUSCRIPT.md](MANUSCRIPT.md). Start each of the first $k$ rows with diagonal $k/D$ and use the listed strictly upper entries in increasing column order. Supply lower entries by conjugation. Write the resulting first $k$ rows as $[A\ B]$. The remaining principal block is $B^* A^{-1} B$, since $A$ is invertible and the projection has rank $k$ (invertibility is certified by positive leading determinants in the specified real embeddings). These data give one generator for every sporadic orbit needed beyond the formulas in Sections 2 and 3. The full exact JSON files in `certificates/exact/` also include the alternative witnesses (`H_6_19_2b.json`, `H_8_41_4_1.json`, `H_8_41_4_2.json`).

Indices start at zero. The notation uses `I` for the imaginary unit, `sqrt` for the positive square root, and `**` for exponentiation. The sextic root $h$ is selected as in Section 3.3.

```text
G_6_16_2
  0,1   sqrt(5)*sqrt(3*sqrt(6) + 8)/30
  0,2   sqrt(8 - 3*sqrt(6))*sqrt(3*sqrt(6) + 8)/15
  0,3   -sqrt(10)*sqrt(3*sqrt(6) + 8)/30 + sqrt(15)*sqrt(3*sqrt(6) + 8)/30
  0,4   -sqrt(2)*sqrt(3*sqrt(6) + 8)/60 + sqrt(3)*sqrt(3*sqrt(6) + 8)/30
        +I*(-sqrt(10)*sqrt(3*sqrt(6) + 8)/20 + sqrt(15)*sqrt(3*sqrt(6) + 8)/30)
  0,5   -sqrt(3*sqrt(6) + 8)/30 + sqrt(6)*sqrt(3*sqrt(6) + 8)/30
        +I*(-sqrt(5)*sqrt(3*sqrt(6) + 8)/15 + sqrt(30)*sqrt(3*sqrt(6) + 8)/30)
  1,2   sqrt(5)*sqrt(8 - 3*sqrt(6))/30
  1,3   sqrt(2)/6
  1,4   sqrt(10)/15
  1,5   sqrt(30)/30

H_6_18_3
  0,1   1/4+I*(-sqrt(51)/68)
  0,2   -1/4+I*(-sqrt(51)/68)
  0,3   sqrt(102)/34
  0,4   0
  0,5   0+I*(sqrt(17)/34)
  1,2   0
  1,3   sqrt(17)/34
  1,4   -1/4+I*(sqrt(51)/68)
  1,5   0+I*(-sqrt(102)/34)
  2,3   sqrt(17)/34
  2,4   1/4+I*(sqrt(51)/68)
  2,5   0+I*(-sqrt(102)/34)

H_6_19_2
  0,1   sqrt(2)/6
  0,2   sqrt(6)/18
  0,3   sqrt(6)/9
  0,4   sqrt(6)/18
  0,5   sqrt(2)/6
  1,2   -sqrt(3)/18+I*(sqrt(3)/18)
  1,3   sqrt(3)/18+I*(-sqrt(3)/18)
  1,4   sqrt(3)/9+I*(-sqrt(3)/9)
  1,5   (1)/6+I*((1)/6)

H_6_21_3
  0,1   sqrt(10)/20
  0,2   sqrt(30)/20
  0,3   sqrt(10)/20
  0,4   sqrt(30)/20
  0,5   sqrt(5)/10
  1,2   0+I*(sqrt(5)/10)
  1,3   -sqrt(3)/36+I*(-7*sqrt(15)/180)
  1,4   1/4+I*(-sqrt(5)/20)
  1,5   -sqrt(6)/9+I*(-sqrt(30)/180)
  2,3   1/4+I*(-sqrt(5)/20)
  2,4   -sqrt(3)/12+I*(sqrt(15)/60)
  2,5   0+I*(sqrt(10)/20)

H_7_29_3
  0,1   (1)/7
  0,2   (1)/7
  0,3   sqrt(3)/7
  0,4   sqrt(3)/7
  0,5   sqrt(3)/7
  0,6   (1)/7
  1,2   (-1)/7
  1,3   -sqrt(2)/14-sqrt(3)/21+I*((-1)/7+sqrt(6)/42)
  1,4   sqrt(2)/7+I*((1)/7)
  1,5   sqrt(3)/7
  1,6   -sqrt(6)/14+I*(-sqrt(2)/14)
  2,3   sqrt(3)/21+I*(sqrt(6)/21)
  2,4   sqrt(3)/7
  2,5   -sqrt(3)/7
  2,6   (1)/7+I*(-sqrt(2)/7)

H_7_31_3
  0,1   sqrt(2)/7
  0,2   sqrt(70)/35
  0,3   2*sqrt(5)/35
  0,4   sqrt(70)/35
  0,5   2*sqrt(10)/35
  0,6   sqrt(2)/7
  1,2   (2*sqrt(35)/245)*((571493)*h**0/310400+(-79533)*h**1/4345600+(-42191)*h**2/43456000+(-447)*h**3/17382400+(9)*h**4/21728000+h**5/86912000)
        +I*((2*sqrt(6965)/245)*((20018443)*h**0/61769600+(13733617)*h**1/864774400+(-3441841)*h**2/8647744000+(-49957)*h**3/3459097600+(459)*h**4/4323872000+(51)*h**5/17295488000))
  1,3   (2*sqrt(10)/245)*((-29561)*h**0/49664+(-330583)*h**1/496640+(9253)*h**2/993280+(4951)*h**3/9932800+(-9)*h**4/2483200-h**5/9932800)
        +I*((2*sqrt(1990)/245)*((-1333241)*h**0/9883136+(-1199703)*h**1/98831360+(9253)*h**2/197662720+(4951)*h**3/1976627200+(-9)*h**4/494156800-h**5/1976627200))
  1,4   (2*sqrt(35)/245)*((-7)*h**0/20)+I*((2*sqrt(6965)/245)*((7)*h**0/20))
  1,5   (4*sqrt(5)/245)*((1885611)*h**0/2483200+(1811981)*h**1/4966400+(-146943)*h**2/49664000+(-4057)*h**3/19865600+(27)*h**4/24832000+(3)*h**5/99328000)
        +I*((4*sqrt(995)/245)*((-3481737)*h**0/5094400+(-221327)*h**1/10188800+(68581)*h**2/101888000+(979)*h**3/40755200+(-9)*h**4/50944000-h**5/203776000))
  1,6   (2/49)*((1043)*h**0/1000)+I*((2*sqrt(199)/49)*((-343)*h**0/1000))
  2,3   (2*sqrt(14)/245)*((-3087681)*h**0/248320+(-174607)*h**1/496640+(60621)*h**2/4966400+(167)*h**3/397312+(-9)*h**4/2483200-h**5/9932800)
        +I*((2*sqrt(2786)/245)*((26662331)*h**0/49415680+(3953797)*h**1/98831360+(-814271)*h**2/988313600+(-12289)*h**3/395325440+(99)*h**4/494156800+(11)*h**5/1976627200))
  2,4   (2/35)*((109)*h**0/56+h**1/56)+I*((2*sqrt(199)/35)*((1689)*h**0/22288+(-79)*h**1/11144-h**2/445760+h**3/445760))
  2,5   (4*sqrt(7)/245)*((1078221)*h**0/248320+(-323973)*h**1/3476480+(-96511)*h**2/34764800+(-447)*h**3/13905920+(9)*h**4/17382400+h**5/69529600)
        +I*((4*sqrt(1393)/245)*((24257421)*h**0/49415680+(19212247)*h**1/691819520+(-3890911)*h**2/6918195200+(-65291)*h**3/2767278080+(549)*h**4/3459097600+(61)*h**5/13836390400))
  2,6   (2*sqrt(35)/245)*((269373)*h**0/620800+(1811981)*h**1/8691200+(-146943)*h**2/86912000+(-4057)*h**3/34764800+(27)*h**4/43456000+(3)*h**5/173824000)
        +I*((2*sqrt(6965)/245)*((-497391)*h**0/1273600+(-221327)*h**1/17830400+(68581)*h**2/178304000+(979)*h**3/71321600+(-9)*h**4/89152000-h**5/356608000))

H_8_41_4_0
  0,1   0
  0,2   sqrt(5)/10
  0,3   0
  0,4   sqrt(5)/10
  0,5   sqrt(5)/10
  0,6   sqrt(5)/10
  0,7   sqrt(5)/10
  1,2   sqrt(5)/10
  1,3   -sqrt(35)/40+I*(3*sqrt(5)/40)
  1,4   sqrt(5)/10
  1,5   -sqrt(5)/10
  1,6   -sqrt(5)/10
  1,7   0
  2,3   sqrt(5)/10
  2,4   0
  2,5   0
  2,6   -sqrt(35)/40+I*(-3*sqrt(5)/40)
  2,7   sqrt(35)/40+I*(3*sqrt(5)/40)
  3,4   -sqrt(5)/16+I*(-sqrt(35)/80)
  3,5   sqrt(5)/10
  3,6   -sqrt(5)/16+I*(-sqrt(35)/80)
  3,7   -3*sqrt(5)/40+I*(sqrt(35)/40)
```

## Appendix B. Dyadic centers for Theorem 2

The data below specify the small square Weyl-Heisenberg systems for $(6, 36, 2)$ and $(8, 64, 3)$ directly (`certificates/cap_reduced/6_36_2_wh.json` and `certificates/cap_reduced/8_64_3_wh.json`). For each eigenvalue in order $1, \omega, \omega^2$ of the order-3 Clifford unitary $C$ in Section 6.3, take the indicated zero-based columns of its spectral projector $E_j$. Skip an empty list. For each nonempty column list of length $b$, form the coefficient vector $(1, z_1, \ldots, z_{b-1})^T$ and consume consecutive integer pairs below as real and imaginary numerators in the displayed order. The common denominator is $2^{160}$ and every coordinate is active (`fixed = []`). Sum the resulting orthogonal rank-1 projectors.

```text
D = 6    columns = [[5, 0, 1], [], [4, 2]]
-974064996952673349685143788658690317304691434697
-1029493248093662889844553312712884475985027373264
670931554043281712672248665661597108453504836831
-506534454154754860736401948024240295232591784669
457282108944322135374116077739528741113672104454
-523262928607950972793283964035851340468560937411
D = 8    columns = [[2, 3, 7], [0, 6], [4, 5, 2]]
-361005403958803633928959765030124912928150037523
-511072295114456107457767400619601840500190176414
410638853425443068106538793059128650602346725358
-22700855963664188892472832038524482083938448823
1390551966696787494755662540258805472076079090237
-376974327471518052199118051052769996944450746344
700490460438936716812043604959802679259267624429
-549038726597684681981925156542914255935457204159
-776958349442161777379252979336783300428463352356
-161316880601199664922200144491674011333587900517
```

## Appendix C. Portable repository layout and reproduction commands

All paths in this repository, its CSV manifests, and its verification scripts are strictly repository-relative.

```text
.
├── README.md
├── LICENSE
├── SHA256SUMS
├── .zenodo.json
├── paper/
│   ├── MANUSCRIPT.md
│   └── APPENDICES.md
├── data/
│   ├── master_catalog.csv                # 178 deduplicated census triples (117 strict + 61 low-N)
│   ├── complete_spectra_manifest.csv     # 170 spectrum rows (164 certified + 6 impossible)
│   └── summary.json                      # machine-readable counts and prior-art status
├── certificates/
│   ├── README.md                         # decoding schemas, lex/colex & reduced coordinate specs
│   ├── root_selectors.json               # 5 real root selector intervals for non-radical minpolys
│   ├── cap_ordinary/                     # 241 ordinary 256-bit Arb CAPs (204 .json, 37 .txt, 2 .aux)
│   ├── cap_reduced/                      # 4 symmetry-reduced 256-bit Arb CAPs
│   └── exact/                            # 36 exact symbolic JSON witnesses (28 main + 8 small)
├── verification/
│   ├── verify_all.py                     # master end-to-end verification runner
│   ├── verifier_hardened.py              # hardened 256-bit Arb CAP & exact verifier (61 hostile tests)
│   ├── verify_sym_cap256.py              # symmetry-reduced 256-bit Arb CAP verifier (12 hostile tests)
│   ├── audit_sym4_independent.py         # independent Gram-Schmidt all-pairs checker (3,980 pairs)
│   ├── verify_algebraic_identities.py    # exact SymPy & integer verification of theorem lemmas
│   ├── verify_appendix_a.py              # parses Appendix A sporadic formulas & verifies against JSON
│   └── fixtures/                         # 5 self-test fixtures for verifier_hardened.py
└── figures/
    ├── FIG_spectrum_frontier.png         # Figure 1 (crisp high-DPI PNG)
    └── generate_figures.py               # reproducible script for Figure 1
```

To verify the entire archive from the repository root (tested with Python 3.14, python-flint 0.9.0, NumPy 2.6.0, SciPy 1.18.1, SymPy 1.14.0):

```sh
shasum -a 256 -c SHA256SUMS
python3 verification/verify_all.py --mode all
```

For a rapid smoke check (manifests, all 77 hostile controls, 4/4 symmetry-reduced CAPs, 36/36 exact symbolic witnesses, 6 sample ordinary CAPs, all algebraic identities, and Appendix A vs JSON consistency):

```sh
python3 verification/verify_all.py --mode fast
```

## Appendix D. Decoding schemas and coordinate conventions

This appendix specifies every indexing and decoding convention required to write an independent verifier from scratch without inspecting the supplied verification code.

### D.1 Ordinary CAPs (`certificates/cap_ordinary/`)

* **JSON certificates (`*.json`, 204 files):** Fields `D`, `N`, `k`, `mode` (`"standard"` or `"high"`), `scale_bits` (integer, typically 60), `coords` (list of $2 D N k$ signed integers). For frame $i \in \{0, \ldots, N-1\}$, row $r \in \{0, \ldots, D-1\}$, column $c \in \{0, \ldots, k-1\}$, entry $(r, c)$ of isometry $X_i \in \mathbb C^{D \times k}$ is `(coords[idx] + i * coords[idx + 1]) / 2^scale_bits`, where `idx = 2 * ((i * D + r) * k + c)`.
* **Legacy dyadic text certificates (`*.txt`, 37 files):** Filename `{D}_{N}_{k}.txt` encodes $(D, N, k)$; whitespace-separated signed integers give `coords` with `scale_bits = 60`. Mode is `"high"` when $D^2 - N \le 2$ and $D = 2k$ (namely `6_34_3.txt` and `6_35_3.txt`), which carry matching `.aux` sidecar files whose first line lists space-separated integer `W_spec.params` (empty for $c = 1$) and second line lists space-separated integer `pivots`.
* **High-mode pair indexing (COLEX):** In every high-mode ordinary CAP (`mode == "high"`), each integer $p$ in `pivots` (length $N + D^2 - 1$, zero-based, unique) denotes the unordered pair $(i, j)$ with $0 \le i < j < N$ in **colexicographic order**:
  $$
  p = \frac{j(j - 1)}{2} + i \quad \Longleftrightarrow \quad \text{edges} = [(i, j) \text{ for } j \text{ in range}(N) \text{ for } i \text{ in range}(j)].
  $$
  **Warning:** Decoding `pivots` in lexicographic order is invalid and yields singular recovery matrices by isolating vertices $29$, $43$, and $20$ in `(7, 49, 3)`, `(8, 62, 4)`, and `(8, 64, 4)`, respectively.
* **Normal specification (`W_spec`, $c = 2$):** Integer `scale_bits` (default 60), integer `phi` (default 0, used only for odd $D$), and integer list `params` of length $2(\text{blocks} - 1)$ where $\text{blocks} = (D - s)/2$ ($s = 3$ if $D$ odd else $0$). Blocks $0, \ldots, \text{blocks} - 2$ use $(a_b, b_b) = (\text{params}[2b], \text{params}[2b+1]) / 2^{\text{scale\_bits}}$; the final block is reconstructed as $a_{\text{last}} = \sqrt{(D - s)/(2D) - \sum a_b^2}$, $b_{\text{last}} = -(\sum a_b b_b) / a_{\text{last}}$; every block takes $z_b = \sqrt{2/D - a_b^2 - b_b^2} > 0$.

### D.2 Symmetry-reduced CAPs (`certificates/cap_reduced/`)

All four reduced certificates use common coordinate denominator $2^{160}$, box radius $r = 2^{-100}$, and zero-based frozen indices `fixed`.

* **Graph-chart plane decoding (`5_23_2_c3.json`, `7_47_3_varw.json`):** Each plane is specified by a pivot list `piv` of length $k$ and $2k(D - k)$ consecutive integers from `coords`. Set $A[\text{piv}[j], j] = 1$ for $j = 0, \ldots, k - 1$ (preserving the recorded order of `piv`). Take the remaining $D - k$ rows in strictly ascending order `free = [i for i in range(D) if i not in piv]`, and fill $A[r, j]$ for `r in free`, `j in range(k)` in row-major order, consuming consecutive `(real, imag)` pairs divided by $2^{160}$. The projection is $P = A (A^* A)^{-1} A^*$.
* **`5_23_2_c3.json` (`D=5, N=23, k=2, mode="c3"`):**
  * `coords` has length 92; `fixed = [27, 89]`.
  * Frames `0..20` are consecutive orbit triples $(P_b, C P_b C^*, C^2 P_b C^{*2})$ from `pivots[b]` ($b = 0..6$), consuming `coords[0..83]` (12 integers per free plane).
  * Frames `21, 22` are the two $C$-fixed planes consuming `coords[84..91]` (4 integers each: two complex numbers $z_1, z_2$). For eigenspaces $\omega$ and $\omega^2$, take spectral projector columns `[0, 3]` (reversed to `[3, 0]` when `swap[f][j] == 1`) to form basis $B$, and form eigenline $B(1, z)^T$.
  * The 85 unordered pair orbits under $C$ are ordered by first-encounter lexicographic pair $(i, j)$ ($0 \le i < j < 23$); `omit` indexes 17 of these 85 orbits (51 pairs).
  * **Completion-row probe ordering (`rows`):** The 47 available rows of Theorem 6 are indexed `0..46` as:
    * `0..22`: vertex incidence rows $0..22$;
    * `23..46`: the 24 Hermitian basis probes `probes(5)[:-1]` generated in order `for i in range(5): for j in range(i + 1): for c in ([1, 1j] if i != j else [1])` with $E[i, j] = c, E[j, i] = \bar c$ (equivalently upper-triangular colex order interleaving real and imaginary parts, omitting the final diagonal `(4, 4)`).
    * **Warning:** Using a diagonal-first lexicographic probe layout with the recorded `rows` indices fails invertibility.
* **`7_47_3_varw.json` (`D=7, N=47, k=3, mode="varw"`):**
  * `coords` has length 1130; `fixed = [202, 389, 617, 713]`.
  * `coords[0..1127]` specify the 47 graph-chart planes (24 integers per plane) using `pivots[0..46]`.
  * `tan_half` is an integer divided by $2^{160}$ giving $h = \text{tan\_half} / 2^{160}$ for the equilateral scalar sector $\sqrt{2/7}\,((1 - h^2 + 2ih)/(1 + h^2))\,\omega^j$ ($j = 0, 1, 2$).
  * `coords[1128..1129]` divided by $2^{160}$ give the moving normal parameters $(x, y)$ of the first $2 \times 2$ block (indices `3, 4`); the second $2 \times 2$ block (indices `5, 6`) is reconstructed as $u = \sqrt{2/7 - x^2}$, $v = -xy/u$, with $z = \sqrt{2/7 - a^2 - b^2}$ in each block.
  * **Omitted pair indexing (LEX):** `omit` (length 95) indexes unordered pairs $(i, j)$ ($0 \le i < j < 47$) in **lexicographic order** `itertools.combinations(range(47), 2)`.
  * **Warning:** Decoding `omit` in colex order turns $(13, 19)$ into an isolated edge, making incidence rows 13 and 19 identical and dropping incidence rank from 47 to 46 (singular completion matrix).
  * Completion uses all 95 rows of Theorem 6 (`0..46` vertex incidences + `47..94` Hermitian probes `probes(7)[:-1]`).
* **`6_36_2_wh.json` and `8_64_3_wh.json` (`mode="wh"`):**
  * `coords` has length 6 (`D=6`) or 10 (`D=8`), denominator $2^{160}$, `fixed = []`.
  * `basis` gives three lists of zero-based column indices into spectral projectors $E_0, E_1, E_2$ of the order-3 Clifford unitary $C$ (eigenvalues $1, \omega, \omega^2$); each nonempty list of length $b$ consumes $2(b - 1)$ integers to form $(1, z_1, \ldots, z_{b-1})^T$.
  * Nonzero Weyl-Heisenberg displacement orbits under negation and the Clifford symplectic matrix $M$ are ordered by smallest lexicographic representative; the last orbit (`(2, 0)` for $D=6$, `(2, 7)` for $D=8$) is recovered by the exact displacement sum $Dk^2 - k$.
