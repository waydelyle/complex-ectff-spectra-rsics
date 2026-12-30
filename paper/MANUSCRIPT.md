# Complex Equichordal Tight Fusion Frames: Four Complete Existence Spectra, Two Previously Unresolved Non-Half-Rank r-SICs, Infinite Algebraic Families, and Higher-Rank Obstructions

**Author:** Wayde Lyle, Independent (Isle of Man), ORCID [0009-0002-3379-4540](https://orcid.org/0009-0002-3379-4540)

## Abstract

We determine the complete cardinality spectra of complex equichordal tight fusion frames (ECTFFs) of ranks $2,3,3,4$ in dimensions $5,6,7,8$, respectively. In the two odd dimensions precisely the penultimate cardinality ($N = D^2 - 1$) is missing above the lower threshold. Extending the known rank-one codimension-one obstruction over $\mathbb R, \mathbb C, \mathbb H$ (proved in stronger interval form by van den Berg, with the complex rank-one case also due to Fickus, Jasper, and Mixon, and the rank-one contraction identity due to Kobayashi), we show by the same contraction of the simplex frame operator that the codimension-one gap persists at every higher rank $2 \le k \le D - 2$ in every odd dimension $D \ge 5$ over $\mathbb R, \mathbb C, \mathbb H$. In the opposite direction, this contraction identity recovers omitted pair equations in computer-assisted existence proofs. We prove unconditional existence of two non-half-rank symmetric informationally complete configurations, $\operatorname{ECTFF}_{\mathbb C}(6, 36, 2)$ and $\operatorname{ECTFF}_{\mathbb C}(8, 64, 3)$, lying outside the admissible ranks covered by known SIC divisibility theory, by certifying small square systems of Weyl-Heisenberg orbit equations in 256-bit Arb arithmetic. We also present three unconditional infinite complex families ($\mathrm{F1}, \mathrm{F2}, \mathrm{F3}$) from labelled graphs and a construction from external difference families and mutually unbiased bases for $m \ge 2$ blocks. A finite deduplicated census contains **178 distinct certified triples** for which no earlier proof was found among the sources checked, including **117** strictly complex triples exceeding the real simplex bound, **61** triples at or below the real bound certifying complex existence (including four open real Grassmannian table cells where real tightness remains open), and **23** triples with explicit exact algebraic realizations.

## 1. Definitions and main results

Write $\operatorname{ECTFF}_{\mathbb F}(D,N,k)$ for $N\ge2$ rank-$k$ orthogonal projections on $\mathbb F^D$ with $1\le k<D$, satisfying
$$
\sum_{i=1}^N P_i=\frac{Nk}{D}I,\qquad
\langle P_i,P_j\rangle=\tau\quad(i\ne j),\qquad
\langle A,B\rangle=\operatorname{Re}\operatorname{tr}(AB)
$$
on the real space of self-adjoint matrices. The default field is $\mathbb C$. Taking the inner product of the sum with $P_j$ gives
$$
\tau=\frac{k(Nk-D)}{D(N-1)},\qquad
d_c^2=k-\tau=\frac{Nk(D-k)}{D(N-1)}.
$$
Here $d_c$ is chordal distance, with $d_c^2=\|P_i-P_j\|_F^2/2$. The positivity of $d_c^2$ gives distinct subspaces. Write $Q_i=P_i-(k/D)I$, $\beta=k(D-k)/D$, and $\alpha=N\beta/(N-1)$. Their Gram matrix is $\alpha(I-J/N)$ for the all-ones matrix $J$. Thus the $Q_i$ form a centered regular simplex of dimension $N-1$. The traceless ambient dimension gives $N\le D^2$ over $\mathbb C$ and $N\le D(D+1)/2$ over $\mathbb R$. We call a triple **strictly complex** when it exceeds this latter bound ($2N > D(D+1)$). At or below the real bound, a complex certificate establishes **complex existence** and leaves real existence undecided. Orthogonal complementation replaces $k$ by $D-k$.

**Theorem 1 (complete complex spectra).** The following conditions are necessary and sufficient for the existence of $\operatorname{ECTFF}_{\mathbb C}(D, N, k)$:
$$
\begin{aligned}
(5,N,2)&\quad 4\le N\le25,\quad N\ne24,\\
(6,N,3)&\quad 2\le N\le36,\\
(7,N,3)&\quad 4\le N\le49,\quad N\ne48,\\
(8,N,4)&\quad 2\le N\le64.
\end{aligned}
$$

The table assigns one proof to each feasible cardinality. Ranges are inclusive. Every assignment has an exact symbolic or a 256-bit Arb Krawczyk certificate in this repository (`certificates/`), including previously known entries. No existence proof here relies on the tightness of an unverified table entry or on an external repository.

| D | k | Feasible N | Excluded N | Small exact | Standard or high | Reduced |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 2 | 4..23, 25 | 2..3, 24 | 4 | 5..22, 25 | 23 |
| 6 | 3 | 2..36 | - | 2..4 | 5..36 | - |
| 7 | 3 | 4..47, 49 | 2..3, 48 | 4 | 5..46, 49 | 47 |
| 8 | 4 | 2..64 | - | 2..4 | 5..64 | - |

**Theorem 2 (two non-half-rank $r$-SICs).** There exist families of $D^2$ equichordal tight projections of rank $r=2$ in $\mathbb C^6$ and of rank $r=3$ in $\mathbb C^8$. Each is a Weyl-Heisenberg orbit of a projection fixed by an order-three Clifford unitary. The respective $(\tau,d_c^2)$ are $(22/35,48/35)$ and $(23/21,40/21)$. The two square systems have sizes $6\times6$ and $10\times10$, with 256-bit Arb Krawczyk contraction bounds $\kappa<9.77\cdot10^{-16}$ and $\kappa<1.29\cdot10^{-15}$.

The simplex Gram matrix and the nonzero scalar component imply that these projections span the full Hermitian space, giving informational completeness. For admissible ranks satisfying the divisibility relation $r(D-r)\mid D^2-1$, Appleby, Flammia, and Kopp (2025, 2026) developed the twisted-convolution theory of $r$-SICs and ghost configurations, Radchenko and Wheeler (2026, `arXiv:2609.21892`; and *Stark units for real quadratic fields and reciprocity laws*, October 2026) supplied the unconditional step for SIC existence via Stark units and reciprocity laws, and Ozols (October 2026, `marozols/SIC-existence`) formalized the resulting unconditional existence theorem for admissible ranks satisfying $n r(D-r) = D^2 - 1$ ($n \ge 5$) in Lean 4; half-rank $r$-SICs at $(6,36,3)$ and $(8,64,4)$ are covered by Ge (`QBD-002`). Both triples in Theorem 2 lie outside the admissible ranks covered by known SIC divisibility theory: $2 \cdot 4 = 8 \nmid 35$ and $3 \cdot 5 = 15 \nmid 63$. Both existence proofs here are unconditional.

Sections 2 and 3 give the exact constructions. Sections 4 and 5 prove the higher-rank obstruction and the certification criteria. Section 6 proves Theorems 1 and 2 by combining those criteria with the finite witnesses. Appendices A through D in [APPENDICES.md](APPENDICES.md) provide the compact sporadic generators, dyadic centers, full decoding schemas (including lex versus colex conventions and reduced coordinate layouts), and reproduction commands.

![Cardinality spectra by ambient dimension and rank](../figures/FIG_spectrum_frontier.png)

*Figure 1.* Each row runs from $N = 2$ to $D^2$. The vertical stroke marks the real simplex bound $D(D+1)/2$. Dark teal denotes the 178-triple finite census of Section 7. Light blue denotes previously known results and elementary constructions. Orange marks unresolved cardinalities, and dark gray marks proved impossibilities. The lower rows illustrate how existence at the upper bound $D^2$ can coexist with unresolved intermediate cardinalities.

## 2. Labelled graphs and algebraic families

Let $G$ be a finite abelian group of order $v$. Give the coordinates distinct labels $a_u\in G$ and put $U_\chi=\operatorname{diag}(\chi(a_u))$ for $\chi\in\widehat G$. For a rank-$k$ projection $P$, the orbit $P_\chi=U_\chi P U_\chi^*$ is tight precisely when $P_{uu}=k/D$, because character averaging annihilates every off-diagonal entry. Fourier expansion gives
$$
\operatorname{tr}(P_\chi P)=\sum_{b\in G}\chi(b) M_b,\qquad
M_b=\sum_{a_u-a_w=b}|P_{uw}|^2.
$$
At the identity this trace is $k$. By Fourier inversion, under tightness it is constant away from the identity precisely when $M_b=\beta/(v-1)$ for every $b\ne0$. This is the harmonic criterion of Fickus, Iverson, Jasper, and Mixon (FIJM, 2021/2023, Theorem 3.9(b)). We specialize it to sparse difference-labelled graphs.

**Theorem A (abelian difference labelling; corollary of FIJM Theorem 3.9(b)).** Let a simple $d$-regular graph on $D$ vertices ($d>0$) have distinct labels in $G$, where $v=Dd+1$. Suppose the ordered edges give each nonzero difference in $G$ exactly once. A rank-$k$ projection of diagonal $k/D$, zero off the diagonal on nonedges, and constant in modulus on edges generates an $\operatorname{ECTFF}_{\mathbb C}(D,v,k)$.

*Proof.* The squared norm of each row equals its diagonal entry. The common squared edge modulus is therefore $(k/D-k^2/D^2)/d=\beta/(v-1)$. Each nonzero Fourier coefficient receives precisely this contribution. In particular, a Hermitian weighted adjacency matrix $A$ with zero diagonal, unimodular edge weights, and $A^2=dI$ yields $P=(I+A/\sqrt d)/2$. This involution has trace zero, so its rank is $D/2$. $\square$

**Theorem B (bipartite border; extending the bordered-involution mechanism of Ge `QBD-003`).** Retain the weighted adjacency hypothesis of Theorem A and suppose $A$ has off-diagonal blocks $Y,Y^*$ on two equal parts and zero diagonal blocks. Then $\operatorname{ECTFF}_{\mathbb C}(D,v+1,D/2)$ exists.

*Credit.* The bordered-involution construction $B = t S + a A$ with a single diagonal sign border $S = \operatorname{diag}(I, -I)$ follows the mechanism of Ge (`QBD-003`, applied there to Singer-Paley data). Here it is applied to arbitrary bipartite difference-labelled weighted adjacency matrices.

*Proof.* Set $S=\operatorname{diag}(I,-I)$, $t=-1/v$, $a=\sqrt{(1-t^2)/d}$, and $B=tS+aA$. Since $SA=-AS$, $B$ is a traceless Hermitian involution. Its translates $B_\chi$ sum to $vtS=-S$. Also $\operatorname{tr}(SB_\chi)=Dt$, and for distinct characters
$$
\operatorname{tr}(B_\chi B_\psi)=Dt^2+a^2\sum_{b\ne0}(\chi\bar\psi)(b)=Dt^2-a^2=-D/v.
$$
Taking $(I+T)/2$ for $T=S$ and for all $T=B_\chi$ proves the assertion. $\square$

**Theorem 3 (three infinite complex families).** For every $\ell\ge1$ and every $d\ge1$, the following triples exist over $\mathbb C$:
$$
\begin{aligned}
\mathrm{F1}&\quad (2\ell,2\ell^2+1,\ell),\\
\mathrm{F2}&\quad (2\ell,2\ell^2+2,\ell),\\
\mathrm{F3}&\quad (2^d,d\,2^d+1,2^{d-1}),\qquad (2^d,d\,2^d+2,2^{d-1}).
\end{aligned}
$$

*Prior real instances and classical labellings.* Two isolated instances of the $\mathrm{F1}$ parameter family $(2\ell, 2\ell^2+1, \ell)$ are already known over $\mathbb R$: $\ell = 3$, giving $(6, 19, 3)$, is due to Bentley (`doi:10.5281/zenodo.25573035`), and $\ell = 11$, giving $(22, 243, 11)$, is due to Fadeev (`golay243` in `BIOSxDELIRIUM/records-and-proofs`, Lean-verified, together with a conditional real theorem for $(2k, 2k^2+1, k)$). Theorem 3 gives an unconditional complex construction for every $\ell \ge 1$. The underlying bipartite graph $\alpha$-labellings belong to the classical theory of Rosa (1967) and Kotzig (1981), and $\mathrm{F2}$ uses the Ge `QBD-003` border mechanism of Theorem B.

*Proof of F1 and F2.* Label the two sides of $K_{\ell,\ell}$ by $0,\ldots,\ell-1$ and $\ell,2\ell,\ldots,\ell^2$ modulo $2\ell^2+1$ (the classical bipartite $\alpha$-labelling of Rosa, 1967). For fixed $j$, the differences $j\ell-i$ cover $(j-1)\ell+1$ through $j\ell$ once, and their negatives complete the nonzero residues. Use $Y_{ab}=\exp(2\pi iab/\ell)$ with zero-based indices, so $YY^*=\ell I$. Apply Theorems A and B. $\square$

*Proof of F3.* We give an elementary induction for the cube $\alpha$-labelling theorem of Kotzig (1981). Write $n=2^{d-1}$, $q=dn$, and $t=(q+n)/2$. We maintain an injection $f:Q_d\to\{0,\ldots,q\}$ with all even vertices below all odd vertices and absolute edge differences $1,\ldots,q$, each once. Let $L$ be the greatest even-vertex label and $H$ the least odd-vertex label. Require $L<t$ and $q-H<t$. A distinguished coordinate flip $s$ has matching differences $(q-n)/2+1,\ldots,t$. The single edge labelled $0,1$ satisfies these conditions.

For the next cube use two layers. In layer zero leave the even labels unchanged and add $q+2n$ to the odd labels. In layer one give $(x,1)$ label $f(sx)+t$. The flip reverses parity, as does passage to the other layer, so the cut preserves orientation. Layer one lies in $[t,q+t]$, strictly between the two sets of layer-zero labels since $H>q-t$ and $2t=q+n$. The new extreme labels at the cut are $L+t$ and $H+t$. Now $n'=2n$, $q'=2q+2n$, and $t'=q+2n$. We have $L+t<2t<t'$ and $H+t>q=q'-t'$, closing the endpoint induction.

The two internal difference intervals are $1,\ldots,q$ and $q+2n+1,\ldots,2q+2n$. An old matching edge of difference $h$ produces vertical differences $h+t$ and $h+q+2n-t$. These fill $q+1,\ldots,q+n$ and $q+n+1,\ldots,q+2n$, exactly the new distinguished matching. Both orientations together cover all nonzero residues modulo $2q+1$.

Sign the flip of bit $b$ at $x$ by $(-1)^{\sum_{j<b}x_j}$. Each signed flip is symmetric and squares to $I$. Two different flips anticommute because only the lower flip changes the other sign. Their sum therefore squares to $dI$. Parity gives bipartiteness, so Theorems A and B both apply. $\square$

**Theorem 4 (external difference families and mutually unbiased bases).** Suppose $m \ge 2$ disjoint $\ell$-subsets of a finite abelian group form an $(N,m,\ell;1)$ external difference family, meaning each nonzero ordered difference across distinct blocks occurs exactly once. If $m$ mutually unbiased orthonormal bases exist in $\mathbb C^\ell$, then
$$
\operatorname{ECTFF}_{\mathbb C}(m\ell,m(m-1)\ell^2+1,\ell)
$$
exists and is strictly complex for $m\ge3$.

*Proof.* Concatenate the $m \ge 2$ bases into an $\ell \times m\ell$ matrix $M$. Since $MM^*=mI$, $P=M^*M/m$ is a rank-$\ell$ projection with diagonal $1/m$. Its off-diagonal entries vanish inside blocks and have squared modulus $1/(m^2\ell)$ across distinct blocks. Apply Theorem A to the complete multipartite graph of degree $(m-1)\ell > 0$. Twice the excess over the real simplex bound is $m\ell((m-2)\ell-1)+2>0$ for $m\ge3$. $\square$

For $(6,25,2)$ ($m=3,\ell=2$) use $\{0,1\},\{2,4\},\{12,20\}$ modulo $25$ and the coordinate basis together with $(1,\pm1)^T/\sqrt2$ and $(1,\pm i)^T/\sqrt2$. For $(12,97,4)$ ($m=3,\ell=4$) use $35^j\{1,3,44,57\}$ modulo $97$ ($j=0,1,2$), $H=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)^{\otimes 2}$, and $E=\operatorname{diag}(1,1,1,-1)$. The bases $I,H/2,EH/2$ are mutually unbiased because every entry of $H^TEH$ is $\pm2$. The generator is **rational**, although the full orbit cannot be real since $97 > 78$. The theorem assumes existence of the external difference family and does not by itself establish an infinite supply of them.

## 3. Exact catalogue

The table lists all 23 algebraic triples in the finite census. Each stem identifies a JSON witness in `certificates/exact/` (append `.json`). The H rows give the cyclic frequencies in matrix order modulo $N$, one list per witness. The last column indicates whether an interval CAP certificate also exists. Extra witnesses establish neither new triples nor inequivalence. The archive additionally contains two control exact witnesses, `(4, 10, 2)` (`F2_4_10_2.json`) and `(8, 25, 4)` (`F3_8_25_4.json`), plus 8 small exact witnesses for the low-cardinality entries of Theorem 1, making 36 exact symbolic certificate files in total.

| Triple | Certificate stem | Cyclic frequencies for H | Also interval |
| --- | --- | --- | --- |
| (5,13,2) | `D_5_13_2` | - | yes |
| (6,16,2) | `G_6_16_2` | - | yes |
| (6,18,3) | `H_6_18_3` | 0,1,2,3,7,12 | yes |
| (6,19,2) | `H_6_19_2`<br>`H_6_19_2b` | 0,1,2,4,7,12<br>0,1,3,12,14,15 | yes |
| (6,20,3) | `F2_6_20_3` | - | yes |
| (6,21,3) | `H_6_21_3` | 0,1,2,5,9,16 | yes |
| (6,25,2) | `H_6_25_2` | 0,1,2,4,12,20 | yes |
| (6,25,3) | `H_6_25_3` | 0,1,2,4,12,20 | yes |
| (6,26,3) | `B_6_26_3` | - | yes |
| (6,32,3) | `B_6_32_3` | - | yes |
| (7,29,3) | `H_7_29_3` | 0,1,2,3,7,11,15 | yes |
| (7,31,3) | `H_7_31_3` | 0,1,2,5,9,20,26 | yes |
| (8,33,4) | `F1_8_33_4` | - | yes |
| (8,34,4) | `F2_8_34_4` | - | yes |
| (8,41,4) | `H_8_41_4_0`<br>`H_8_41_4_1`<br>`H_8_41_4_2` | 0,1,3,7,8,27,31,32<br>0,1,2,4,7,14,25,33<br>0,1,2,5,12,15,20,37 | yes |
| (10,51,5) | `F1_10_51_5` | - | no |
| (12,73,6) | `F1_12_73_6` | - | no |
| (12,97,4) | `H_12_97_4` | 1,3,44,57,35,8,85,55,61,86,65,82 | no |
| (14,99,7) | `F1_14_99_7` | - | no |
| (16,65,8) | `F3_16_65_8` | - | no |
| (16,129,8) | `F1_16_129_8` | - | no |
| (18,163,9) | `F1_18_163_9` | - | no |
| (20,201,10) | `F1_20_201_10` | - | no |

### 3.1 Two ranks on the same labels and two bordered orbits

For $(6,25,3)$ use the labels of $(6,25,2)$ and $P=I/2+W/4$ with
$$
W=\begin{pmatrix}
0&0&1&1&1&1\\0&0&1&1&-1&-1\\
1&1&0&0&1&-1\\1&1&0&0&-1&1\\
1&-1&1&-1&0&0\\1&-1&-1&1&0&0
\end{pmatrix}.
$$
This rational generator works because $W^2=4I$ and precisely the same cross differences support its off-diagonal entries.

For both borders let $v=N-1$ and take $\operatorname{diag}(I_3,0_3)$ together with the translates of $(I+B)/2$ modulo $v$, where
$$
vB=\begin{pmatrix}-I+X&Y\\Y^*&I+Z\end{pmatrix}.
$$

* For $(6,32,3)$ take labels $(0,1,4,6,13,21)$, $a=8\sqrt3$, $y=1-a+i\sqrt{2a-1}$, $X=a(J-I)$, $Z=-X$, and $Y=a I+y(J-I)$. This gives $N=q^2+q+2$ at $q=5\equiv1\pmod4$; the full congruence class remains open.
* For $(6,26,3)$ take labels $(0,2,12,1,4,20)$, $a=2\sqrt{39}$, $w=1+i\sqrt{155}$, and $z=(-77+i\sqrt{155})/\sqrt{39}$. Set
$$
X=\begin{pmatrix}0&a&w\\a&0&a\\\bar w&a&0\end{pmatrix},\quad
Y=\begin{pmatrix}0&z&a\\a&0&w\\w&a&0\end{pmatrix},\quad
Z=-\begin{pmatrix}0&a&a\\a&0&\bar w\\a&w&0\end{pmatrix}.
$$

In both cases multiplication gives $XY+YZ=0$ and $X^2-2X+YY^*=Z^2+2Z+Y^*Y=(v^2-1)I$, so $B^2=I$. The nonzero off-diagonal entries of $vB$ have modulus $a$ and give each nonzero difference once. For $v=31$ all ordered pairs contribute, whereas for $v=25$ the matching across corresponding positions is absent. The sum of translates of $B$ is $-S$ as in Theorem B, and the overlap of distinct translated involutions is $(6-a^2)/v^2=-6/v$, matching the overlap with $S$.

### 3.2 A radical formula in dimension five

For $(5,13,2)$ the two cyclic orbits are also dihedral orbits under the reflection exchanging opposite frequencies. Write $U(g)=\operatorname{diag}(\exp(\pi i g f/3))_{f=1,-1,2,-2,0}$. Use the following recipe twice, with $s=\sqrt{65}$ and $s=-\sqrt{65}$ (primes denote the second set):
$$
\begin{aligned}
h&=\sqrt{234+8s},&p&=(26+s)/60,&r&=-h/60,\\
q&=7/20,&t&=(-13+s+h)/60,&u&=(13-s)/30,\\
a&=\sqrt{(p+r)u/2},&b&=\sqrt{(q+t)u/2},&m&=ab/u,\\
L&=\sqrt{(p-r)(q-t)}/2,&
c&=\frac{13/120-a^2-m^2-L^2}{2mL},&
v&=m+L(c+i\sqrt{1-c^2}).
\end{aligned}
$$
Let $w=2m-v$ and form
$$
A=\begin{pmatrix}
p&r&v&w&a\\r&p&w&v&a\\
\bar v&\bar w&q&t&b\\\bar w&\bar v&t&q&b\\
a&a&b&b&u
\end{pmatrix}.
$$
On the symmetric sector of the two swaps this is the outer product of $(\sqrt{p+r},\sqrt{q+t},\sqrt u)$ with itself. On the antisymmetric sector it has diagonal $p-r,q-t$ and off-diagonal $2(v-m)$. Both blocks have trace one and rank one. Within the cyclic orbit, Fourier masses at differences $1,2,3$ are $2(|v|^2+a^2)$, $r^2+t^2+2b^2$, and $4|w|^2$. Substitution gives $13/60$ for each and symmetry supplies the negatives, so distinct translates have overlap $7/10$.

Define
$$
e=\frac{tt'-rr'}{2bb'},\quad y=e+i\sqrt{1-e^2},\quad
T=aa'+v\overline{v'}y,\quad x=iT/|T|,\quad V=\operatorname{diag}(x,x,y,y,1).
$$
All denominators are nonzero (direct interval evaluation using $8.06225<\sqrt{65}<8.06226$ gives $0.22<c<0.23$, $0.38<c'<0.39$, $-0.77<e<-0.76$, and $\operatorname{Im}T>0.06$).

Take the coordinate plane on the third and fourth axes, the six translates of $A$ by $U(g)$, and those of $VA'V^*$ by $U(g-1/2)$ for $g=0,\ldots,5$. Diagonal sums give tightness and $2q=7/10$ gives the overlap with the fixed plane. In the cross-orbit Fourier sum the constant term is $2pp'+2q^2+uu'=7/10$, the terms at differences $1,2$ are $2\operatorname{Re}(\bar xT)=0$ and $rr'-tt'+2bb'\operatorname{Re} y=0$, and the symmetric contributions at $\pm3$ cancel at the half-step. This proves the formula independently of the expanded radical file.

### 3.3 Remaining generators

Appendix A in [APPENDICES.md](APPENDICES.md) supplies the upper entries for the remaining sporadic generators. For `G_6_16_2` the labels in $\mathbb Z_4^2$ are $(0,0),(0,1),(0,2),(1,0),(2,1),(3,2)$. For `H_6_19_2b` the labels are $\{0,1,3,12,14,15\}$ and the first row has an off-diagonal zero. The $(7,29,3)$ entries lie in $\mathbb Q(\sqrt2,\sqrt3,i)$, and `H_8_41_4_0` uses $\mathbb Q(\sqrt5,\sqrt7,i)$. For $(7,31,3)$ adjoin $\sqrt2,\sqrt5,\sqrt7,\sqrt{199},i$ to the field generated by the root near $-46.221372583945666$ of
$$
h^6-2h^5-6319h^4+73880h^3+10236440h^2-144078400h-2564769200.
$$
The exact Galois group has order $720$ ($S_6$), so the root is not expressible by radicals.

## 4. Contraction and higher-rank odd-dimensional obstructions

The rank-one ($k = 1$ or $k = D - 1$) case of the codimension-one nonexistence theorem below is already known over $\mathbb R$, $\mathbb C$, and $\mathbb H$: van den Berg (2026, `doi:10.5281/zenodo.24910517`, proving two conjectures of Cohn, Kumar, and Minton including Conjecture 4.13 on 14 points in $\mathbb H\mathbb P^2$) excludes the entire interval $n - D + 2 \le N < n$ at rank one over $\mathbb R, \mathbb C, \mathbb H$ (including even $D$) and over $\mathbb O$ for $D = 3$; Fickus, Jasper, and Mixon (2026, `arXiv:2605.28738`) independently proved no complex ETF exists with $D^2 - D + 1 < N < D^2$; and Kobayashi (2026, `yudaikobayashi/endpoint-tight-simplices-flat`, Theorem B, Step 2) proved the rank-one version of the boxed contraction identity below by the same contraction argument. Dimension $D = 3$ is wholly covered at rank one by orthogonal complementation. The contribution of Theorem 5 is the extension to higher ranks $2 \le k \le D - 2$ in odd dimensions $D \ge 5$ over $\mathbb R, \mathbb C, \mathbb H$.

**Theorem 5 (higher-rank odd-dimensional codimension-one obstruction).** Let $D \ge 5$ be odd and let $2 \le k \le D - 2$. Over $\mathbb F \in \{\mathbb R, \mathbb C, \mathbb H\}$, there is no $\operatorname{ECTFF}_{\mathbb F}(D, n - 1, k)$, where $n = D(D+1)/2, D^2, 2D^2 - D$ over $\mathbb R, \mathbb C, \mathbb H$, respectively. Combined with the known rank-one results ($k = 1$ or $k = D - 1$, including $D = 3$) of van den Berg (2026), Fickus, Jasper, and Mixon (2026), and Kobayashi (2026), no $\operatorname{ECTFF}_{\mathbb F}(D, n - 1, k)$ exists for any odd $D \ge 3$ and any $1 \le k \le D - 1$.

*Proof.* Let $\mathcal V$ be the real Hilbert space of self-adjoint matrices on $\mathbb F^D$. With real scalar dimension $f=1,2,4$ one has $n=D+fD(D-1)/2$. For any orthonormal basis $E_a$ of $\mathcal V$,
$$
\sum_a E_a^2=(n/D)I.
$$
Indeed a real orthogonal change cancels the two basis indices by orthogonality without reversing products. The diagonal matrix units contribute $I$. For $i<j$ and each real orthonormal scalar unit $u$, the element $(uE_{ij}+\bar u E_{ji})/\sqrt2$ contributes $(E_{ii}+E_{jj})/2$.

For the quaternionic normalization, embed each entry by
$$
\rho(z+w\mathbf j)=\begin{pmatrix}z&w\\-\bar w&\bar z\end{pmatrix}.
$$
Since $\mathbf jz=\bar z\mathbf j$ and $\mathbf j^2=-1$, block multiplication and adjoints agree with quaternionic multiplication and conjugate transpose. The complex trace of $\rho(A)$ is twice the real quaternionic trace, so the inner product is $\tfrac12\operatorname{tr}(\rho(A)\rho(B))$. The scalar units map to $I_2$, $\operatorname{diag}(i,-i)$, $J_0=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$, and $\left(\begin{smallmatrix}0&i\\i&0\end{smallmatrix}\right)$, yielding the orthonormal basis above with square sum $(2D-1)I_{2D}$.

For $U=\operatorname{span}_{\mathbb R}\{Q_i\}$, the Gram calculation in Section 1 gives $\Pi_U=\alpha^{-1}\sum_i Q_i\otimes Q_i$, identifying the second factor with a functional via the inner product. Contract real tensors by $A\otimes B\mapsto(AB+BA)/2$. Idempotence implies
$$
Q_i^2=(1-2k/D)Q_i+(\beta/D)I.
$$
Since $\sum_i Q_i=0$, the contraction of $\Pi_U$ is $(N-1)I/D$. Subtracting this and the contribution $I/D$ of the scalar unit vector from the full basis sum gives, for any orthonormal basis $W_1,\ldots,W_c$ of $(U+\mathbb RI)^\perp$, the general-rank contraction identity
$$
\boxed{\ \sum_{a=1}^c W_a^2=(c/D)I,\qquad c=n-N.\ }
$$
(At rank one this identity is due to Kobayashi, 2026, Theorem B, Step 2, by the same contraction argument; here it holds for every proper rank $1 \le k \le D - 1$ because the $(1 - 2k/D)Q_i$ term sums to zero.)

For $c=1$, $W^2=I/D$ and $\operatorname{tr}W=0$. The eigenvalues $\pm1/\sqrt D$ have equal multiplicities, forcing even $D$ over $\mathbb R$ and $\mathbb C$. In the quaternionic embedding the two complex multiplicities are each $D$. Every embedded matrix commutes with the antiunitary operator $(I_D\otimes J_0)$ followed by entrywise conjugation. Its square is $-I$, so a unit eigenvector of the Hermitian image and its antiunitary partner are orthogonal in the same eigenspace, and their orthogonal complement is invariant. Iterating forces even complex multiplicity in each eigenspace, again forcing even $D$. $\square$

For even $D$ at codimension one, $\sqrt D W$ is a balanced reflection whose orthogonality to every $P_i$ implies trace $k/2$ on each half.

**Proposition 5' (codimension-two Clifford normal form).** Over $\mathbb C$, a normal pair $(W_1, W_2)$ at $c=2$ satisfying $\sum_{a=1}^2 W_a^2 = (2/D)I$ splits unitarily into blocks of size at most two. The scalar blocks are points of radius $\sqrt{2/D}$ in the plane summing to zero. In odd dimension their number is odd and at least three; if exactly three occur they form an equilateral triangle.

*Remark.* At rank one ($k = 1$ or $D - 1$) this structural restriction is vacuous for $D \ge 4$ because van den Berg (2026) already rules out $N = D^2 - 2$; its active content is for higher ranks $2 \le k \le D - 2$ (used directly in the codimension-two computer-assisted proofs of Section 6).

*Proof.* Each square commutes with both generators because $W_1^2 + W_2^2 = (2/D)I$. On an irreducible reducing block both squares are scalar, as is the anticommutator since it also commutes with both generators. For a $W_1$ eigenvector $v$, $\operatorname{span}(v, W_2 v)$ is invariant by these relations and reducing by self-adjointness, so it has dimension at most two and fills the block. In dimension two neither generator can be scalar by irreducibility, so each has opposite eigenvalues. Only scalar blocks contribute to either trace; a single point cannot sum to zero, and three equal-length vectors summing to zero have equal pairwise angles. $\square$

## 5. Recovering equations and limits of certification

**Theorem 6 (omitted-pair recovery).** Let $c=D^2-N\in\{0,1,2\}$, with $D$ even for $c=1$, and fix any proper rank $1 \le k \le D - 1$. Let $W_a$ be $c$ orthonormal traceless Hermitian matrices satisfying $\sum_a W_a^2=(c/D)I$. Suppose rank-$k$ projections $P_1, \ldots, P_N$ are tight, orthogonal to these normals for the first $N-1$ indices, and satisfy $\operatorname{tr}(P_i P_j) = \tau$ outside a set $Z$ of unordered pairs. Define
$$
G_{ij}=\operatorname{tr}(Q_iQ_j),\quad K=G+\alpha J/N,\quad
U_j=\sum_l (K^{-1})_{lj}Q_l.
$$
Assume $K$ is invertible. For each $\{i,j\}\in Z$, set $M_{ij} = Q_i U_j + Q_j U_i$ and let $M_{ij,H} = (M_{ij} + M_{ij}^*)/2$ be its Hermitian part. Form a column consisting of the incidence vector $e_i+e_j$ followed by
$$
\operatorname{Re}\operatorname{tr}(M_{ij} E) = \operatorname{tr}(M_{ij,H} E)
$$
for each Hermitian basis probe $E$ except the last diagonal unit. If the column matrix $L$ has full column rank, every omitted overlap equals $\tau$. In particular $N+D^2-1$ omissions can be tested by a square inverse. If errors are known to agree within classes, the same conclusion holds for the matrix obtained by summing columns within each class, provided that summed matrix has full column rank.

*Proof.* Tightness supplies the last normal equations. The $Q_i$ belong to the orthogonal complement $\mathcal U$ of the normals and $I$, of dimension $N-1$. Set $H=K-\alpha I$. Its diagonal is zero, its off-diagonal entries are $\operatorname{tr}(P_iP_j)-\tau$, and $H\mathbf1=0$ since $G\mathbf1=0$. Invertibility of $K$ gives $\operatorname{rank}G=N-1$ by restriction to $\mathbf1^\perp$, so the $Q_i$ span $\mathcal U$. Their Gram pseudoinverse is $K^{-1}-J/(\alpha N)$, giving $\Pi_{\mathcal U}=\sum_{ij}(K^{-1})_{ij}Q_i\otimes Q_j$ since the $J$ term vanishes.

By the normal identity and Section 4, contraction gives
$$
\sum_{ij}(K^{-1})_{ij}Q_iQ_j=\frac{N-1}{D}I.
$$
Symmetry of $K^{-1}$ combines the two orders of multiplication. On the other hand $\sum_i Q_i^2=N\beta I/D$ holds at every tight family of projections, regardless of rank. Subtracting $\alpha$ times the preceding equation and using $I-\alpha K^{-1}=HK^{-1}$ yields
$$
0=\sum_{ij} H_{ij}Q_iU_j=\sum_{\{i,j\}\in Z} H_{ij}(Q_iU_j+Q_jU_i) = \sum_{\{i,j\}\in Z} H_{ij} M_{ij}.
$$
Individual pair terms $M_{ij} = Q_i U_j + Q_j U_i$ need not be Hermitian, but because $H$ is real symmetric and the left-hand side is zero, taking the Hermitian part gives
$$
0 = \sum_{\{i,j\}\in Z} H_{ij} M_{ij,H}, \qquad M_{ij,H} = \frac{M_{ij} + M_{ij}^*}{2}.
$$
For any Hermitian basis probe $E$, $\operatorname{Re}\operatorname{tr}(M_{ij} E) = \operatorname{tr}(M_{ij,H} E)$. Together with the incidence equations $H\mathbf 1 = 0$, this yields exactly the homogeneous linear system tested by $L$. Since $\operatorname{tr}(Q_i U_j) = (G K^{-1})_{ij} = \delta_{ij} - 1/N$, the scalar trace of each pair column is $-2/N$, so the dropped last diagonal probe is redundant modulo incidence. Full column rank forces $H_{ij} = 0$ for every $\{i,j\} \in Z$. Grouping equal unknowns sums the corresponding columns. $\square$

**Theorem 7 (restrictions on constructions and certification).** The following four assertions separate genuine nonexistence from failure of a specific representation or choice of equations.

**(i) Equal-modulus border.** An ECTFF consisting of one fixed coordinate projection and an orbit under diagonal characters, with constant modulus on all off-diagonal entries of the generator, must have $D=2k$.

*Proof.* For common squared modulus $b$, every diagonal entry satisfies $p^2-p+(D-1)b=0$. Tightness gives the two distinct roots $p_1=(Nk/D-1)/(N-1)$ on the fixed support and $p_2=(Nk/D)/(N-1)$ outside. They sum to one; substituting into $kp_1+(D-k)p_2=k$ gives $(D-2k)p_2=0$ with $p_2>0$. $\square$

**(ii) Planar abelian orbit (related to Ge `QBD-004`).** A single ordinary abelian harmonic orbit at $N=D^2-D+1$ requires an equiangular tight frame $\operatorname{ETF}(k,D)$ of $D$ vectors in $\mathbb C^k$.

*Proof.* Simultaneous diagonalization yields characters. Each of the $D(D-1)$ nonzero differences must receive positive Fourier mass, and there are exactly $D(D-1)$ ordered off-diagonal entries. Thus no labels repeat, each difference occurs once, and all off-diagonal moduli coincide. Tightness fixes the diagonal; factoring $(D/k)P$ as a Gram matrix gives the unit-norm $\operatorname{ETF}(k,D)$, and complementation gives $\operatorname{ETF}(D-k,D)$. For ranks at least two, the line simplex bound gives $D\le k^2$ and $D\le(D-k)^2$, excluding $(5,21,2),(6,31,2),(8,57,2)$ in this representation. For $(8,57,3)$, eight lines in $\mathbb C^3$ are ruled out by the rank-one case of Theorem 5. These exclusions apply only to this harmonic representation. $\square$

**(iii) Naimark obstruction (extending Vos's real $(7,5,2)$ reduction to $\mathbb C$).** Tightness requires $Nk\ge D$ and, if $Nk>D$, also $Nk-D\ge k$. Moreover $(7,5,2)$ is impossible over $\mathbb C$ (following the Naimark-complement reduction used over $\mathbb R$ by Vos, `doi:10.5281/zenodo.21640498`).

*Proof.* Write $P_i=X_iX_i^*$ with isometries $X_i$. Concatenating and scaling by $\sqrt{D/(Nk)}$ yields orthonormal rows; completing to a unitary and rescaling the remaining rows by $\sqrt{Nk/(Nk-D)}$ when $Nk > D$ yields isometries into dimension $Nk-D$ whose cross Gram blocks are scaled by $-D/(Nk-D)$, preserving tightness and equal overlaps. Applying Naimark complementation, orthogonal complementation, and Naimark complementation again gives
$$
(7,5,2)\ \Longrightarrow\ (3,5,2)\ \Longrightarrow\ (3,5,1)\ \Longrightarrow\ (2,5,1),
$$
which contradicts $5 \le 2^2$. $\square$

**(iv) Orbit dimension barrier.** An unrestricted full-row-rank certificate of the type in Section 6.1 requires $g-m-o\ge0$, where $g=2Nk(D-k)$ is the real dimension of the product of Grassmannians. In the standard equations $m=D^2-1+N(N-3)/2$ and $o=D^2-1$. In the high-cardinality system with fixed normals, replace $m$ by $m+(N-1)c-(D^2-1)$ and use $o=D^2-1$ ($c=0$), $D^2/2-1$ ($c=1$), and $D/2-1$ or $(D+1)/2$ ($c=2$, even or odd $D$).

*Proof.* Isometry constraints and independent changes of basis each remove $Nk^2$ dimensions from $2NDk$. Full row rank forces surjectivity of the traceless tightness differential; any common nonscalar Hermitian commutant would annihilate every tangent variation $[A_i, P_i]$ under trace pairing. Thus the joint projective unitary orbit has dimension $D^2-1$ (restricted to the commutant of the normals in high mode, using Proposition 5' for $c = 2$). Rank-nullity gives the claim. $\square$

For $(5,23,2)$ the two slacks are $-2,-1$ and for $(7,47,3)$ both are $-2$. All available fixed systems have negative slack for $(6,N,2)$ at $31\le N\le36$, $(7,N,2)$ at $38\le N\le49$, $(8,N,2)$ at $46\le N\le64$, and $(8,N,3)$ at $59\le N\le64$. Only these choices of fixed equations are ruled out; Section 6.2 proves exact existence even at negative slack.

## 6. Computer-assisted proofs

### 6.1 Contraction on a transverse slice (ordinary CAPs)

Let $F$ have $m$ real components, let $x$ be a dyadic center, and let $R$ map $\mathbb R^m$ into its coordinate space. Enclose $x+R[-r,r]^m$ in a box $\mathcal B$. For a square preconditioner $Y$ and an interval enclosure $J(\mathcal B)$ of the derivative, we verify
$$
\eta=\|YF(x)\|_\infty,\qquad
\kappa=\|I-YJ(\mathcal B)R\|_\infty<1/2,\qquad
\eta+\kappa r<r
$$
using rigorous outward bounds in 256-bit Arb ball arithmetic. By Banach's contraction mapping theorem, $y\mapsto y-YF(x+Ry)$ has a unique fixed point in $[-r,r]^m$, and invertibility of $YJ(x)R$ implies invertibility of $Y$, giving a true zero of $F$. Floating-point linear algebra only proposes exact dyadic matrices $R$ or $Y$; all acceptance inequalities are certified strictly in 256-bit Arb.

For ordinary standard and high systems (`certificates/cap_ordinary/`), the variables are the real and imaginary parts of $X_i \in \mathbb C^{D \times k}$ in frame, row, column order (divided by $2^{\text{scale\_bits}}$, with `scale_bits = 60` for legacy `.txt` files). The equations test $X_i^* X_i = I$, tightness except the last diagonal (forced by trace), retained overlaps, and any normal conditions of Theorem 6. We take $Y = I$, an approximate right inverse $R$, and $r = \max(4\eta, 2^{-200})$ rounded upward.

**Pair indexing convention (critical for independent reproduction).** In all high-mode ordinary CAP certificates (`mode = "high"`), each pivot index $p \in [0, \binom{N}{2} - 1]$ denotes the unordered pair $(i, j)$ with zero-based $0 \le i < j < N$ in **colexicographic (colex) order**:
$$
p = \frac{j(j - 1)}{2} + i, \qquad \text{i.e., } [(i, j) \text{ for } j \text{ in range}(N) \text{ for } i \text{ in range}(j)].
$$
By contrast, the symmetry-reduced variable-$W$ certificate `7_47_3_varw.json` in Section 6.2 indexes `omit` in **lexicographic (lex) order**: `[(i, j) for i in range(N) for j in range(i + 1, N)]`. Swapping these two conventions causes singular recovery matrices: decoding high-mode ordinary CAPs in lex order isolates vertices $29$, $43$, and $20$ in $(7, 49, 3)$, $(8, 62, 4)$, and $(8, 64, 4)$, respectively, while decoding `7_47_3_varw.json` in colex order puts $(13, 19)$ into an isolated edge and drops incidence rank from $47$ to $46$. Full decoding specifications appear in Appendix D of [APPENDICES.md](APPENDICES.md) and in [certificates/README.md](../certificates/README.md).

In standard mode the omitted pairs form the star at vertex $N - 1$ plus the edge $(0, 1)$, whose unsigned incidence determinant has absolute value $2$. In high mode, 256-bit Arb interval inverses certify both $K$ and $L$ of Theorem 6 across the entire box $\mathcal B$. With $c = 2$ normals, each nonscalar $2 \times 2$ block has the form
$$
W_1=\operatorname{diag}(a,-a),\qquad W_2=\begin{pmatrix}b&z\\z&-b\end{pmatrix},\quad
a^2+b^2+z^2=2/D.
$$
With $s=0$ (even $D$) or $s=3$ (odd $D$, equilateral triangle), the final block is reconstructed deterministically via $a_{\text{last}} = \sqrt{(D - s)/(2D) - \sum a^2}$, $b_{\text{last}} = -(\sum ab)/a_{\text{last}}$, and $z = \sqrt{2/D - a^2 - b^2}$.

### 6.2 Reduced systems

For the four symmetry-reduced systems (`certificates/cap_reduced/`), we use graph charts $P=A(A^*A)^{-1}A^*$ with a fixed identity minor on the recorded `pivots` rows (remaining rows in ascending index order, row-major over columns, consuming consecutive `(real, imag)` pairs divided by $2^{160}$), or eigenlines $A=B(1,z_1,\ldots)^T$ in an independent spectral basis $B$. Thus projection and rank are exact identities. For $V=A(A^*A)^{-1}$,
$$
dP=(I-P)dA\,V^*+V\,dA^*(I-P),\qquad
d\operatorname{tr}(TP)=2\operatorname{Re}\operatorname{tr}(((I-P)TV)^*dA).
$$
All centers have denominator $2^{160}$, frozen coordinates (`fixed`, zero-based) are held fixed, $r=2^{-100}$, and $Y$ is a dyadic proposal approximating the restricted Jacobian inverse. All Gram inverses are enclosed throughout the box. Outward 256-bit Arb bounds:

| Triple | Overlap | Squared distance | Order | Correction below | Contraction below | Pairs |
| --- | --- | --- | --- | --- | --- | --- |
| (5,23,2) | 41/55 | 69/55 | 90 | 3.40e-49 | 2.54e-13 | 253 |
| (6,36,2) | 22/35 | 48/35 | 6 | 3.13e-49 | 9.77e-16 | 630 |
| (7,47,3) | 201/161 | 282/161 | 1126 | 3.43e-49 | 1.70e-10 | 1081 |
| (8,64,3) | 23/21 | 40/21 | 10 | 2.74e-49 | 1.29e-15 | 2016 |

In addition to contraction, the full family is expanded on the box; all projection, trace, sum, and pair residuals contain zero with modulus below $10^{-22}$. Exact completion follows algebraically:

**The case $(5,23,2)$.** Let $C$ cycle coordinates $0,1,2$ forward and rotate $(3,4)$ by $-120^\circ$, with eigenspace dimensions $1,2,2$ at $1,\omega,\omega^2$ ($\omega = \exp(2\pi i/3)$). Seven free planes generate consecutive triples of translates $(P_b, C P_b C^*, C^2 P_b C^{*2})$ ($0 \le b \le 6$, frames $0..20$), followed by two $C$-fixed planes ($21, 22$), each the sum of eigenlines from the $\omega$ and $\omega^2$ eigenspaces using spectral projector columns $[0, 3]$ (reversed to $[3, 0]$ when `swap` is $1$). Coordinates $0..83$ specify the seven free planes (12 reals each) and $84..91$ specify the two fixed planes (4 reals each), with zero-based indices `fixed = [27, 89]` held constant. The sum commutes with $C$, so eight Hermitian tests on the two larger blocks and the total trace suffice for tightness. With $W_1 + i W_2 = \sqrt{2/5}\operatorname{diag}(1, \omega, \omega^2)$ on indices $0..2$ and $a = z = 1/\sqrt{5}, b = 0$ on $(3, 4)$, conjugation by $C$ multiplies $W_1 + i W_2$ by $\omega^2$, so two normal tests per free representative suffice and fixed planes have zero normal trace automatically. The $85$ pair orbits (ordered by first-encounter lexicographic representative) comprise $84$ orbits of length $3$ and $1$ fixed orbit; retaining $68$ gives $8 + 14 + 68 = 90$ equations. Summing columns of Theorem 6 over the $17$ omitted orbits ($51$ pairs) and selecting the recorded `rows` from the $47$ completion equations (ordered as vertex incidences $0..22$, followed by the $24$ Hermitian probes `probes(5)[:-1]` in lower-triangular row-major / upper-triangular colex order omitting `(4,4)`, detailed in Appendix D) certifies invertibility of $K$ (order $23$) and $L$ (order $17$).

**The case $(7,47,3)$.** Use $47$ graph-chart planes ($24$ reals each, indices $0..1127$) and two moving real normal parameters $(x, y)$ at indices $1128, 1129$, with zero-based `fixed = [202, 389, 617, 713]`. Put $s = 2/7$ and $h = \text{tan\_half} / 2^{160}$, taking the three scalar entries of $W_1 + i W_2$ to be
$$
\sqrt{s}\,\frac{1-h^2+2ih}{1+h^2}\omega^j,\qquad j=0,1,2.
$$
For the last two $2\times 2$ blocks use $(a,b) = (x, y)$ and $(u, v)$ with $u = \sqrt{s - x^2}$, $v = -xy/u$, and $z = \sqrt{s - a^2 - b^2}$ in each block. Interval evaluation proves strict positivity of all radicands across the box, with derivatives $du = -x\,dx/u$, $dv = -ys\,dx/u^3 - x\,dy/u$, and $dz = -(a\,da + b\,db)/z$. There are $48 + 92 + 986 = 1126$ equations from tightness, normals, and retained pairs. The $95$ omitted pairs (`omit`, indexed in **lexicographic** order over $0 \le i < j < 47$) are recovered by Theorem 6 via certified interval inverses of orders $47$ and $95$.

### 6.3 Proof of Theorem 2

Index coordinates modulo $D$, put $Xe_j=e_{j+1}$, $Ze_j=\exp(2\pi ij/D)e_j$, $D_{p,q}=X^pZ^q$, $w=\exp(\pi i/D)$, and $\zeta=\exp(2\pi i/(4D))$. Define $A=w^rX^aZ^b$ and $B=w^sX^cZ^e$:

* For $D=6$: $(a,b,r)=(1,5,-1)$, $(c,e,s)=(3,4,-6)$, and $t=-3$.
* For $D=8$: $(a,b,r)=(1,3,-7)$, $(c,e,s)=(7,6,4)$, and $t=-14$.

In both cases $ae-bc\equiv1\bmod D$ and $r+ab(D-1),s+ce(D-1)$ are even, so $BA=w^2AB$ and $A^D=B^D=I$. On the $c$-step cycle through zero of length $m=D/\gcd(c,D)$, set $v_0=1/\sqrt m$ and $v_{j+c}=w^{s+2ej}v_j$ (zero elsewhere). The accumulated phase exponent is divisible by $2D$, so $Bv=v$. The columns $A^jv$ have distinct $B$-eigenvalues $w^{2j}$ and form a unitary $C_0$ conjugating $X,Z$ to $A,B$. Exact cyclotomic polynomial arithmetic modulo $\Phi_{4D}$ verifies $C_0^3=\zeta^t I$, so $C=\exp(-2\pi it/(12D))C_0$ has exact order three. Traces of $(I+\omega^{-j}C+\omega^{-2j}C^2)/3$ isolate the eigenspace dimensions to $(3,1,2)$ and $(3,2,3)$. Choosing eigenline ranks $(1,0,1)$ and $(1,1,1)$ via the spectral columns in Appendix B gives $P$ commuting with $C$ with real chart dimensions $6$ and $10$.

Write $f(p)=\operatorname{tr}(PD_pPD_p^*)$. Projective multiplication and Clifford conjugation give $f(-p)=f(p)$ and $f(Mp)=f(p)$ for $M$ with columns $(a,b)^T,(c,e)^T$. Partitioning nonzero labels in lexicographic representative order yields orbit sizes $(6,2,3,6,6,6,6)$ and $(6,6,6,3,6,6,6,6,6,6,6)$. We enforce one equation per orbit except the last, represented by $(2,0)$ and $(2,7)$, respectively; Section 6.2 certifies a simultaneous zero. Since $\sum_p D_p P D_p^* = D k I$, pairing with $P$ gives
$$
\sum_{p\ne0}f(p)=Dk^2-k=(D^2-1)\tau
$$
($22$ and $69$, respectively), recovering the final orbit exactly. Every pair reduces to a displacement difference and $\tau<k$, proving Theorem 2. $\square$

### 6.4 Proof of Theorem 1

The Gram bound rules out $N>D^2$. In dimensions five and seven, the lower exclusions follow from Theorem 7(iii) and the penultimate exclusions from Theorem 5. The remaining 164 feasible cases among 170 tested cardinalities in Section 1 are exhausted disjointly by the 8 small exact witnesses, 154 ordinary CAP certificates (Section 6.1), and 2 reduced CAP certificates (Section 6.2). $\square$

## 7. Census, provenance, and scope

We count triples once in the order $(D,N,k)$, with rank normalized by $k \le D/2$. Here **census triple** (or **novel** in the provenance sense) means that no earlier existence proof was found among the sources and constructions checked through 30 December 2026; it is an honest statement of search findings rather than an absolute claim of priority.

| D | k | Census N | Count | Strict | Exact |
| --- | --- | --- | --- | --- | --- |
| 5 | 2 | 12..23 | 12 | 8 | 1 |
| 6 | 2 | 16..30, 36 | 16 | 10 | 3 |
| 6 | 3 | 18, 20..30, 32..35 | 16 | 13 | 6 |
| 7 | 2 | 18..37 | 20 | 9 | 0 |
| 7 | 3 | 24..27, 29..47 | 23 | 19 | 2 |
| 8 | 2 | 23..24, 26..27, 29..45 | 21 | 9 | 0 |
| 8 | 3 | 29..58, 64 | 31 | 23 | 0 |
| 8 | 4 | 31..56, 59..63 | 31 | 25 | 3 |
| 10 | 5 | 51 | 1 | 0 | 1 |
| 12 | 4 | 97 | 1 | 1 | 1 |
| 12 | 6 | 73 | 1 | 0 | 1 |
| 14 | 7 | 99 | 1 | 0 | 1 |
| 16 | 8 | 65, 129 | 2 | 0 | 2 |
| 18 | 9 | 163 | 1 | 0 | 1 |
| 20 | 10 | 201 | 1 | 0 | 1 |

The disjoint accounting is
$$
37+125+8+4+4=178=117+61.
$$
The first $37$ entries are baseline dyadic centers carried forward from an earlier unpublished computational stage of this project and upgraded here to full 256-bit Arb Krawczyk proofs. A further $126$ ordinary interval proofs across dimensions five through eight contribute $125$ after excluding $(6,15,2)$. Of the $23$ algebraic triples in Section 3, $15$ already occur in these interval sets, leaving $8$ exact-only triples in higher dimensions. The last two terms are the four complex existence certificates for open real Grassmannian table cells and the four symmetry-reduced certificates. Of the $23$ exact triples, $8$ are strictly complex. The $61$ entries at or below the real bound certify complex existence without settling real existence.

**Self-overlap disclosure.** Among the 90 real packing cells in the author's separate real Grassmannian packing deposit, Lyle (2026, `doi:10.5281/zenodo.25779545`, `github.com/waydelyle/grassmannian-packings-cohn-records`), 22 of 90 parameter triples coincide with this complex census (namely $(7,20,2)$, $(7,24,3)$, $(7,32,3)$, $(7,33,2)$, $(7,33,3)$, $(7,34,3)$, $(7,35,3)$, $(7,37,3)$, $(8,26,2)$, $(8,30,3)$, $(8,34,4)$, $(8,35,4)$, $(8,40,3)$, $(8,41,3)$, $(8,43,3)$, $(8,45,3)$, $(8,46,3)$, $(8,47,3)$, $(8,48,3)$, $(8,49,3)$, $(8,50,3)$, and $(8,51,3)$), with zero result overlap because none of those 22 real packings attains the simplex bound (shortfalls $5.2\cdot10^{-5}$ to $8.4\cdot10^{-2}$), so none is an ECTFF. This deposit also has zero overlap with the author's rank-one SIC deposits (`doi:10.5281/zenodo.25768154`, `25767926`, `25764428`). The 37 baseline dyadic centers from the earlier unpublished computational stage are fully absorbed and superseded here.

**Earlier results, exclusions, and open real cells.**

* **Ge** (`github.com/GeXi-hub/quantum-block-design-results`, commit `4d7ceec3`, 28 December 2026): `QBD-001` gives the complete spectrum $(4,N,2)$ for $2\le N\le16$; `QBD-002` gives $(6,36,3)$ and $(8,64,4)$; `QBD-003` gives $(8,58,4)$ and the bordered-involution mechanism credited in Theorem B; `QBD-004` is credited alongside Theorem 7(ii).
* **Cohn, Kumar, and Minton (2016)** (`arXiv:1308.3188`), Table 6.2 and Section 6.1 (with Creignou), supply real configurations for low cardinalities including $(6,N,3)$ for $N=12,13,14,16$. Their Theorem 4.12 (via Hoggar's map) together with Fickus, Mayo, and Watson (2021, `arXiv:2103.03192`, eq. (43)) accounts for $(6,15,2)$, which is excluded from the census even though its interval proof passes. Their Conjecture 4.13 is the quaternionic rank-one case of Theorem 5 at $D = 3$.
* **FIJM (2021/2023)**, Theorem 3.9(b), gives $(6,31,3),(7,15,3),(8,15,4),(8,57,4)$ via difference sets and ETFs. **Conway, Hardin, and Sloane (1996)** give $(7,28,3)$. **Appleby (2007)** gives the odd-dimensional parity construction including $(5,25,2)$ and $(7,49,3)$.
* **Bentley (2026)** (`doi:10.5281/zenodo.25573035`, read in full) proves real packings at $(6,19,3)$ (the $\ell=3$ member of $\mathrm{F1}$), $(8,22,2)$, $(8,25,2)$, $(11,55,4)$, and $(12,52,3)$, all excluded from the census; its companion paper on squares and cubes in finite fields is noted as in preparation. **Fadeev (2026)** (`github.com/BIOSxDELIRIUM/records-and-proofs`, commit `867c291f`) proves real $(22,243,11)$ (`golay243`, the $\ell=11$ member of $\mathrm{F1}$). **Kremer (2026)** supplies real $(6,17,3)$ and $(7,23,3)$, and reported a $99.99994\%$ bound at $(8, 31, 4)$.
* **Four open real Grassmannian table cells (`(8,31,4)`, `(8,32,4)`, `(7,18,2)`, `(8,29,3)`):** We certify **complex existence** for all four triples; **real tightness remains open globally over $\mathbb R$ for all four**. The best known real packings fall short of the simplex bound by $2.31\cdot10^{-13}$ at $(8,31,4)$ and $1.10\cdot10^{-10}$ at $(7,18,2)$ as reported by Fadeev (`notbound` in `BIOSxDELIRIUM/records-and-proofs`; the 10-decimal mirror of Cohn's Grassmannian table cannot display shortfalls at that precision), and by $3.6\cdot10^{-7}$ at $(8,32,4)$ and $7.5\cdot10^{-9}$ at $(8,29,3)$ in Cohn's Grassmannian table (hourly mirror snapshot of 30 December 2026, `2026-12-30T03:26:21Z`, 3,511 rows). Fadeev (`notbound`) also provides exact-arithmetic local obstruction certificates over $\mathbb R$ ruling out any exact real packing within geodesic distance $10^{-4}$ of the near miss at $(8,31,4)$, $10^{-3}$ at $(7,18,2)$, and $10^{-2}$ at the older near miss for $(8,29,3)$ (building on earlier numerical obstruction evidence by Vos, `doi:10.5281/zenodo.21640498`, at $(8,31,4)$). Complex existence is therefore a distinct statement from real tightness.
* **Related work checked:** Brinkley, Fickus, Jasper, and Mixon (2026, *Incoherent filter banks*, `arXiv:2610.05302`, Theorem 3.4, and follow-up note `doi:10.5281/zenodo.25416171`) study stratified unit norm tight frames; nine census rows ($(6,16,2),(6,17,2)$ and $(8,N,2)$ for $N=23,24,26,27,29,30,31$) pass its dimension bound, but none is reached by its existence theorems because the difference-family count fails or far more layers are required.

**Prominent disclosure of subscription-gated or partially consulted literature.** The literature comparison checked the sources above through 30 December 2026, but the following works could not be read in full:

1. **M. Fickus, B. R. Mayo, and C. E. Watson (2024), *"Naimark-spatial families of equichordal tight fusion frames"***, Applied and Computational Harmonic Analysis (`https://doi.org/10.1016/j.acha.2024.101720`), the journal version associated with `arXiv:2103.03192` (*"Certifying the novelty of equichordal tight fusion frames"*). The preprint's list of known ECTFFs (including eq. (43)-(44)) was checked with no census overlap, while the subscription-gated journal version text was not opened; readers with access should check whether any post-preprint additions overlap the 178-triple census.
2. **Zhang and Ge** (`doi:10.1007/s10623-017-0362-4`, abstract only), **Mayo's thesis**, **Zauner's thesis**, and the full 1,481-row **Bentley dataset v0.14.0** (checked only through Cohn's 30 December 2026 mirror).

Real existence is unchecked for the higher-dimensional exact-only rows $(10,51,5)$, $(12,73,6)$, $(14,99,7)$, $(16,65,8)$, $(16,129,8)$, $(18,163,9)$, and $(20,201,10)$.

**Remaining complex boundary.** The following entries remain unresolved by this work, including the rank-two SIC candidates $(7,49,2)$ and $(8,64,2)$.

| D | k | Unresolved N |
| --- | --- | --- |
| 6 | 2 | 31..35 |
| 7 | 2 | 38..47, 49 |
| 8 | 2 | 46..64 |
| 8 | 3 | 59..63 |

## 8. Verification and controls

All **245** 256-bit Arb Krawczyk CAP certificates (**241** ordinary: **233** standard + **8** high mode; plus **4** symmetry-reduced) and all **36** exact symbolic certificates (**28** main/alternate/control + **8** small spectrum witnesses) are independently verified in single-threaded 256-bit Arb arithmetic (`ctx.prec = 256`, `ctx.threads = 1`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, avoiding a multithreaded FLINT crash observed under python-flint 0.9.0 / FLINT 3.6.0).

The hardened verifier (`verification/verifier_hardened.py`) enforces: (V1) irreducibility and squarefreeness of every minimal polynomial over $\mathbb Q$ verified by two independent implementations; (V2) explicit real root isolation by Sturm count and exact sign tests at dyadic brackets of denominator $2^{246}$, plus strict positivity of every radicand; (V3) whitelist AST arithmetic parsing with zero code evaluation; (V4) strict rejection of any nonfinite bound; (V5) gate-specific selftest checks covering **17 positive** and **61 hostile negative** controls; and (V6) strict single-thread FLINT execution. The reduced CAP verifier (`verification/verify_sym_cap256.py`) enforces **4 positive** and **12 hostile negative** controls, complemented by an independent Gram-Schmidt all-pairs checker (`verification/audit_sym4_independent.py`, expanding 170 projectors and 3,980 pairs) and **4 explicit lex/colex decoding mismatch controls** in `verification/verify_all.py` (**77 hostile negative controls** in total).

For the six exact certificates with nonconstant minimal polynomials, the exact branch selectors (`certificates/root_selectors.json` and the sextic decimal selector) are:

| Stem | Degree | Real roots | Selector |
| --- | --- | --- | --- |
| `B_6_26_3` | 20 | 20 | M = 100 |
| `B_6_32_3` | 30 | 30 | M = 124 |
| `F2_4_10_2` | 6 | 6 | M = 36 |
| `F2_6_20_3` | 18 | 18 | M = 76 |
| `F2_8_34_4` | 20 | 20 | M = 132 |
| `H_7_31_3` | 6 | 4 | near -46.221372583945666 |

Across all 36 exact symbolic certificates, exact quotient-ring normal-form reduction confirms zero residuals, and simultaneous 256-bit Acb evaluation checks 58,018 strictly positive radicands, 1,423 projectors, and 64,360 unordered pairs with worst-case defect below $4.6 \cdot 10^{-66}$ (and below $2.74 \cdot 10^{-63}$ on the 28 main/alternate/control set). In addition, `verification/verify_appendix_a.py` parses all seven sporadic generator tables printed in Appendix A of [APPENDICES.md](APPENDICES.md) and checks every printed entry symbolically and via 256-bit Arb Schur-complement reconstruction against the shipped JSON certificates in `certificates/exact/`.

## Sources and further reading

* D. M. Appleby (2007), *Symmetric informationally complete measurements of arbitrary rank*, [quant-ph/0611260](https://arxiv.org/abs/quant-ph/0611260).
* M. Appleby, S. T. Flammia, and G. S. Kopp (2025), [arXiv:2501.03970](https://arxiv.org/abs/2501.03970); M. Appleby, S. T. Flammia, and G. S. Kopp (2026), [arXiv:2609.39192](https://arxiv.org/abs/2609.39192).
* D. Bentley (2026), *Five optimal packings in real Grassmannians*, [doi:10.5281/zenodo.25573035](https://doi.org/10.5281/zenodo.25573035).
* F. G. A. van den Berg (2026), *Why the second largest tight simplex does not occur: a proof of two conjectures of Cohn, Kumar and Minton* (v3, 7 Dec 2026), [doi:10.5281/zenodo.24910517](https://doi.org/10.5281/zenodo.24910517) (v1: [doi:10.5281/zenodo.24657237](https://doi.org/10.5281/zenodo.24657237); Lean companions: [doi:10.5281/zenodo.24655098](https://doi.org/10.5281/zenodo.24655098), [doi:10.5281/zenodo.24656738](https://doi.org/10.5281/zenodo.24656738)).
* Brinkley, M. Fickus, J. Jasper, and D. G. Mixon (2026), *Incoherent filter banks*, [arXiv:2610.05302](https://arxiv.org/abs/2610.05302), and follow-up note [doi:10.5281/zenodo.25416171](https://doi.org/10.5281/zenodo.25416171).
* H. Cohn, A. Kumar, and G. Minton (2016), *Optimal simplices and codes in projective spaces*, [arXiv:1308.3188](https://arxiv.org/abs/1308.3188) (Theorem 4.12, Conjecture 4.13, Table 6.2). See also [Cohn's Grassmannian data](https://cohn.mit.edu/grassmannian/), mirror snapshot of 30 December 2026 (`2026-12-30T03:26:21Z`, 3,511 rows).
* J. H. Conway, R. H. Hardin, and N. J. A. Sloane (1996), *Packing lines, planes, etc. in Grassmannian spaces*, Experimental Mathematics 5, 139-159.
* S. R. Davis (2024), AFIT thesis AFIT-ENC-MS-24-M-001.
* E. Fadeev (2026), [Records and proofs](https://github.com/BIOSxDELIRIUM/records-and-proofs) (`golay243` and `notbound`, commit `867c291f`, December 2026).
* M. Fickus, J. W. Iverson, J. Jasper, and D. G. Mixon (2021/2023), *Harmonic Grassmannian codes*, [doi:10.1016/j.acha.2023.01.009](https://doi.org/10.1016/j.acha.2023.01.009), [arXiv:2112.14267](https://arxiv.org/abs/2112.14267).
* M. Fickus, J. Jasper, and D. G. Mixon (2026), [arXiv:2605.28738](https://arxiv.org/abs/2605.28738).
* M. Fickus, B. R. Mayo, and C. E. Watson (2021/2024), *Certifying the novelty of equichordal tight fusion frames*, [arXiv:2103.03192](https://arxiv.org/abs/2103.03192) (preprint checked in full; eq. (43)-(44) have no census overlap); published as *Naimark-spatial families of equichordal tight fusion frames*, Applied and Computational Harmonic Analysis (2024), [doi:10.1016/j.acha.2024.101720](https://doi.org/10.1016/j.acha.2024.101720) (subscription-gated journal text not opened).
* Ge (December 2026), [Quantum block design results](https://github.com/GeXi-hub/quantum-block-design-results), commit `4d7ceec3` (28 December 2026), `QBD-001` through `QBD-004`.
* Y. Kobayashi (December 2026), [endpoint-tight-simplices-flat](https://github.com/yudaikobayashi/endpoint-tight-simplices-flat) (Theorem B, Step 2) and [maximal-complex-etf-flat](https://github.com/yudaikobayashi/maximal-complex-etf-flat).
* A. Kotzig (1981), *Decompositions of complete graphs into isomorphic cubes*, [doi:10.1016/0095-8956(81)90031-9](https://doi.org/10.1016/0095-8956(81)90031-9), Journal of Combinatorial Theory B 31, 292-296.
* Kremer (calistra-labs, December 2026), real Grassmannian packings including $(6,17,3)$, $(7,23,3)$, and $99.99994\%$ bound at $(8,31,4)$.
* W. Lyle (2026), *Real Grassmannian packings and Cohn table records*, [doi:10.5281/zenodo.25779545](https://doi.org/10.5281/zenodo.25779545) (22 of 90 parameter triples coincide with this census, with zero result overlap because none of those 22 real packings attains the simplex bound; shortfalls 5.2e-5 to 8.4e-2).
* M. Ozols (October 2026), [SIC-existence](https://github.com/marozols/SIC-existence), Lean 4 formalization of the unconditional existence theorem for admissible ranks $n r(d-r) = d^2 - 1$ ($n \ge 5$) following Appleby, Flammia, Kopp, Radchenko, and Wheeler.
* D. Radchenko and C. Wheeler (2026), [arXiv:2609.21892](https://arxiv.org/abs/2609.21892); and *Stark units for real quadratic fields and reciprocity laws* (October 2026), supplying the unconditional step for SIC existence.
* A. Rosa (1967), *On certain valuations of the vertices of a graph*, in *Theory of Graphs* (International Symposium, Rome 1966), Gordon and Breach, 349-355.
* Vos (2026), real Grassmannian packings and obstructions, [doi:10.5281/zenodo.21640498](https://doi.org/10.5281/zenodo.21640498).
* Zhang and Ge (2017), [doi:10.1007/s10623-017-0362-4](https://doi.org/10.1007/s10623-017-0362-4) (abstract only consulted).
