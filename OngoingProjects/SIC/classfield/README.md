# Three ray class fields from one dimension-54 SIC

**Unreviewed computer-assisted result.** For the projector $P$ defined in
[the certificate appendix](../paper/companion54.tex), put $K=\mathbb Q(r)$,
$r^2=2805$, and let $v$ be the real place where $r<0$. Write $v'$ for the
other place. In $K_{m v}$ the finite part of the ray modulus is
$m\mathcal O_K$. Use zero-based indices, $\rho=\exp(\pi i/54)$,
$D_{a,b}=\rho^{ab}X_{\rm shift}^a Z^b$, $Z_{jj}=\rho^{2j}$,
and $z_q=55\operatorname{tr}(P D_q^\dagger)$. Set $z=z_{(1,0)}$.

| Generator over $\mathbb Q$ | Field | Absolute degree |
|---|---|---:|
| $z^2$ | $K_{54v}$ | 3,888 |
| $z$ | $K_{108v}$ | 7,776 |
| $P_{1,0}$ or $\rho+z^2$ | $K_{108vv'}$ | 15,552 |

The [even-dimensional ray degree argument](EvenDimensions.md) explains
both doublings independently of the SIC. The [quadratic order calculation](QuadraticOrders.md)
extends the comparison to both parities and nonmaximal orders and
checks individual overlaps in smaller dimensions.

The square is the **complex square**, distinct from the constant $|z|^2=55$.
In particular $\mathbb Q(\rho,z^2)=\mathbb Q(P_{1,0})$. The statement
concerns this specific coordinate system, witness and projector. Compare
[Appleby, Flammia and Kopp, §6](https://arxiv.org/pdf/2501.03970#page=94)
for the proposed field pattern. We make no identification with their
analytic special values or with a catalog orbit. This calculation covers
one real quadratic base and three moduli. Hilbert's twelfth problem
requires a general construction.

## Replay

From the repository root, first use the [SIC certificate instructions](../README.md#start-with-the-exact-certificate)
to check the projector itself. The additional checks below reuse the
compressed witness. They require PARI/GP (tested with 2.19.1) and Wolfram
Language. On the shared Mac run one guarded process at a time.

~~~sh
sysctl -n kern.memorystatus_vm_pressure_level
memcap --cap-gb 1.35 --timeout 120 -- gp -fq -s 384000000 OngoingProjects/SIC/classfield/ray54.gp
memcap --cap-gb 1.35 --timeout 120 -- wolframscript -f OngoingProjects/SIC/classfield/grid54.wls
~~~

Require both final messages, **PASS ray54** and **PASS grid54**.
[ray54.gp](ray54.gp) certifies the class group and checks the extensions.
[grid54.wls](grid54.wls) checks the maps by exact polynomial arithmetic
and counts distinct images. It imports the frame and interpolation routines
from [frames54.wl](../frames54.wl) and repeats the modular frame checks.
The only additional witness is [maps54.json](maps54.json), a list of 72
pairs of permutations. Swapping the first two entries of either permutation
in the first pair separately caused the corresponding polynomial test to fail.

## 1. An independent presentation of the full ray field

Use $B=\mathbb Q(r_5,r_{17},r_{33})$, where $r_b^2=b$ and
$r=r_5r_{17}r_{33}$. The physical signs are $(+,+,-)$.
Write $\omega=\rho^4$, $w=\omega+\omega^{-1}$ and $E=B(w)$.
The degree of $E$ is $8\cdot9=72$. In the GP file the variable $y$ denotes
$r$. Define

$$
\begin{aligned}
 f(A)&=A^9-459A^7+3rA^6+32589A^5+747rA^4\\
     &\quad-448596A^3-11601rA^2+1737180A+43180r,\\
 g(A)&=A^3+(3r-183)A+18r-952,\\
 2S(A)&=2A^8-(4144305+78265r)A^6\\
 &\quad +(6191119275+116895075r)A^4\\
 &\quad -(2158263916875+40751060625r)A^2\\
 &\quad +208055015437500+3928363312500r .
\end{aligned}
$$

Take roots $\alpha,\beta,\delta$ of $f,g,S$ respectively. PARI's
[relative field routines](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Relative_extensions_of_number_fields_and__backslashZ_K_minusmodules.html)
are applied after certifying the base with `bnfcertify`.
The ray group for $108vv'$ has invariants $(36,18,6,2)$.
For each polynomial the script checks irreducibility, abelianity and
conductor divisibility **before** computing the norm subgroup in this group.

| Polynomial over $K$ | Conductor | Cumulative index |
|---|---|---:|
| $A^2-5$ | unit ideal | 2 |
| $A^2-17$ | unit ideal | 4 |
| $\Phi_{108}$ | finite ideal with HNF columns $(108,0),(72,36)$ in PARI's integral basis, both places | 144 |
| $f$ | $27\mathcal O_K$ | 1,296 |
| $g$ | $6\mathcal O_K$ | 3,888 |
| $S$ | the prime over 3 and $v$ | 7,776 |

By class field theory, taking a compositum intersects the corresponding
norm subgroups. The script works with their inverse images in $\mathbb Z^4$.
For matrices $A,B$ of lattice generators it projects the integer kernel of
$[A\ B]$ onto the first four coordinates and multiplies by $A$, giving
the intersection lattice. The determinant gives the index. The final index
equals the ray group order. Since $r_{33}=r/(r_5r_{17})$, this proves

$$
K_{108vv'}=E(\rho,\alpha,\beta,\delta).
$$

The first three rows already give $E(\rho)$ of absolute degree 288.
The remaining successive degrees are $9,3,2$. Hence $f,g$ stay irreducible
over $E$, and all their roots lie in the full field, which is abelian over $K$.
The one-place ray groups for $54v,108v$ have orders 1,944 and 3,888
over $K$. The script checks the exact conductors of all three ray fields.

## 2. Exact maps to the SIC grid

We use the integral trace lift $\mathcal L$ of equation (7) of the appendix.
It takes 72 residues to an element of $E$ whose reductions are the input
residues multiplied by $H=605880$. Use $p=5191129$, $M=p^{64}$. On each
fibre the grid polynomials $F,G$ are the coefficientwise lifts of the monic
products on the two axes, with leading coefficient set to $H$.

Order fibres as in `loadFrames`, first by frame, then by increasing
real cyclotomic index. Sort the nine $x_i$ by their representatives in
$[0,M)$. Sort the simple roots of $f$ modulo $p$ by their representatives
in $[0,p)$, then lift them to $M$ by Newton iteration without reordering.
The first permutation of the fibre gives the zero-based index of the
root $a_i$ matched to $x_i$. Use the second permutation in the same way
for the three $y_i$ and roots $b_i$ of $g$. Apply $\mathcal L$ coefficientwise.

$$
\begin{aligned}
 N_f(A)&=\mathcal L\left(\sum_i x_i\prod_{j\ne i}(A-a_j)\right),
 &X&=\frac{N_f(\alpha)}{H f'(\alpha)},\\
 N_g(A)&=\mathcal L\left(\sum_i y_i\prod_{j\ne i}(A-b_j)\right),
 &Y&=\frac{N_g(\beta)}{H g'(\beta)} .
\end{aligned}
$$

The checker clears denominators and verifies $F(X)=0$ modulo $f$ and
$G(Y)=0$ modulo $g$ **in characteristic zero**. Its coefficient ring
uses the eight radical products and powers of $w$ reduced by
$w^9-9w^7+27w^5-30w^3+9w+1$. The denominators are units at the split
prime. By interpolation the nine and three images reduce to the distinct
axis values on each fibre. Thus the maps hit all roots, and
$E(X)=E(\alpha)$, $E(Y)=E(\beta)$. This also covers the particular real
roots isolated in the certificate.

For the quadratic step write $R=(1,r_5,r_{17},r_5r_{17},r_{33},
r_5r_{33},r_{17}r_{33},r)$. Choose

$$
8U=(2035,-891,-495,231,365,-157,-85,37)\cdot R,\qquad
\delta^2=U^2-220.
$$

Use the transported arrays of Appendix A and its $t,\eta$. Define
$T=\mathcal L(t)$ and $C=\mathcal L(\eta(z_{(18,0)}-z_{(-18,0)}))$.
Both inputs are constant on each fibre. The exact checks give

$$
 S(\delta)=0,\qquad C\ne0,\qquad C^2=(T^2-220H^2)\delta^2 .
$$

Consequently $\xi=\pm C/\delta$ in equation (8), and
$E(X,Y,\xi,\rho)=K_{108vv'}$. This proves containment for every projector
entry. Generation by one entry needs a further argument.

## 3. Separating conjugates

The total degree attains the upper bound $72\cdot9\cdot3\cdot2\cdot4$.
Thus every root choice for each successive generator extends the preceding
embedding. At the split prime, all these choices lift uniquely to $p$-adic
roots by simplicity. In particular the two nonzero choices for $\xi$ reduce
to $\pm H\eta$, and the four phases over $w$ reduce to
$\rho_0,\rho_0^{-1},-\rho_0,-\rho_0^{-1}$, with $\rho_0$ the transported
phase. The unit denominators allow reduction of the resulting images modulo
$p^2$. Distinct residues prove distinct algebraic images.

At $\xi=H\eta$ and the transported phase, equation (8) reduces to the
transported $z_q$. Reversing $\xi$ reverses the labels. Inverting the phase
keeps $c=\rho+\rho^{-1}$ fixed. Negating the phase negates every $z_{(1,b)}$
because the first index is odd. Using these rules the checker evaluates

$$
 2970 P_{1,0}=\sum_{b=0}^{53}\rho^b z_{(1,b)} .
$$

This sum and $\rho+z^2$ each give 15,552 distinct residues. Each therefore
generates the full field over $\mathbb Q$.

Finally $c^2=2-(\omega^{14}+\omega^{-14})\in E$. Equation (8) puts
$z^2$ in $E(X,Y,\xi)$ and $z$ in $E(X,Y,\xi,c)$. The conductors in §1
and the real cyclotomic levels 27 and 108 put those fields in $K_{54v}$
and $K_{108v}$ respectively. The checker counts 3,888 and 7,776 distinct
residues for $z^2$ and $z$, attaining the two absolute degree bounds.
This proves both one-place equalities.
