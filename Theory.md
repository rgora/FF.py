# Finite-field theory and numerical conventions

FF.py generates independent calculations at prescribed static electric fields,
collects energies and dipole moments, and estimates their field derivatives.
Separate jobs allow a failed field calculation to be inspected and rerun before
the complete data set is differentiated. They do not remove the need for a
consistent electronic state and tightly converged results at every field.

This page describes the formulas in the public `ff.py`, distinguishing their
mathematical meaning from limitations of the historical implementation. The
current script uses Python 2 syntax. This documentation update does not port it
to Python 3 or qualify its parsers against current quantum-chemistry releases.
See the [tutorial](https://github.com/rgora/FF.py/wiki/Tutorial) for the original
workflow and the [implementation notes](#accuracy-and-implementation-notes) below before
using the less common mixed-component or density options.

## Energy and dipole expansions

At fixed nuclear geometry, the energy in a uniform static electric field is

$$
E(\mathbf F)=E_0-\sum_i\mu_iF_i
-\frac{1}{2!}\sum_{ij}\alpha_{ij}F_iF_j
-\frac{1}{3!}\sum_{ijk}\beta_{ijk}F_iF_jF_k
-\frac{1}{4!}\sum_{ijkl}\gamma_{ijkl}F_iF_jF_kF_l+\cdots.
$$

Thus the dipole moment, polarizability and first and second hyperpolarizabilities
are the negative first through fourth energy derivatives at zero field.
These are static derivatives, without frequency arguments. The factorials refer
to unrestricted Cartesian sums; repeated-index monomials have their corresponding
permutation multiplicities. Use the same axis system, geometry, basis, electronic
state and energy definition at all fields. These calculations do not include
nuclear relaxation unless that is introduced as a separate protocol.

Differentiating a consistent field-dependent dipole requires one fewer numerical
derivative:

$$
\mu_i(\mathbf F)=\mu_i(0)+\sum_j\alpha_{ij}F_j
+\frac12\sum_{jk}\beta_{ijk}F_jF_k
+\frac16\sum_{jkl}\gamma_{ijkl}F_jF_kF_l+\cdots.
$$

For correlated methods, use the appropriate relaxed response dipole when it is
available. An unrelaxed expectation value need not equal the derivative of the
correlated energy. Package-specific field signs and dipole units are handled by
the historical parsers; verify them against a known system when changing the
program or output format. Fields and the formulas below use atomic units.

## Central differences along one axis

Let $g_k=g(kh\mathbf e_i)$, $A_k=g_k-g_{-k}$ and $S_k=g_k+g_{-k}$, where
$h>0$ is the base field. The five-point energy path (`FDIFF_E_V`) uses

$$
\begin{aligned}
g'&\simeq\frac{8A_1-A_2}{12h},&
g''&\simeq\frac{-30g_0+16S_1-S_2}{12h^2},\\
g'''&\simeq\frac{A_2-2A_1}{2h^3},&
g''''&\simeq\frac{6g_0-4S_1+S_2}{h^4}.
\end{aligned}
$$

The first two estimates have $O(h^4)$ truncation errors, and the last two
$O(h^2)$ errors for a sufficiently smooth function. Applied to energy, their
negatives give $\mu_i$, $\alpha_{ii}$, $\beta_{iii}$ and $\gamma_{iiii}$.
The seven-point diagonal path (`FDIFF_E_VII`) uses

$$
\begin{aligned}
g'&\simeq\frac{45A_1-9A_2+A_3}{60h},\\
g''&\simeq\frac{-490g_0+270S_1-27S_2+2S_3}{180h^2},\\
g'''&\simeq\frac{-13A_1+8A_2-A_3}{8h^3},\\
g''''&\simeq\frac{56g_0-39S_1+12S_2-S_3}{6h^4}.
\end{aligned}
$$

Their respective truncation orders are $6,6,4,4$. Internally, the historical
`D_i`, diagonal `D_ij`, `D_ijj` and `D_iijj` helpers return these derivatives
divided by $1!,2!,3!,4!$. The energy wrapper multiplies them by
$-1,-2,-6,-24$ to obtain physical property components. These intermediate
quantities must not be interpreted directly as derivatives.

## Differentiation of dipoles

For $m_k=\mu_i(kh\mathbf e_j)$, define $A_k^m=m_k-m_{-k}$ and
$S_k^m=m_k+m_{-k}$. The `FDIFF_D_V` path evaluates

$$
\begin{aligned}
\mu_i(0)&\simeq\tfrac23S_1^m-\tfrac16S_2^m,\\
\alpha_{ij}&\simeq\frac{8A_1^m-A_2^m}{12h},\\
\beta_{ijj}&\simeq\frac{S_2^m-S_1^m}{3h^2},\\
\gamma_{iiii}&\simeq\frac{A_2^m-2A_1^m}{2h^3}\quad(i=j).
\end{aligned}
$$

The beta expression eliminates the zero-field dipole but retains an $O(h^2)$
error. Mixed gamma components also use fields along two axes. The energy and
dipole estimates provide a useful consistency check only when they correspond
to the same response definition and converged electronic state.

## Printed tensor contractions

The scalar summaries in `FDIFF.Calculate` use the static tensor convention

$$
\overline{\alpha}=\frac{1}{3}\sum_i\alpha_{ii},\qquad
b_i=\frac{3}{5}\sum_j\beta_{ijj},\qquad
\beta_{\mathrm{vec}}=|\mathbf{b}|,\qquad
\beta_{\mu}=\frac{\boldsymbol{\mu}\cdot\mathbf{b}}{|\boldsymbol{\mu}|},
$$

$$
\overline{\gamma}=\frac{1}{5}\left(\sum_i\gamma_{iiii}
+2\sum_{i\lt j}\gamma_{iijj}\right).
$$

The gamma contraction assumes the permutation symmetry of static energy
derivatives. The projection $\beta_\mu$ is undefined for a zero dipole moment.
When comparing literature values, retain the $3/5$ convention in the beta
vector; a differently defined tensor contraction can give a different reported
scalar without changing the underlying tensor.

## Field sets and mixed derivatives

The numbers in `--fields` specify field vectors, not a full Cartesian product.

| Selection | Field vectors and intended coverage |
|---|---|
| `5x`, `5y`, `5z` | Zero and $\pm h,\pm2h$ along one axis |
| `13` | Zero and the five-point axial sets along all three axes |
| `25` | The 13 axial fields plus four $(\pm h,\pm h)$ fields in each coordinate plane; default |
| `7x`, `7y`, `7z` | Zero and $\pm h,\pm2h,\pm3h$ along one axis |
| `19` | Zero and the seven-point axial sets along all three axes |
| `55` | The 19 axial fields plus $(\pm h,\pm h)$, $(\pm2h,\pm h)$ and $(\pm h,\pm2h)$ in each coordinate plane |
| `GR[n,a,axis]` | Zero and $\pm a^kh$, $k=0,\ldots,n-1$, along axis 0, 1 or 2 |

These sets target the printed $\mu_i$, $\alpha_{ij}$, $\beta_{ijj}$ and
$\gamma_{iijj}$ components and their contractions. They do not provide every
independent component of arbitrary third- and fourth-rank tensors.
The GAMESS input generator also writes a separate native finite-field input
in addition to the selected single-field jobs; keep that calculation separate
when collecting independent-field results.

For two distinct axes write $g_{pq}=g(ph\mathbf e_i+qh\mathbf e_j)$ and define

$$
\begin{aligned}
R_{pq}&=g_{p,q}+g_{p,-q}-g_{-p,q}-g_{-p,-q},\\
T_{pq}&=g_{p,q}+g_{p,-q}+g_{-p,q}+g_{-p,-q},\\
A_p^i&=g_{p,0}-g_{-p,0},\quad
S_p^i=g_{p,0}+g_{-p,0},\quad S_p^j=g_{0,p}+g_{0,-p}.
\end{aligned}
$$

The compact mixed formulas used by the seven-point energy wrapper, after its
factorial multipliers, correspond to

$$
\partial_i\partial_j^2g\simeq
\frac{-R_{1,2}-2R_{2,1}+4A_2^i+20R_{1,1}-38A_1^i}{24h^3},
$$

$$
\partial_i^2\partial_j^2g\simeq
\frac{72g_{00}-T_{2,1}-T_{1,2}
+2(S_2^i+S_2^j)+20T_{1,1}-38(S_1^i+S_1^j)}{12h^4}.
$$

Their negatives give the corresponding energy-derived beta and gamma
components. Both are supported by the 55-vector set. The five-point path uses
smaller plane stencils, with the mixed alpha expression requiring
$(\pm2h,\pm2h)$ in addition to the 25-vector set. A missing field produces
`NaN` for the affected component rather than supplying a derivative.

### The nonstandard mixed second-derivative stencil

The thesis by Błasiak describes a larger, asymmetric mixed stencil also present
in `D_ij(i,j,...)`. In the notation above it is $Q_{ij}=\sum_{pq}w_{pq}g_{pq}/(360h^2)$,
with the following nonzero weights (a row containing two points assigns the
same weight to both):

| Points $(p,q)$ | Weight |
|---|---:|
| $(0,0)$ | 330 |
| $(1,0),(0,1)$ | -330 |
| $(-1,-1)$ | 160 |
| $(1,1)$ | 480 |
| $(-1,2),(2,-1)$ | 5 |
| $(1,2),(2,1)$ | -105 |
| $(2,0),(0,2)$ | 90 |
| $(-1,0),(0,-1)$ | -90 |
| $(1,-1),(-1,1)$ | -60 |
| $(-2,1),(1,-2)$ | 3 |
| $(-2,0),(0,-2)$ | 12 |
| $(3,0),(0,3)$ | -12 |
| $(3,1),(1,3)$ | 12 |
| $(-2,-1),(-1,-2)$ | -15 |
| $(2,2)$ | 10 |

This stencil estimates the mixed derivative itself: $Q_{ij}[F_iF_j]=1$.
It is not the diagonal helper's half-derivative convention. It requires the
extra points $(3,1),(1,3),(2,2)$ in each plane, absent from the built-in
55-vector set. See the implementation notes before using it.

## Generalized Rutishauser–Romberg differentiation

For geometrically spaced positive fields $t=a^kh$ with $a>1$, the initial
estimates in `ROMBERG.D` are

$$
\begin{aligned}
D_1(t)&=\frac{g(t)-g(-t)}{2t},\\
D_2(t)&=\frac{g(t)+g(-t)-2g(0)}{t^2},\\
D_3(t)&=\frac{3[g(at)-g(-at)-a\lbrace g(t)-g(-t)\rbrace ]}{a(a^2-1)t^3},\\
D_4(t)&=\frac{12[g(at)+g(-at)-a^2\lbrace g(t)+g(-t)\rbrace 
+2(a^2-1)g(0)]}{a^2(a^2-1)t^4}.
\end{aligned}
$$

Each has an even-power error expansion beginning at $t^2$. Starting with
$P_{0,k}=D_m(a^kh)$, the script builds the extrapolation triangle

$$
P_{p,k}=\frac{a^{2p}P_{p-1,k}-P_{p-1,k+1}}{a^{2p}-1}.
$$

The denominator is $a^{2p}-1$. The energy path applies a minus sign, and the
dipole path a plus sign. Orders three and four require two adjacent positive
field magnitudes, leaving one fewer initial estimate. The script selects an
entry using the smallest absolute neighbouring-triangle indicator,

$$
\delta_{p,k}=P_{p,k}-\tfrac12(P_{p-1,k}+P_{p-1,k+1}).
$$

The printed `+/-` value is this numerical indicator, not a statistical confidence
interval or rigorous error bound. Check a region of stable values rather than
accepting the selected entry without inspecting the triangle.

## Density derivatives and property maps

For a positive electron-number density at fixed geometry, define

$$
\rho^{(n)}_{j_1\ldots j_n}(\mathbf r)=
\left.\frac{\partial^n\rho(\mathbf r;\mathbf F)}
{\partial F_{j_1}\cdots\partial F_{j_n}}\right|_{\mathbf F=0}.
$$

Since $\mu_i=\sum_A Z_AR_{Ai}-\int r_i\rho(\mathbf r)\thinspace d\mathbf r$, the
corresponding electronic property contributions satisfy

$$
\alpha_{ij}=-\int r_i\rho^{(1)}_j\thinspace d\mathbf r,\qquad
\beta_{ijk}=-\int r_i\rho^{(2)}_{jk}\thinspace d\mathbf r,\qquad
\gamma_{ijkl}=-\int r_i\rho^{(3)}_{jkl}\thinspace d\mathbf r.
$$

These definitions contain no extra factorial. A density Taylor coefficient
$q_n=\rho^{(n)}/n!$ instead requires multiplication by $n!$ when reconstructing
the property. State which convention a map represents. A cube of $\rho^{(n)}$
is a density response; the property integrand also contains $-r_i$.

Apply the central stencils pointwise to cubes on the same spatial grid, with
identical origin, axes, units, atom order and density definition. Their numerical
accuracy must be checked separately from integrated energies. Interaction-induced
maps require consistent complex-minus-monomer densities at every field.
The thesis reports seven-point density formulas and a 0.015-au step for its
particular systems; that step is not a general recommendation.

## Interaction-induced properties and EDS

For a dimer in a common coordinate system and at fixed geometry,

$$
\Delta E(\mathbf{F})=E_{AB}(\mathbf{F})-E_A(\mathbf{F})-E_B(\mathbf{F}).
$$

$$
\Delta P^{(n)}_{i_1\ldots i_n}=
-\left.\frac{\partial^n\Delta E(\mathbf{F})}
{\partial F_{i_1}\cdots\partial F_{i_n}}\right|_{\mathbf{F}=0}.
$$

Here $n=1,2,3,4$ gives the interaction-induced dipole moment, polarizability,
first hyperpolarizability and second hyperpolarizability, respectively.

Use the same fields, monomer definitions and complex-centred basis (including
ghost functions) for counterpoise-consistent interaction properties.
Differentiation and subtraction are linear. An EDS component $E_X(\mathbf F)$
can therefore be differentiated separately, and the resulting component
properties should reconstruct the interaction-induced property within numerical
error. Maintain the same environment and response definition throughout.
See [HVPT-EDS](https://github.com/rgora/HVPT-EDS) for the partition.

## Accuracy and implementation notes

A derivative estimate $h^{-n}\sum_kw_kE_k$ amplifies independent energy errors:
if each has magnitude at most $\epsilon$, its worst-case propagated error is
bounded by $\epsilon\sum_k|w_k|/h^n$. Decreasing the field suppresses truncation
error but can amplify SCF/response noise, rounding and limited print precision.
Use full-precision energies/dipoles, compare field steps and formulas, and check
that all fields describe the same state. A failed or unconverged job must be
rerun before differentiation. FF.py supports separate jobs but does not repair
electronic convergence automatically.

The following limitations were checked directly against the public script
revision `43af1ed` during preparation of this page:

- The code has Python 2 syntax and historical parser assumptions. A Python 3
  invocation is not supported by this documentation change.
- The 25-vector set lacks the doubled plane-corner fields used by its mixed
  energy-alpha formula. The 55-vector set lacks the three extra plane points
  listed for $Q_{ij}$, so the seven-point mixed alpha is `NaN` without extra data.
- Even with those extra data, `FDIFF_E_VII.Alpha` multiplies the mixed $Q_{ij}$
  by $-2$, whereas the energy-derived mixed alpha requires $-Q_{ij}$.
  The diagonal half-derivative convention cannot be applied to this stencil.
- The Gaussian density exporter `FDIFF_DD.Calculate` writes its first derivative
  to `p_alpha_*`, half its second derivative to `p_beta_*`, and **one twenty-fourth
  of its fourth derivative** to `p_gamma_*`. The latter is not the third density
  derivative required for a gamma map. Those outputs must not be interpreted
  as the physical density derivatives defined above without correction.

These observations concern the current public exporter, not the numerical
results in the thesis. The documentation does not establish which historical
executable or postprocessing steps produced those results. No numerical code
was changed here. Polynomial checks of the isolated formulas distinguish the
normalizations from SCF convergence or field-size effects.

## References and source material

- H. A. Kurtz and D. S. Dudis, *Quantum Mechanical Methods for Predicting Nonlinear
  Optical Properties*, Reviews in Computational Chemistry **12**, 241–279 (1998).
  [DOI](https://doi.org/10.1002/9780470125892.ch5).
- M. Medveď, M. Stachová, D. Jacquemin, J.-M. André and E. A. Perpète,
  *A generalized Romberg differentiation procedure for calculation of
  hyperpolarizabilities*, J. Mol. Struct. THEOCHEM **847**, 39–46 (2007).
  [DOI](https://doi.org/10.1016/j.theochem.2007.08.028).
- M. Nakano, I. Shigemoto, S. Yamada and K. Yamaguchi, *Size-consistent approach
  and density analysis of hyperpolarizability: Second hyperpolarizabilities of
  polymeric systems with and without defects*, J. Chem. Phys. **103**,
  4175–4191 (1995).
- B. Błasiak, *Linear and Nonlinear Electric Properties Induced by Intermolecular
  Interactions in Model Systems of Biological Importance*, MSc thesis,
  Wrocław University of Technology (2012), supervised by R. W. Góra.
  The supplied source revision r7 was consulted for the finite-field method,
  generalized Romberg procedure, density maps and nonstandard mixed stencil.
  The thesis itself is not redistributed in this repository.
- R. W. Góra and B. Błasiak, *On the Origins of Large Interaction-Induced First
  Hyperpolarizabilities in Hydrogen-Bonded π-Electronic Complexes*,
  J. Phys. Chem. A **117**, 6859–6866 (2013).
  [DOI](https://doi.org/10.1021/jp405144f).
