# Exact finite-probe thresholds and odd-site simulation gaps

## Theorem 1 — Finite probe and all-input channel

Use $n$ distinguishable sites, one canonical pair each, $[x_i,p_j]=i\hbar\delta_{ij}$, $\hbar>0$. Use centered symmetrized covariances in order $(x,p)$, finite second moments, and write $c=\hbar/2$. A product minimum-uncertainty probe has covariance $\operatorname{diag}(S,c^2 S^{-1})$ for **positive diagonal** $S$. Fix real symmetric impulse gradient $K$. The calibrated output has

$$V=\begin{pmatrix}S&SK^T\\ KS&c^2S^{-1}+KSK^T+N\end{pmatrix}. \tag{1}$$

Thus $N=\operatorname{Cov}(p-Kx)-c^2S^{-1}$. This specifies second moments, not a master equation, Gaussian output, Markov property, or even linear dynamics. Remove deterministic means. Full separability means the trace-norm closed convex hull of products across individual sites. LOCC means local operations and classical communication without shared entanglement.

**Equivalence.** The following statements are equivalent:

1. Some fully separable state has (1).
2. For some diagonal real $F$ and diagonal resolutions $0<r_j\le\infty$, writing $R=\operatorname{diag}(r_j)$,

$$N\succeq c^2 R^{-1}+(K-F)R(K-F)^T. \tag{2}$$

An infinite resolution is allowed only on a zero column of $K-F$; both contributions from that site then vanish.

3. One round of sitewise measurements, broadcast and local operations implements **on every input** the channel consisting of the shear $p\mapsto p+Kx$ followed by independent-of-input centered Gaussian momentum kicks of covariance $N$ (potentially correlated between sites).

In particular (2) is necessary for *any* separability-preserving model matching (1), and enough for an LOCC realization of the Gaussian target. Covariance agreement does not identify an arbitrary non-Gaussian channel.

### Necessity, including closure

For a finite mixture of products the covariance is the direct sum (in site order) of the averaged local covariances plus the positive semidefinite covariance of conditional means. Each local matrix $\left(\begin{smallmatrix}a&b\\b&d\end{smallmatrix}\right)$ obeys the uncertainty inequality by positivity of the centered quadrature Gram matrix. To extend this argument to the closed hull, let $P_m$ retain levels $0,\ldots,m$ of a fixed oscillator at each site.

**Closure.** For a product cutoff $P_m$, the success probability tends to one; normalize only once it is positive. At fixed cutoff the unnormalized local filter is trace-norm continuous. Applied to finite mixtures, normalization simply reweights surviving products by their success probabilities. Their finite-dimensional convex hull is compact, so the normalized limit is separable. Use the original oscillator quadratures on embedded states, not a truncated CCR. With $H=1+\sum_j a_j^\dagger a_j$, finite moments give finite energy in fixed oscillator units. Since $[H,P_m]=0$, the tail is a positive summable number-basis tail, even if $[\rho,P_m]\ne0$. In quadratic-form notation,

$$\|Q(1-P_m)\sqrt\rho\|_2^2\le C\|H^{1/2}(1-P_m)\sqrt\rho\|_2^2=C\operatorname{Tr}\rho H(1-P_m)\to0.$$

Pair $Q_iP_m\sqrt\rho$ with $Q_jP_m\sqrt\rho$ in Hilbert–Schmidt space, take real parts and divide by the success probability. Replacing one quadrature by identity gives first moments. This avoids assuming an operator product $Q_iQ_j\rho$ is trace class. Trace-norm convergence alone would not work.

Conditional means contribute PSD covariance. Averaged local Gram matrices have off-diagonal $b+ic$ and $ad-b^2\ge c^2$. Domination bounds $a,d$ uniformly on the convergent tail, hence also $b$; $a\ge c^2/d$ precludes a singular limit. Extract all blocks together, then lower each $d$ to $(b^2+c^2)/a$. No Gaussianity is used.

$$V\succeq\begin{pmatrix}A&AF\\FA&FAF+c^2A^{-1}\end{pmatrix},\qquad 0<A\le S,$$

Here $A=\operatorname{diag}(a_j)$ and $F=\operatorname{diag}(b_j/a_j)$. Apply $p\mapsto p-Kx$ to the difference in this inequality. With $B=K-F$ the sheared difference is

$$\begin{pmatrix}S-A&AB^T\\BA&N+c^2(S^{-1}-A^{-1})-BAB^T\end{pmatrix}.$$

A zero diagonal in a PSD matrix forces the entire row and column to vanish; thus $a_j=s_j$ implies $Be_j=0$. Thus the range condition holds for the Schur complement with Moore–Penrose inverse $(S-A)^+$. Subtract $BA(S-A)^+AB^T$; on active indices $a+a^2/(s-a)=as/(s-a)=r$ and $1/a-1/s=1/r$. On inactive indices both costs vanish by convention. Conversely $a=sr/(s+r)$ with limit $s$. This verifies (2), including isolated sites.

### Attainment as a channel

Each active site measures position with Kraus density $M_y=(2\pi r)^{-1/4}\exp[-(y-x)^2/(4r)]$; integrating $M_y^\dagger M_y$ gives identity. Broadcast results $y$, omitting inactive sites. Apply the product phase $\exp[i(x^TFx/2+x^T B y)/\hbar]$. For matrix elements between position vectors $u,v$ put $m=(u+v)/2$, $d=u-v$. The product of the two measurement factors is a normal density in $y$ of mean $m$ and covariance $R$ on active sites times $\exp[-d^TR^{-1}d/8]$. Integrating the phase by the Gaussian characteristic function gives

$$\exp[i d^T K m/\hbar]\exp[-d^T(c^2R^{-1}+BRB^T)d/(2\hbar^2)].$$

Symmetry of $K$ turns the first factor into the kernel multiplier of $\exp[i x^TKx/(2\hbar)]$; the second is a Gaussian kick. Add shared classical Gaussian kicks with the PSD slack in (2), using a square root even for singular slack. This proves 2 implies 3. Acting on the product probe yields (1) and a mixture of products, proving 3 implies 1.

For rigor, first test rank-one smooth compactly supported kernels against such vectors (integrability follows from the normalized overlaps). Extend by linearity and trace-norm density using boundedness of both channels. Continuous-outcome mixtures of product states belong to the closed convex hull.

## Theorem 2 — Sharp correlated-weight discriminator

For real symmetric $W\succ0$, let $k_j=Ke_j$, $w_j=W_{jj}$ and $q_j=k_j^TWk_j-(e_j^TWk_j)^2/w_j$. Then

$$\boxed{\min\operatorname{tr}(WN)=\hbar\sum_j\sqrt{w_j q_j}.} \tag{3}$$

Indeed the cost in (2) is a sum of $c^2 w_j/r_j+r_j[q_j+w_j(f_j-e_j^TWk_j/w_j)^2]$. Choose $f_j=e_j^TWk_j/w_j$; subtracting $2c\sqrt{w_jq_j}$ leaves the square $(c\sqrt{w_j/r_j}-\sqrt{r_jq_j})^2$. Equality requires zero slack and $r_j=c\sqrt{w_j/q_j}$ for active columns. If $q_j=0$, positive definiteness makes $k_j$ parallel to $e_j$; omit its measurement. This covers $n=1$, isolated sites and arbitrary diagonal local shears. The minimizing noise matrix is unique for this weight. For diagonal weights the right side is $\hbar\sum_j\sqrt{w_j\sum_{i\ne j}w_i K_{ij}^2}$. A single record can drive many recipients; adding separate optimal pair costs overcounts.

**Independent tilted variance witness (Hyllus–Eisert method).** Put $L=K+(K-F)RS^{-1}$ at these optimal parameters, interpreting inactive correction columns as zero. Test the positive observable matrix $Z=(-L,I)^TW(-L,I)$. At site $j$ its block has entries $f_j^2w_j+(1+r_j/s_j)^2q_j,-f_jw_j,w_j$ (omit the $q_j$ term if inactive). Each local covariance costs at least $2c\sqrt{\det Z_j}$ by the two-dimensional trace–determinant inequality. Meanwhile (1) gives

$$\operatorname{tr}(ZV)=\operatorname{tr}(WN)+\sum_j c^2w_j/s_j+\sum_{j\,\mathrm{active}}r_j^2q_j/s_j.$$

On active sites $r_j^2q_j=c^2w_j$, so the width-dependent terms cancel. On isolated sites the block bound alone loses the baseline: instead use the local variance $a_j\le s_j$ to bound $w_j\operatorname{Var}(p_j-f_jx_j)\ge w_jc^2/s_j$ for the averaged local block. This recovers (3) without the Schur elimination.

## Theorem 3 — Common target, separate protocols for every bipartition

Consider $K=\kappa(J-I)$, $J$ all ones, $n\ge2$, $\kappa\ne0$. Local diagonal changes are free. Measure noise in units $\hbar|\kappa|$. Full sitewise minimum mean diagonal noise is $\sqrt{n-1}$ by (3). Now allow **a different LOCC protocol for each bipartition**, arbitrary joint operations within either group. The minimum mean diagonal noise of a single Gaussian target simulable on every such split is

$$\boxed{\frac{2}{n}\sqrt{(n-1)\lfloor n^2/4\rfloor}.} \tag{4}$$

**Proof.** Across a split let $T$ be diagonal signs on momenta. For any state separable on this cut, $V+ic\left(\begin{smallmatrix}0&T\\-T&0\end{smallmatrix}\right)\succeq0$: each group obeys the Gram inequality or its conjugate; add covariance of means and use the cutoff argument. Eliminate $S$ as above to get $N+ic(TK-KT)\succeq0$ in physical units.

Indeed, undoing the shear gives off-diagonal blocks $icT,-icT$ and adds $ic(TK-KT)$ to the momentum block. The Schur subtraction $c^2TS^{-1}T=c^2S^{-1}$ removes the probe baseline.

For fixed signs $T_0$ use the inequality for $P^TT_0P$ before conjugating by permutation $P$. Since $PKP^T=K$, all conjugated noises are feasible at $T_0$. Averaging these noises preserves trace and every cut constraint. Diagonal shears drop out of the commutator. Write $a,b=n-a$ for the two group sizes.

In units $\hbar|\kappa|$, permutation invariance makes the average $uI+(v-u)J/n$ with nonnegative eigenvalues $u$ (relative) and $v$ (common). The normalized group indicators span the common vector with coordinates $(\sqrt{a/n},\sqrt{b/n})$ and its orthogonal relative vector. Thus the real compression has determinant $uv$; the commutator contributes $2\kappa\sqrt{ab}$ before multiplication by $ic$. The Hermitian determinant is $uv-ab$. All other modes see $u$. Hence $uv\ge M=\lfloor n^2/4\rfloor$ and AM–GM gives $((n-1)u+v)/n\ge2\sqrt{(n-1)M}/n$, attained for $v=(n-1)u$, $uv=M$.

For sufficiency take this very noise. Within each group rotate positions and momenta by the same orthogonal matrix to isolate its uniform coordinate (a local change of variables); implement all within-group shears locally. Relative modes need only independent kicks. In physical units let the two uniform modes have cross gain $g=\kappa\sqrt{ab}$ and desired noise block $D=\left(\begin{smallmatrix}A&C\\C&B\end{smallmatrix}\right)$, $\det D\ge\hbar^2 g^2$. Scale $D$ down by $\hbar |g|/\sqrt{\det D}$ and add the PSD remainder later. Reuse $A,B,C$ for the scaled entries. In (2) for the pure cross shear choose

$$R=\operatorname{diag}(B,A)/(2g^2),\qquad F=\operatorname{diag}(-gC/B,-gC/A).$$

The off-diagonal is $C/2+C/2$; the first diagonal is $A/2+(C^2+\hbar^2 g^2)/(2B)=A$, and similarly for $B$. This implements the same Gaussian target for every cut. No sufficiency of partial transpose in general dimensions was assumed.

For even $n$ these two trace minima coincide; for odd $n\ge3$ their ratio (cutwise/full) is $\sqrt{1-1/n^2}<1$. For **three sites** the dimensionless target $N/(\hbar|\kappa|)=I+J/3$ has mean $4/3<\sqrt2$. It admits an explicit protocol across each split but cannot be simulated by a single fully local protocol. The output is not fully separable, yet separable on every split; this is **not** genuine multipartite entanglement in the sense of excluding biseparable mixtures. Equal all-to-all coupling for general $n$ is an algebraic family, not a claim that arbitrary regular simplices fit in three spatial dimensions.

## Newtonian pulse and measurement

- Three equal masses $m$ at the vertices of a planar equilateral triangle of side $d$, with displacements normal to the plane, have pair potential $-Gm^2/\sqrt{d^2+(x_i-x_j)^2}$. Its quadratic term is $Gm^2(x_i-x_j)^2/(2d^3)$. In the frozen-position quadratic pulse of duration $\tau$, $\kappa=Gm^2\tau/d^3$ and $K_{ii}=-2\kappa$. Thus the mean excess momentum variance must be at least $\sqrt2\hbar Gm^2\tau/d^3$ for full locality. The ideal coherent shear predicts zero. For equal masses divide by $2m$ for excess kinetic energy per site relative to that shear. This is not a model-independent steady heating rate.
- Reconstruct $S$, $\operatorname{Cov}(p,x)$ and $\operatorname{Cov}(p)$ by local quadrature settings on repeated preparations (same-site symmetrized cross terms follow by polarization of the variance). Check (1) independently of the noise threshold. With uncertain calibration, exclude locality only if no admissible covariance and gain within joint error bars satisfies the null; exact equalities cannot simply be presumed. Free motion, higher multipoles, other forces and probe impurity need separate controls. No experimental feasibility claim.

## Prior work and conventions

The contribution is the combination of the finite-probe equivalence, its sharp weighted cost and the optimized parity gap. Both the two-body determinant and many-body broadcast feedback are prior results. Identifiers below specify arXiv versions.

| Source | Specific overlap and limit |
|---|---|
| Werner–Wolf, quant-ph/0009118v1, Props. 1–2 | Local covariance domination, Gaussian converse and PPT framework.  |
| Giedke et al., quant-ph/0103137v2, Thm. 2′, classes 4–5 | Three-party domination and earlier all-splits-but-not-full states.  |
| Giedke–Cirac, quant-ph/0204085v4, discussion of Gaussian LOCC after deterministic operations | Separability of the associated Gaussian operation state and correlated displacements. That state is not the single unassisted product probe in (1). |
| Hyllus–Eisert, quant-ph/0510077v3, Eqs. (23), (106)–(107), Prop. 1 | SDP and local symplectic-trace witnesses. The tilted check specializes this construction. |
| Kafri–Taylor–Milburn, 1401.0946v1, (14)–(15) | Two oscillators, reciprocal imprecision/backaction optimization. |
| Tilloy–Diósi, 1509.08705v2, (23), discussion and appendix | Density monitoring, feedback and minimum decoherence; not necessarily site-local instruments. |
| Oppenheim et al., 2203.01982v1, (20), (23), (25) | Generalized inverse and support in a hybrid diffusion/decoherence inequality; classical diffusion is not finite output $N$. |
| Lami–Pedernales–Plenio, 2302.03075v3, Thms. 7, 12 | LOCC simulation fidelity and short-time bounds, not this calibrated variance objective. |
| Fabiano–Fujita–Matsumura–Carney, 2603.26075v2, (21), (25)–(26), App. B (B1)–(B3) | Two-object covariance evolution, correlated noise and non-Gaussian dynamics. Squaring (25) for nonnegative rates gives the entangling side $\Gamma_1\Gamma_2-\Gamma_{12}^2<4g^2$ in their units. Two-body determinant structure is prior art. |
| Miki et al., 2611.17642v1, Sec. IV, (60), (92), App. A (A1)–(A4) | Two-object local ancilla uncertainty gives $S_{AA}S_{BB}-\lvert S_{AB}\rvert^2\ge4\hbar^2K_{AB}^2$ in single-sided spectra. For white noise in the corresponding convention $N=S\tau/2$ and impulse gain $K_{AB}\tau$ recover the pair determinant. General colored spectra require pulse filtering. |

Additional close precedents: 1404.3214v2 Eq. (5) already couples one lattice record to a sum of recipients with reciprocal noise costs; Khosla–Nimmrichter 1812.03118v1 Eq. (2) and App. C already use many-body Gaussian position monitoring, conditional kicks and a small-displacement expansion.
