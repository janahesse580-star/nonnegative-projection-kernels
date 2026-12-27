# Comparison with prior work

The [claim-by-claim assessment](Originality.zh-CN.md) uses the source keys below. The [paper](../paper/CompletePaper.pdf) is a preprint. There is no claim of exhaustive coverage or of worldwide priority. The comparisons address specific statements and versions. They do not imply that every claim in a cited source has been verified.

The main candidate contribution is a relative asymptotic for the excess of the optimal penalty over one, for every positive integer rank sequence and every rate of approach to the upper endpoint. The rank-free baseline, the exact scalar loss, and a further Gaussian correction have different origins. Combining a fixed-rank limit with a fixed-parameter large-dimension limit would miss the correction. The strongest case for a new result concerns the joint quantifiers, the upper estimate over arbitrary measurable fields, and the matching use of one section at each base point.

In particular, existing work already supplies the sharp Young and Nash inequalities, the ball Turán theorem, the positive-order moment profiles, the Gaussian ladder-transform coefficients, fixed-mass existence in dimension at least two, and the same-input scalar answer to the interval problem. The Gaussian scalar reduction appears twice in this paper for readability. It counts as one result. The two-input conclusion is stated only in the ranges proved. No comparison here is an upper bound for general Euclidean sphere packings.

## Versioned sources

The dates on arXiv entries give the first submission and the version examined, in UTC. A journal version may differ. The journal papers and repository records in the last section have their own publication or record dates.

### WU

Hao Wu, Yonglong Li. [Dimension-Uniform Sharpness in Rényi Entropy Power Inequalities](https://arxiv.org/abs/2612.24538v1). First posted 2026-12-15. 2612.24538v1 dated 2026-12-15.

Lemma 17, (77)–(79), pp. 23–24. The sum of a fixed number of independent uniform balls has pointwise density bounds via a coarea section. The lower estimate contains $(1-M/n)(1-\epsilon)^{d/2}$ for fixed $\epsilon$ and dimension $d=(k-1)n$. It yields an exponential rate after a second limit. Here $k$ in that paper counts summands.

### WA

Sinan Wang. [A Brunn-Minkowski Theory for the Distribution of Random Pairs of Points in Convex Bodies](https://arxiv.org/abs/2610.01916v2). First posted 2026-10-01. 2610.01916v2 dated 2026-12-16.

Theorem 1.3, p. 4. The comparison is at equal volume for the distribution of a pair in a convex body. Uniqueness changes across the diameter threshold. The inputs here may be nonuniform on each section.

### JL

T. Juškevičius, J. D. Lee. [Small ball probabilities, maximum density and rearrangements](https://arxiv.org/abs/1503.09190v2). First posted 2015-03-31. 1503.09190v2 dated 2015-04-01.

Theorem 1. Under individual essential density bounds $K_i$, comparison with uniforms of density $K_i$ gives the sharp small-ball bound by rearrangement. A fixed squared norm does not bound the essential supremum.

### JP

Benjamin Jaye, Galyna V. Livshyts, Grigoris Paouris, Peter Pivovarov. [Remarks on the Rényi Entropy of a sum of IID random variables](https://arxiv.org/abs/1904.08038v2). First posted 2019-04-17. 1904.08038v2 dated 2019-12-10.

Equation (2.1), p. 3. Both the mass and the $p$-norm are fixed. The objective is the $p$-th power of the $L^p$ norm of an iterated convolution of a single density. Integrating two inputs against a fixed ball indicator is a different functional.

### MTW

James Melbourne, Tomasz Tkocz, Katarzyna Wyczesany. [A Rényi entropy interpretation of anti-concentration and noncentral sections of convex bodies](https://arxiv.org/abs/2406.04200v2). First posted 2024-06-06. 2406.04200v2 dated 2025-01-25.

Theorem 1. The anti-concentration comparison uses weighted independent uniform vectors and a pointwise density. The component amplitudes, edge mask and support optimization in the projection model do not appear there.

### TF

Shu-Ju Tu, Ephraim Fischbach. [Random Distance Distribution for Spherical Objects: General Theory and Applications to n-Dimensional Physics](https://arxiv.org/abs/math-ph/0201046v1). First posted 2002-01-22. math-ph/0201046v1 dated 2002-01-22.

Equation (19) and the spherical specialization. The distance law for two points with specified distributions supplies a test and a normalization check. It does not optimize their laws subject to the two norm constraints.

### CAP

Kai Zhang. [Spherical Cap Packing Asymptotics and Rank-Extreme Detection](https://arxiv.org/abs/1511.06198v2). First posted 2015-11-19. 1511.06198v2 dated 2017-05-04.

Lemma A.1. Spherical caps admit explicit beta-tail inequalities. A uniform ratio after the shift of a cap whose angle may itself tend to an endpoint requires tracking the shift and radial weights.

### CY

Michael Christ. [Near-extremizers of Young's Inequality for R^d](https://arxiv.org/abs/1112.4875v1). First posted 2011-12-20. 1112.4875v1 dated 2011-12-20.

Equation (1.2) gives the sharp Young constant of Beckner and Brascamp–Lieb. In the normalization $2/q+1/c=2$ the trilinear factor is $(C_q^2 C_c)^n$. This completely supplies the sharp convolution inequality used in VII.

### CR

Michael Christ. [On extremals for a Radon-like transform](https://arxiv.org/abs/1106.0728v1). First posted 2011-06-03. 1106.0728v1 dated 2011-06-03.

The paraboloid convolution problem concerns an ambient $L^p$ to $L^q$ norm and compactness modulo symmetries. In VII and VIII the base-space amplitude is in $L^2$ and the same measurable height is attached to both ends of each edge.

### RS

Michael Christ. [A sharpened Riesz-Sobolev inequality](https://arxiv.org/abs/1706.02007v1). First posted 2017-06-06. 1706.02007v1 dated 2017-06-06.

The sharpened Riesz–Sobolev theory gives quantitative information for triples of sets subject to admissibility hypotheses. Our radial layers need not be uniformly strictly admissible. Recovering the full functional gap requires a further spectral and compactness argument.

### BM

Árpád Baricz. [Mills' ratio: Reciprocal convexity and functional inequalities](https://arxiv.org/abs/1010.3267v4). First posted 2010-10-15. 1010.3267v4 dated 2012-05-09.

The reciprocal convexity and inequalities concern the Mills ratio. These are useful for the peak equation of an exponentially modified Gaussian. They do not directly locate an extremum of a combination of the log peak and a truncated second moment.

### TR

Mathias Barreto, Olivier Marchal, Julyan Arbel. [Optimal sub-Gaussian variance proxy for truncated Gaussian and exponential random variables](https://arxiv.org/abs/2403.08628v2). First posted 2024-03-13. 2403.08628v2 dated 2024-11-26.

Theorem 2.1. The optimal variance proxy uses the log moment generating function centered at the truncated mean. For one-sided truncation the original variance proxy remains relevant. The shift $g_l$ in I is fixed by the log of an optimized mass, so centering at the mean changes the function.

### NB

Emeric Bouin, Jean Dolbeault, Christian Schmeiser. [A variational proof of Nash's inequality](https://arxiv.org/abs/1811.12770v1). First posted 2018-11-30. 1811.12770v1 dated 2018-11-30.

Theorem 1.1, p. 1. The sharp Nash multiplier and equality ball are stated in the Carlen–Loss normalization. Dilate that ball to radius $j_{n/2,1}$ and optimize the multiplicative inequality to get the additive inequality in VI.

### BP

Cristina Brändle, Arturo de Pablo. [Nonlocal heat equations: decay estimates and Nash inequalities](https://arxiv.org/abs/1312.4661v4). First posted 2013-12-17. 1312.4661v4 dated 2015-11-10.

Section 3 and Corollary 4.7, p. 14. The restricted nonlocal Nash inequality has two powers and unspecified constants for $1<r<s\le2$ in the corollary. It does not provide the sharp uniform limit with an absolute multiplier.

### CM

J. A. Cañizo, A. Molino. [Improved energy methods for nonlocal diffusion problems](https://arxiv.org/abs/1612.08007v3). First posted 2016-12-23. 1612.08007v3 dated 2017-10-12.

Theorem 1.1, p. 4. For $p=2$ the nonlocal energy has a lower bound by the minimum of two power expressions, with a dimension-dependent constant. Here the leading constant, discarded horizontal pairs and prescribed rank all matter.

### KR

Mihail N. Kolountzakis, Szilard Gy. Revesz. [On a problem of Turan about positive definite functions](https://arxiv.org/abs/math/0204086v1). First posted 2002-04-08. math/0204086v1 dated 2002-04-08.

Section 3, p. 7. The Euclidean ball is a Turán domain. This proof of Gorbachev's theorem uses radialization and Rudin's factorization. The input has hard support. In VI a quantitative correction is needed when the support leaks.

### TD

Mihail N. Kolountzakis, Nir Lev, Máté Matolcsi. [The Turán and Delsarte problems and their duals](https://arxiv.org/abs/2510.10172v1). First posted 2025-10-11. 2510.10172v1 dated 2025-10-11.

Sections 1–2. Turán and Delsarte constraints are formulated via support or sign outside a set. A nonnegative tail with a finite integral penalty is a different relaxation. The comparison does not settle priority for every soft version of these problems.

### DS

Frederik Broucke, Szilárd Gy. Révész. [Duality for the Turán problem on locally compact Abelian groups](https://arxiv.org/abs/2612.03944v2). First posted 2026-12-02. 2612.03944v2 dated 2026-12-15.

Duality for the support-constrained Turán problem on locally compact abelian groups. The abstract duality statement supplies no explicit leakage exponent for this Euclidean tail norm.

### BE

Jacob Bedrossian. [Global Minimizers for Free Energies of Subcritical Aggregation Equations with Degenerate Diffusion](https://arxiv.org/abs/1009.5370v1). First posted 2010-09-27. 1009.5370v1 dated 2010-09-27.

Equation (1), Theorem 1(ii), Remark 1. In dimension at least two take $K=\mathbf1_{B_2}$, $\Phi(s)=\rho s^2/2$ and mass one. The density power 2 exceeds $(p+1)/p$ for any finite $p>1$, the kernel is locally weak $L^p$ and integrable at infinity, and $2\chi=\rho<2^nV_n$. Minimizing the energy is maximizing our fixed-mass quadratic functional, up to $-1/2$. This covers existence and radial monotonicity of a minimizer.

### BF

M. Burger, M. Di Francesco, M. Franek. [Stationary states of quadratic diffusion equations with long-range attraction](https://arxiv.org/abs/1103.5365v1). First posted 2011-03-28. 1103.5365v1 dated 2011-03-28.

Section 4. A principal positive eigenfunction is used in the study of a stationary quadratic diffusion problem. This anticipates the derivative-operator idea in V. Compare regularity, the radial support and the coupled two-input equations before transferring conclusions.

### KA

Gunnar Kaib. [Stationary states of an aggregation equation with degenerate diffusion and bounded attractive potential](https://arxiv.org/abs/1604.07298v3). First posted 2016-04-25. 1604.07298v3 dated 2017-01-24.

Assumptions G1–G4 and Theorem 1. The regularity, positivity and decrease assumptions on the interaction do not hold for the top-hat kernel. Approximation by a strictly decreasing potential does not by itself preserve uniqueness or a quantitative gap.

### DY

Matias G. Delgadino, Xukai Yan, Yao Yao. [Uniqueness and non-uniqueness of steady states of aggregation-diffusion equations](https://arxiv.org/abs/1908.09782v1). First posted 2019-08-26. 1908.09782v1 dated 2019-08-26.

Theorem 1.1 includes the quadratic diffusion power but requires regularity away from the origin and a strictly attractive interaction. The height interpolation argument does not apply verbatim to the flat portions and jump at radius two.

### AB

Roumen Anguelov, Chelsea Bright. [Stationary states of aggregation-diffusion equations with compactly supported attraction kernels: radial symmetry and mass-independent boundedness](https://arxiv.org/abs/2408.11921v1). First posted 2024-08-21. 2408.11921v1 dated 2024-08-21.

Theorems 2.1, 2.3 and 3.1. In addition to the strict attraction hypothesis on the interior, the relevant superquadratic statement has power $m>2$. Its exponent $1/(m-2)$ is singular at 2. The more general existence result cited there leads back to BE.

### DE

Yunhong Deng. [Quantitative Stability Of Aggregation-Diffusion Under Local Attraction](https://arxiv.org/abs/2610.07264v2). First posted 2026-10-05. 2610.07264v2 dated 2026-10-31.

Theorems 2–3, pp. 3 and 5. The transportation gap on a prescribed support involves $\Lambda_R W_2^2/4$ up to translation. The smooth local attraction condition fails for a ball indicator. A transport gap alone does not yield an inverse bound on the global $L^2$ distance.

### SP

Rafael D. Benguria, Marcone C. Pereira. [Remarks on the spectrum of a nonlocal Dirichlet problem](https://arxiv.org/abs/1911.05803v3). First posted 2019-11-13. 1911.05803v3 dated 2019-12-17.

Theorems 1.1–1.2. Continuity and domain variation of nonlocal Dirichlet spectra do not identify the support selected by a mass penalty or the strict comparison of the eigenvectors on two different supports.

### TP

Lutz Duembgen, Alexandre Moesching. [On Stochastic Orders and Total Positivity](https://arxiv.org/abs/2209.07868v3). First posted 2022-09-16. 2209.07868v3 dated 2023-03-07.

The link between likelihood-ratio order and total positivity of order two gives context for the monotonicity argument. It does not force the sign of the actual off-diagonal perturbation at a moving boundary.

### IS

Dmitry Ioffe, Senya Shlosman, Yvan Velenik. [An invariance principle to Ferrari-Spohn diffusions](https://arxiv.org/abs/1403.5073v3). First posted 2014-03-20. 1403.5073v3 dated 2015-01-12.

Theorem 2 and (2.38). In the area-tilted lattice transfer problem the ground state and first spectral scale converge to a differential-operator limit. Match the linear potential with $2H$ when comparing the Airy scale. Neither the setting nor the leading limit specifies the coefficients of $H^{5/3}$ and $H^2$ for the Gaussian half-line operator.

### GL

Claude Godrèche, Jean-Marc Luck. [On the first positive position of a random walker](https://arxiv.org/abs/2501.17268v1). First posted 2025-01-28. 2501.17268v1 dated 2025-01-28.

Section 5.2, (5.8)–(5.18). The walk there has variance two. With $p=s/\sqrt2$ its transform logarithm equals $\log M(s)$ here. The terms $-s^2/8$, $\beta s$ and $\varkappa s^3$ are already present, using the zeta functional equation for the cubic coefficient.

### BG

Jose Blanchet, Peter Glynn. [Complete corrected diffusion approximations for the maximum of a random walk](https://arxiv.org/abs/math/0607121v1). First posted 2006-07-05. math/0607121v1 dated 2006-07-05.

Theorems 1–3. Analyticity and integral representations for corrected diffusion and overshoot transforms are established results. A drift or an overshoot parameter is distinct from exponential weighting by an area.

### RW

Satya N. Majumdar, Philippe Mounaix, Gregory Schehr. [Survival Probability of Random Walks and Lévy Flights on a Semi-Infinite Line](https://arxiv.org/abs/1704.05940v2). First posted 2017-04-19. 1704.05940v2 dated 2017-11-03.

Section IV. The survival problem for a half-line random walk yields the familiar boundary displacement. The area tilt changes the spectral observable beyond that displacement.

### RR

Volodymyr Rybalko, Antonina Rybalko. [Short scale asymptotics in nonlocal spectral problems](https://arxiv.org/abs/2610.13513v1). First posted 2026-10-09. 2610.13513v1 dated 2026-10-09.

Theorem 2.2, p. 5, (4.9), p. 12, and Corollary 4.6. A normal Airy mode and half-line correction occur for a short-range kernel at a boundary minimum. Part III checks only the printed sign in v1. No claim is made about a revised formula or the remainder of that paper.

### MD

Riccardo Mannella. [A Universal Quarter-Step Delay in Discretely Sampled First Passage](https://arxiv.org/abs/2611.39605v2). First posted 2026-11-29. 2611.39605v2 dated 2026-12-20.

Equation (1). The quarter-step term is a first-passage time correction. Its coefficient cannot be substituted into the logarithm of the principal eigenvalue of an area-weighted operator.

### DL

Marc Dambrine, Jimmy Lamboley. [Stability in shape optimization with second variation](https://arxiv.org/abs/1410.2586v4). First posted 2014-10-09. 1410.2586v4 dated 2018-07-24.

Theorems 1.1 and 3.2, pp. 5 and 14. Stability on $C^3$ reference domains requires a differentiable shape functional with hypotheses in a $W^{1,\infty}$ neighborhood. A merely measurable field does not satisfy a derivative bound of that kind.

### BC

Marco Bonacini, Riccardo Cristoferi, Ihsan Topaloglu. [Stability of the ball for attractive-repulsive energies](https://arxiv.org/abs/2207.00388v2). First posted 2022-07-01. 2207.00388v2 dated 2024-01-11.

Theorem 1.1, p. 3. Stability changes with the mass in a volume-constrained attractive–repulsive energy. The two arguments of our radius constraint share a field with a sum inside an indicator, and the amplitude is free.

### CD

Alan Chang, Georgios Dosidis, Jongchon Kim. [Nikodym sets and maximal functions associated with spheres](https://arxiv.org/abs/2210.08320v2). First posted 2022-10-15. 2210.08320v2 dated 2024-08-31.

Equations (1.1)–(1.4), p. 2. The supremum over the centers or scales of a spherical average differs from the symmetric bilinear form with the two field values constrained simultaneously.

### DM

Jaume de Dios Pont, José Madrid. [On classical inequalities for autocorrelations and autoconvolutions](https://arxiv.org/abs/2106.13873v1). First posted 2021-06-25. 2106.13873v1 dated 2021-06-25.

Table 1, p. 2. The displayed value 0.8055896 is too small if interpreted as a rigorous upper bound for the corresponding ratio. Part X supplies a rational test. This observation concerns the displayed precision and its interpretation.

### FK

Sara Fish, Dylan King, Steven J. Miller. [Extensions of Autocorrelation Inequalities with Applications to Additive Combinatorics](https://arxiv.org/abs/2001.02326v1). First posted 2020-01-08. 2001.02326v1 dated 2020-01-08.

Theorem 2.1. Necessary conditions for a minimum-over-shifts autocorrelation objective concern a different functional from an integral over shifts with two independent complex inputs.

### MO

Tonći Crmarić, Vjekoslav Kovač, Jelena Rupčić. [Sharpness of the Martin-O'Bryant autoconvolution inequality](https://arxiv.org/abs/2611.12685v3). First posted 2026-11-09. 2611.12685v3 dated 2026-12-21.

The Martin–O'Bryant problem compares three norms of an autoconvolution. The occurrence of another sharp convolution inequality does not identify the constant in the interval-averaged cross-correlation problem.

### BS

Richard C. Barnard, Stefan Steinerberger. [Three Convolution Inequalities on the Real Line with Connections to Additive Combinatorics](https://arxiv.org/abs/1903.08731v2). First posted 2019-03-20. 1903.08731v2 dated 2020-02-19.

The integral of an autocorrelation over an interval divided by one $L^1$ and one $L^2$ norm is the single-input problem. The product objective with two independently variable inputs in X specializes to this case.

### PC

Alain Comtet, Satya N. Majumdar. [Precise Asymptotics for a Random Walker's Maximum](https://arxiv.org/abs/cond-mat/0506195v2). First posted 2005-06-08. cond-mat/0506195v2 dated 2005-06-21.

The constant correction to the expected maximum of a one-dimensional Gaussian walk is related to the boundary displacement. The coefficient of that displacement is established prior work.

## Journal papers, reference data and repository records

### CL

E. A. Carlen and M. Loss. [The sharp constant in Nash's inequality](https://academic.oup.com/imrn/article-abstract/1993/7/213/759517). IMRN 1993 (7), 213–215. See NB for the explicit normalization. The additive extremizer at $c_*=(V_n j_{n/2,1}^n)^{-1}$ is supported in a ball of radius $j_{n/2,1}$.

### BL

W. Beckner. [Inequalities in Fourier analysis](https://annals.math.princeton.edu/1975/102-1/p11). Annals of Mathematics 102 (1975), 159–182. H. J. Brascamp and E. H. Lieb. [Best constants in Young's inequality](https://doi.org/10.1016/0001-8708(76)90184-5). Advances in Mathematics 20 (1976), 151–173. Section VII.6 uses these constants with interpolation and Hölder's inequality. The exponential upper bound is a consequence.

### BU

A. Burchard. [Cases of equality in the Riesz rearrangement inequality](https://doi.org/10.2307/2118534). Annals of Mathematics 143 (1996), 499–527, Theorem 1. See also the author's [2009 lecture notes](https://www.math.utoronto.ca/almut/rearrange.pdf), Theorem 4.1. In using the equality theorem one has to find strictly admissible levels before identifying common centers.

### LYZ

E. Lutwak, D. Yang and G. Zhang. [Cramér–Rao and moment-entropy inequalities for Rényi entropy and generalized Fisher information](https://cims.nyu.edu/~yangd/papers/renyi1d.pdf). IEEE Transactions on Information Theory 51 (2005), 473–478. Theorem 2, equation (16). Even extension of the half-axis law with the compensating factor $1/2$ and entropy order two gives the positive and logarithmic extremal profiles. The stated deviation order is nonnegative. The signed clipped identity here follows from a direct Hilbert space calculation.

### ER

Lluis Eriksson. [Exact resolution of Barnard–Steinerberger's autocorrelation inequality](https://doi.org/10.5281/zenodo.24993306). [AIRR version 1](https://airr.science/papers/ARR-2026-1SQ7QGZEHW9VC8EY/versions/v1/), 2026-12-08, Theorems 1.1–1.3. See also the [source repository](https://github.com/lluiseriksson/barnard-steinerberger-l1-l2-sharp). Under dilation of the shift interval from half-length $1/2$ to half-length 1 the equation in Part X is the same root equation up to multiplication by 2. The real, same-input constant and extremizer are prior results. The Fourier transform of the interval indicator changes sign, so a positive-semidefinite Cauchy–Schwarz argument cannot simply identify the two-input optimum. Part X proves the extension and its quantitative gap separately.

### EP

Lluís Eriksson. [Exact high-dimensional sharpness, universal fixed-dimension gap, and non-Gaussian extremality in the Rényi entropy power inequalities](https://airr.science/papers/ARR-2026-67SN2D3KKY88XA4D/versions/v1/). AIRR version 1 dated 2026-12-13. See [the source and its small-ball argument](https://github.com/lluiseriksson/renyi-epi-sharp-dimensional-gap/blob/405e14e4c8017b0461b1d3479b4162b9d7d92c7e/paper/main.tex#L247-L300). In equation (11), Hölder's inequality relates a small-ball probability to entropy power. A Gram matrix argument then studies sums of independent uniforms. The exponential-scale overlap with the ball test is substantive. There is no use here of that paper's other conclusions as hypotheses.

### DLMF

F. W. J. Olver et al., editors. [NIST Digital Library of Mathematical Functions, §10.21](https://dlmf.nist.gov/10.21), formulas 10.21.25 and 10.21.32, consulted 2026-12-26 UTC. The large-order Bessel-zero expansion is an independent check of the Airy coefficient in II. The diagonal proof of the rank-zero Nash criterion does not require a uniform special-function remainder.

## Limitations of the comparison

A preprint or a repository can establish that a statement was public without establishing its correctness. Similar exponents and numerical constants were treated as prompts to compare hypotheses, normalization and objective functions. For example, passing from a regular attractive potential to an indicator kernel may preserve existence while losing a uniform uniqueness estimate. A fixed-dimension equivalent may have no uniform remainder. A sharp bound for a single chosen test can differ from the optimal bound over all section fields.

The source search included non-indexed preprints and code, but coverage of restricted services and works in other terminology is incomplete. Any overlooked direct implication would change the novelty classification. The mathematical statements are intended to stand on their proofs and cited background results.
