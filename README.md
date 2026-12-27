# Sharp tail costs for nonnegative projection kernels

**janahesse580 · Preprint v1.0.0 · 27 December 2026 · Not peer reviewed**

[Read the paper](paper/CompletePaper.pdf) · [TeX source](paper/CompletePaper.tex) · [中文说明](README.zh-CN.md) · [中文研究总结](paper/Summary-zh.pdf) · [Versioned release](https://github.com/janahesse580-star/nonnegative-projection-kernels/releases/tag/v1.0.0)

How much of the mass of a nonnegative kernel must come from distant pairs? The answer can change even in its leading coefficient when the rank of an underlying projection is prescribed. For equal horizontal and normal dimensions, a natural scalar optimization misses a factor of $e^{-1/4}$ near the upper endpoint.

## The problem

Write $N=n+k$ with normal dimension $n$ and projection rank $k$. A kernel is a nonnegative mixture of products of two copies of a section function, multiplied by a horizontal factor depending on the projected pair. The factor equals one on the diagonal and lies between zero and $C$. The paper minimizes $K$ in

$$
M \le C(\lambda/2)^n V_N R^N D + K T_R .
$$

Here $M$ is the total mass, $D$ the diagonal integral, $T_R$ the mass of pairs at distance greater than $R$, and $V_N$ the volume of the Euclidean unit ball. [Part I, equations (1.1)–(1.2)](paper/CompletePaper.pdf#page=4) give the exact class and quantifiers. These results concern this kernel model. They give no determination of the optimal Euclidean sphere-packing density or its asymptotic exponent.

## Three results to check first

1. **Uniform relative loss.** Let $K_{n,k}$ be the fixed-rank optimum and $K_n$ the optimum uniform over ranks. Set $B=1-\lambda^2/4$, $\nu=nk/(n+k)$, $\alpha=B/(1-B)$ and $p=1-\alpha$. Along every sequence $n\to\infty$, $k\ge1$, $\lambda\to2^-$, [Theorem I.1.1](paper/CompletePaper.tex#L358) gives

$$
\frac{K_{n,k}-1}{K_n-1}\sim
\left(\frac{d_*}{c_{-p}}\right)^{p/\alpha}
\exp\left[-\frac{\nu}{n}\mathfrak C(B\sqrt{\nu})\right].
$$

The scalar $d_*$ is a one-dimensional maximum for the projection of a uniform ball point and $c_{-p}=\alpha^{\alpha/p}$. The exponential correction uses a truncated Gaussian second moment with variance convention $1/2$. All three quantities are defined immediately above the theorem. No limit of $k/n$ or bound on the speed of approach is assumed. For $k=n$ and $B\sqrt n\to0$ the correction tends to $e^{-1/4}$.

2. **Peak of the correction.** Theorem I.1.2 gives a unique maximum near $0.010631$, of height about $0.53956233$. The proof combines analytic tail bounds with strict comparisons on closed intervals. See the [integer certificate](code/curvature_integer.py), [shared partition](results/curvature-cover.tsv) and [partial Lean check](lean/README.md).
3. **Nash approximation.** The familiar fixed-dimensional formula is relatively accurate along the growing-dimensional positive-rank sequences exactly when $\nu B^{2/n}\to0$. At rank zero the criterion is $n^2 B\to0$. The absolute error statement in Theorem I.1.3 alone cannot give a relative estimate for a vanishing ratio.

Other parts address the half-line Gaussian operator and its Airy correction, spectral comparison of two supports, critical and supercritical transitions, stability for mixtures, prescribed section masses and variable radii. The document has a linked contents page and a proof guide. The ten parts use local theorem numbers.

## Evidence and attribution

| Question | Where to look |
|---|---|
| Which statements depend on which reductions? | [Proof dependencies](docs/Dependencies.zh-CN.md) and [adversarial checks](docs/Audit.zh-CN.md), in Chinese |
| How do related theorems differ? | [Comparison with prior work](docs/Related-work.md) and [claim-by-claim assessment](docs/Originality.zh-CN.md) |
| Which computations are rigorous? | [Methods and error controls](docs/Verification.md), [job table](docs/Tasks.tsv), [reference output](results) and [Lean scope](lean/README.md) |
| What remains open? | [Questions and limits](docs/Open-problems.zh-CN.md) |

The strongest candidate for a new result is the joint relative asymptotic over all positive ranks and approach rates. The classical sharp Young and Nash constants, several transform coefficients, and the real same-input interval constant have prior sources. The comparison separates inherited facts, direct consequences and proposed refinements. Worldwide priority has not been established.

## Reproduce

With Python 3.12 in a clean virtual environment, run the following from the project root.

~~~sh
python -B code/check_package.py
python -B -E -S code/curvature_integer.py
python -m pip install -r requirements.txt
python -B code/run_all.py --blas-threads 1 --exact-logs
python -B code/run_all.py --blas-threads 16 --exact-logs
~~~

The integer script needs only the standard library. Each full run covers 46 jobs and the two extra replays. The two profiles differ in the last digits of one floating-point table. Keep the selected profile fixed. See [verification](docs/Verification.md) for deliberate failures, platform differences, paper compilation, and which analytic estimates the certificates use. The optional [Lean files](lean) cover finite arithmetic, grid coverage and nine algebraic results. The analysis connecting these checks to the full theorems remains a mathematical proof in the paper.

## Authorship and AI use

janahesse580 initiated the project, set its problem and scope, and authorized this release. OpenAI Codex carried out the mathematical development and the literature comparisons, derived and checked proofs, wrote and ran verification programs, prepared the partial Lean checks and drafted the manuscript and documentation. The checks were conducted within the project. External peer review is still needed.

## Citation and reuse

Cite janahesse580, *Sharp tail costs for nonnegative projection kernels*, preprint v1.0.0 (2026), [versioned archive](https://github.com/janahesse580-star/nonnegative-projection-kernels/releases/tag/v1.0.0). See [CITATION.cff](CITATION.cff) and [release notes](CHANGELOG.md).

[Apache-2.0](LICENSE) covers the original software. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) covers the original paper, documentation, figures, tables and certificate data. See [NOTICE](NOTICE) for attribution and scope.
