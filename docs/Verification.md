# Reproducibility and numerical evidence

The [English paper](../paper/CompletePaper.pdf) supplies the analytic implications. The [job table](Tasks.tsv) gives the command, source, expected output and quick-mode status for every test. All inputs, including orders, precisions, negative controls and endpoint paths, are literals or deterministic loops in the corresponding source. There is no seed, external table, live data dependency or training step.

## Running the checks

Use a fresh CPython 3.12 environment. From the root of this release, with its interpreter active, run

~~~sh
python -m pip install -r requirements.txt
python -m pip check
python -B code/check_package.py
python -B -E -S code/check_threads.py --show
python -B code/run_all.py --blas-threads 1 --exact-logs
python -B code/run_all.py --blas-threads 16 --exact-logs
~~~

The manifest covers distributed files other than itself. Check it before editing. It detects changed or missing listed content. To verify provenance, compare the archive digest against a separately obtained release receipt. The driver checks the manifest again, launches fresh processes with UTF-8 output, and compares their text with the reference for the requested profile. Only line endings are normalized. A nonzero return code stops the run. With `--exact-logs` even an otherwise successful job fails the suite on a text discrepancy. Unpinned machines or BLAS builds can differ in the last digits. Preserve the discrepancy and examine the first differing row with `--only TASK --show`.

- `--quick` skips jobs 29, 30 and 41. These include the slowest certificate and fixed-mass checks. Quick mode is incomplete.
- `--only curvature_integer curvature_certificate curvature_centered` runs all three compact sign methods plus two replays. The replay is extra when both jobs 36 and 37 are selected.
- No third-party dependency is needed for `python -B -E -S code/curvature_integer.py`. Run `python -B -E code/replay_curvature.py` for the shared cover and add `--both` for the Arb replay after installing the dependencies. With `--emit` the script writes a regenerated partition to standard output.
- For an offline install, first use `python -m pip download --only-binary=:all: -r requirements.txt -d wheels` on a compatible machine. Install with `python -m pip install --no-index --find-links wheels -r requirements.txt`. Use the analogous procedure with `requirements-pdf.txt` for the optional PDF audit.

### Reference environment

Windows AMD64, CPython 3.12.16, mpmath 1.3.0, NumPy 2.3.5, SciPy 1.18.1, python-flint 0.9.0. The following digests identify the four platform-specific installation artifacts. They do not restrict installation on other platforms.

~~~text
mpmath-1.3.0-py3-none-any.whl a0b2b9fe80bbcd81a6647ff13108738cfb482d481d826cc0e02f5b35e5c88d2c
numpy-2.3.5-cp312-cp312-win_amd64.whl 86945f2ee6d10cdfd67bcb4069c1662dd711f7e2a4343db5cecec06b87cf31aa
python_flint-0.9.0-cp310-abi3-win_amd64.whl 8f1059536b7393e48b1444894c3b54ce1b961e4aa4a356e19217b26690f20db0
scipy-1.18.1-cp312-cp312-win_amd64.whl 5e4d44984abc0020154ea81b247adeddcc3ac5527b975ff798bd1ba0adc513c2
~~~

The two settings set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` before spawning. Some jobs make an additional local choice. The option specifies a request at import time, without guaranteeing a particular thread count in each kernel. Omitting it leaves that environment unchanged and uses the 16-thread reference. The only separate reference file is [the one-thread result for job 41](../results/mass_sections.blas1.txt). Select the profile in advance.

[Decimal comparison](../results/thread_comparison.txt) of the two job 41 logs finds 11 cells in 10 of 60 rows with differing printed values. Three measured logarithms differ by at most $10^{-12}$ and eight grid discrepancies by at most $10^{-11}$. Inputs and the printed error column agree. Both logs give maximum grid discrepancy 0.000001938 and maximum large-dimension profile error 0.0059927. The comparison checks both tables, their sample order, bounds and negative controls. Switching to a different reference after seeing the result invalidates a strict comparison.

### Observed runs of the distributed computational sources

Both presets were tested in fresh processes in an isolated environment containing the four pinned mathematical dependencies. Each preset exercised all the inputs, including the negative controls and the two partition replays. Elapsed times are observations from one machine.

| Requested threads | Strict text matches | Shared replays | Elapsed seconds |
|---:|---:|---:|---:|
| 1 | 46 / 46 | 2 / 2 | 448.912 |
| 16 | 46 / 46 | 2 / 2 | 435.284 |

The complete per-job outputs are in [results](../results). The additional [Lean log](../lean/verification.txt) lists the dependency reports for the finite checks and algebra. The independently rebuilt paper and companion matched all 174 rendered pages. With pypdfium2 5.13.0 and PDFium 153.0.7999.0 the pixel-buffer SHA-256 values at 108 dpi, in page order, were

~~~text
bf57515b43cf9d4beca4fed4cb43322cab3a53068c7a48f5138f24b3348a7421  CompletePaper (164 pages)
9e6506b5bdd02497921aab7fe94ed1f8ba05aa4bd6674b3472451a2af53b125f  Summary-zh (10 pages)
~~~

## What the checks establish

### Compact curvature certificate in Part I, Appendix A

The paper first treats the two exterior intervals analytically. On $[0,3]$ it reduces the proof to two strict signs and a derivative or monotonicity condition across the intervening interval. The small root bracket lies in that interval. A finite cover alone would say nothing about the exterior tail or the change of variables back to the curvature maximum.

| Method | Inputs and partition | Result |
|---|---|---|
| [Integer](../code/curvature_integer.py), 37 | Exact fractions for Machin's formula, outward square roots and integer endpoints in units $2^{-192}$. Taylor order 110. Cuts at $1.99$ and $2$. | [157, 1, 241 leaves](../results/curvature_integer.txt) |
| [Arb](../code/curvature_certificate.py), 36 | Real balls, 192 bits. Cuts at $127/64$ and $2$. | [169, 2, 293 leaves](../results/curvature_certificate.txt) |
| [Centered](../code/curvature_centered.py), 42 | Real balls, 256 bits. Different sign polynomial $P$, derivative on each whole box and a mean-value enclosure. Cuts at $1.99$ and $2$. | [57, 8, 69 leaves](../results/curvature_centered.txt) |
| [Shared replay](../code/replay_curvature.py) | Both of the first two evaluators on each leaf of the same [rational partition](../results/curvature-cover.tsv). Checks adjacency, signs, stored integer margins and deliberately corrupted data. | [204, 2, 293 leaves](../results/replay_curvature.txt) |

The bracket in $z$ starts at 1.99349599757176925657596787449 and has width $10^{-29}$. The tilt and maximum lie strictly between consecutive multiples of $10^{-26}$, with lower endpoints 0.01063099618631629487216963 and 0.53956232851052091025213391. The first method is self-contained integer arithmetic. The other two rely on Arb's outward enclosures. The replays share the evaluators. Job 38 supplies the drawing only.

### Further finite proofs

| Jobs | Mathematical input | Finite calculation and boundary of the claim |
|---|---|---|
| 1, 8, 9, 13, 46 | Parts VII–IX, threshold, moving radii and wave kernel | Rational Taylor inequalities, the hard-radius variation, 96 Bernstein coefficients for the plane and 50 rational shell tests. Job 46 rechecks the resummed planar margin directly on 35 intervals with 192-bit balls, a 36-term polynomial and a tail below $10^{-16}$. The last computation uses the monotone exponential bounds and Bessel estimate in Part IX. |
| 14 | Part V, finite profiles | Rational primal and dual residual bounds for eight dimensions use the full-space estimates of the paper. A small residual in a finite matrix would not suffice. The next coefficient in the table is numerical. |
| 19, 21 | Part X, interval correlation | 214 sign-certified bisections for the scalar equation. Separately, two exact integrations of an integer-height example give a quotient strictly above 0.8055898. These are logically separate from the stability proof. |
| 29, 30 | Part VII, four values at $\lambda=\sqrt{3/2}$ | The ball computation includes truncation, complex-ellipse bounds and tensor quadrature error. Order 40 at 160 bits agrees by interval overlap with order 48 at 192 bits for $m=32,128,512,2048$. The program must refuse an inconclusive order-8 run. The table certifies trial values only. |
| 44 | Part III, centered Gaussian identities | Exact rational arithmetic checks transform coefficients, cancellation at fourth order, the $-1/6$ coefficient and the compact-kernel example. The factorization, analytic continuation and residual bounds remain analytic prerequisites. |

### Diagnostics and tests designed to fail

| Jobs | Comparison |
|---|---|
| 2–7, 10–12 | Tail and angular integrals, actual trial sequences, moving cutoffs, Fourier multipliers and the two terms in a fixed-rank variation. Job 7 retains the discrepancy 0.003329 (rounded) at $m=k=262144$ along the $-1/4$ path. The terminal 0.003 test is applied at $m=2097152$ for all six paths. |
| 15–18, 20 | Distance-space tests of the two endpoints, separate grids for the finite spectra and cell overlap for interval correlation. The printed “FAIL” at $m=k=256,b=16$ in job 16 is required. The finite horizontal ratio is about 1.15341614 and misses the naive 0.15 cutoff. Removing this control causes an error. |
| 22–28, 43 | Physical two-support kernels, a separately discretized half-line operator, transform and moment checks, Airy scaling and endpoint transitions. Job 43 tests the sign identity by Laguerre quadrature at orders 140 and 200 for eight positive tilts. The analytic sign in Part IV also covers arbitrarily small displacements. |
| 31–35 | The normal and horizontal corrections along joint paths and the effect of deleting terms. Trial fields are admissible finite-dimensional inputs. Their values alone cannot imply an upper bound over arbitrary measurable fields. |
| 39–41, 45 | 72 positive-recurrence and 21 quadrature comparisons, 60 two-grid mass profiles and 48 odd-dimensional cap checks. Job 45 compares a finite binomial sum with a hypergeometric evaluation at $b=10^6,10^{120},10^{1200}$, using extra precision in the geometric subtraction. |

All orders and rejection criteria are in the [scripts](../code). Public logs include unsuccessful approximations that serve as negative controls. A match between two floating-point grids has no automatic status as a rigorous error bound.

## Rebuilding the two documents

Each TeX source in [paper](../paper) is standalone. No bibliography processor, figure file, private source or shell escape is required. The reference build used Tectonic 0.17.0+20260731. To populate the TeX cache on the first run, copy each source to a separate working directory and run `tectonic -X compile CompletePaper.tex` or `tectonic -X compile Summary-zh.tex` there. Avoid overwriting the distributed PDFs before comparison. With the cache ready, run from the distribution root

~~~sh
python -m pip install -r requirements-pdf.txt
python -B code/check_papers.py --inspect-only
python -B code/check_papers.py
~~~

The second check copies the two sources into new folders, compiles with the cache only, and verifies page counts, top-level destinations, links, embedded fonts, missing-character and reference warnings, and pixel agreement at 108 dpi. Its build directory is a sibling of the distribution by default. Use `--output` with a new directory outside it to choose a location. Different TeX bundles and PDF renderers can change pagination or rasterization. File hashes cover the distributed PDFs. Rendering agreement is a separate check.

## 中文复算要点

请先校验清单，再按上面的两条完整命令分别指定 1 和 16。两套配置的差别只涉及固定质量表的浮点末位，保留各自的日志。严格模式对文本差异返回失败。第 16 项的 FAIL 指一条会失效的有限样本近似，程序会核实这条反例仍然出现。第 36、37、42 项覆盖曲率函数解析证明中的紧区间。499 个共享小区间的两次重放检查相同分割，不能视为两份全新的解析证明。第 46 项给出另一条平面区间检验。完整的量词、归一化和解析前提见[证明依赖](Dependencies.zh-CN.md)与[审查报告](Audit.zh-CN.md)。
