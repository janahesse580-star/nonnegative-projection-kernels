# Which parts are formalized?

These files accompany Part I, Appendix A of the [preprint](../paper/CompletePaper.pdf). They check the arithmetic of the compact curvature certificate and several algebraic reductions. The uniqueness theorem also needs analysis outside this formalization.

## Reproduce with Lean 4.37.0

Use the [specified Lean toolchain](lean-toolchain). The [integer computation](IntegerChecks.lean) uses only the Lean prelude. From this directory, run

~~~sh
lean -j 2 -T 9000000 -M 3200 IntegerChecks.lean
python -B check.py --core
~~~

The second command repeats that compilation, compares the encoded endpoints and test labels against the [rational table](../results/curvature-cover.tsv), and inspects all 14 requested axiom reports. For both modules use a working copy of this directory with its sibling results directory. Mathlib is pinned to [b19a33db](https://github.com/leanprover-community/mathlib4/tree/b19a33db3379b26e9dd8e640ee93c4f0548fca0a).

~~~sh
lake update
lake exe cache get
python -B check.py
~~~

If the pinned modules are already available on `LEAN_PATH`, `python -B check.py --direct` uses those compiled dependencies without invoking Lake. This was the method used for the [recorded check](verification.txt). The validator treats compiler warnings, missing reports and unexpected dependencies as failures. On Windows, select Lean 4.37.0 on the executable search path if multiple installations are available.

## Integer reduction

[IntegerChecks.lean](IntegerChecks.lean) has no external imports. All numerical reductions use `decide +kernel`. The 14 reported roots, including the proofs they use, have empty axiom lists.

1. `expRemainder` and `logRemainder` prove the finite inequalities invoked in the tail estimates. `rootLower` and `rootUpper` check the two integer square comparisons for an inverse square root against a Machin sum.
2. The computation works in units of $2^{-192}$. It adds positive and negative Taylor terms separately before subtraction. For the two endpoints of the $10^{-29}$ root interval it compares the positive and negative parts of the centered polynomial $P$ of Appendix A. `leftSign` and `rightSign` check the strict comparisons.
3. `tiltBin` checks the tilt. `coarseFails` proves that applying this evaluator directly to the entire root interval misses the target value bin. The interval is therefore subdivided into 16 pieces. `endpoints`, `coverCheck` and `valueBin` check the pieces and their strict comparisons with the original $10^{-26}$ bin. No decimal bound is relaxed.
4. `onBox` evaluates a different, completed-square form on the full compact partition. For the middle pair of cells it compares the derivative terms with $-p_1'>0$. The grid denominator is 1638400. Each of the 18 blocks proves increasing endpoints, the correct stopping point and every local comparison by reduction. `allBlocks` assembles the results. None of the stored margins is used as a premise. The numerical values of the Python margins may differ because rounding orders differ.
5. `fullCover` joins the blocks inside Lean, using `coversOfWalk` and `join`. Its quantification over left and right predicates accommodates any cut. For a point $t$ in the relevant interval, let $P(i)$ mean $i/1638400 \le t$ and $Q(j)$ mean $t \le j/1638400$. The conclusion locates an accepted cell containing that point, including at a join. The theorem is about cells accepted by the implemented Boolean evaluator.

## Algebra and remaining analytic obligations

[Curvature.lean](Curvature.lean) establishes nine identities or implications over an ordered field. These include the completed square, the cleared polynomial, the sign transfer, the expression for the slope after substituting the differential equations, and the positive derivative test at a hypothetical zero of the tail defect. The axiom reports use only `propext`, `Classical.choice` and `Quot.sound`.

The finite reductions do not prove that every integer operation encloses its real counterpart. In particular, the natural-number subtraction in the evaluator is for nonnegative quantities. Correct use of subtraction, denominator bounds, Machin's identity, the Taylor and logarithm remainders, the definitions and monotonicity of the Gaussian ratios, and the sign arguments on the unbounded intervals require the mathematical proof. The passage from these calculations to the real maximum, and all remaining parts of the paper, are outside this Lean check.
