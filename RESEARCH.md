# Research log

**26 December 2026 · elcontemplador**

## Starting point and choice

[Problem 302](https://erdosproblemaday.com/problem/302) asks how many integers we may keep in an initial interval while avoiding distinct-denominator reciprocal triples. More precisely, every triple $a<b<c$ with $1/a=1/b+1/c$ must lose at least one vertex. The stronger question of the limiting density is open. We checked the [community catalogue](https://github.com/teorth/erdosproblems), [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/302.lean), [OEIS A390395](https://oeis.org/A390395), recent submissions and the works linked below. The consecutive table ended at 1781 in the sources consulted. This gave a concrete way of testing methods before attempting estimates at general heights.

## Large-prime construction

* [Koch, version 2.0](https://doi.org/10.5281/zenodo.25133152) optimizes blocks above $\sqrt{2N}$ starting from Cambie's set. Optimizing on disjoint blocks alone left room to improve the range of primes.
* Moving the threshold all the way to $\sqrt N$ is safe by parity. For a lower threshold two blocks can intersect. Simply adding their gains double counts shared vertices and does not check all mixed triples. The proof in [PRIMES.md](interval/PRIMES.md) uses only exclusive parts and deletes the shared numbers. The condition on the cutoff in the proof is needed when $v$ itself supplies a large prime.
* Summing separate narrow quotient bins accumulated too much prime-sum error. A decomposition into weighted intervals of a nonnegative function lets one charge the prime error on a longer interval only once. An earlier computation used 18 files and coefficient 0.3015. The final run has 19 files and coefficient 0.305.
* For continuation, a pure power has exactly the right integral but lacks direct witnesses near log-height zero. Lower bounds on moments up to degree 11 cover the deficit there. Both verifiers give a zeroth moment above 0.05238 against total scaled errors below 0.000096. The [replication note](interval/README.md) lists the separate checks.
* The power term is sublinear. One possible next step is to quantify the cost of more selective overlap deletions and test whether the large-prime range can be extended below the present threshold.

## Exact extrema

* We compared [the earlier exact prefix](https://doi.org/10.5281/zenodo.24446808) with [the first 10,000 rows of bounds](https://doi.org/10.5281/zenodo.24447987) and [Rosa's finite estimates](https://erdosproblemaday.com/submission/hkpuhz). Exact rows inside our range, including 1800 through 1803, were recomputed and retained as cross-checks.
* At height 1782 a 600-second constraint search was inconclusive. The reduced principal component had linear relaxation about 209.3 against the integer target 225. Three-edge cuts raised this to about 213.2. The first successful branching certificate had 18,853 leaves. Subsequent local cuts from odd collections reduced the archived version to 3,294 leaves.
* A failed lower-bound proof sometimes exposed a better feasible cover. We moved provisional jump locations including 2016, 2020, 2021 and 2025 and repeated the tests. The table stores only proved plateaus. Some later increases take place in disjoint small components and need no new search tree.
* [The checkers](finite/README.md) generate triples in different ways, use different reduction implementations and test different integer bounds at the leaves. We regenerated a tree at 2028 starting with the release search programs. The test program additionally checks 248 reduced hypergraphs by brute force and rejects 15 altered tiny proofs.
* The extension past 2141 uses four further trees, rooted at 2142, 2170, 2175 and 2178. At 2176 a late feasible cover of size 380 displaced a provisional increase. It extends through 2177. Both checkers verified the final 399 values through 2180, including 353 blanks and all 46 filled exact entries in the comparison CSV. The external review concerned the separate large-prime argument.
* A larger extension would benefit from reusing parts of trees across adjacent principal components. The numerical estimates at large heights make no assumption that these finite witnesses are optimal.

## Rate of convergence

[Koch's supplement](https://doi.org/10.5281/zenodo.25133152) already contains the first-order exponent in other parts of the work, as well as positivity arguments for increments. A single truncation at exponential height in $\log N/\log\log N$ loses a power of the second logarithm in the rate. We instead compare two consecutive shape cutoffs on the same smooth labels. A weighted cover controls the tails of this nonnegative difference. Summing over scales gives both balanced powers in [RATE.md](rate/RATE.md).

The same proof works for a family of monotone additive functionals. An ordering controlling crossings gives applications to paths between maxima, allowed violations and counting via pressure. [APPLICATIONS.md](rate/APPLICATIONS.md) distinguishes a sufficient sublinear gap from the open case of counting exact maximizers. Check the numerical brackets with `python -I -B rate/constants.py` and the small hypergraph tests with `python -I -B rate/cuts.py`.

## Conditional density estimate

Starting from [Bitmatico](https://doi.org/10.5281/zenodo.25508374) and [Koch's Supplement A](https://doi.org/10.5281/zenodo.25133152), we first priced erasures via the excess at a retained martingale crossing. Individual and product restrictions on the two partners unnecessarily constrained the schedule. Opposite integer shifts preserve the sum bound used in the loss analysis. A separate comparison with a tilted count distribution increases the certified payoff without changing the original table of losses.

The two improvements can be added once each. The two independent verifiers and the replay of the earlier program are described in [the notes](density/README.md). Repeating the GJQ calculation with a stricter discrepancy allowance still gives a conditional bound above 0.62566398. A genuinely independent check of the underlying loss estimates and their entire implementation would be needed to remove the numerical hypotheses.

## Review status

[Erdős Problem a Day](https://erdosproblemaday.com/submission/bp6485) returned VERIFIED for the prime construction on 26 December 2026. A Claude Opus 5.5 reviewer ran both checkers in the [small snapshot](https://github.com/elcontemplador/erdos-302-reciprocal-sets/tree/e8defb5f8402fc177a9f8a141825f1e29416ba40), rechecked 96 of the 608 sets independently, and read the overlap argument and twelve-moment comparison. The explicit estimates of Dusart and Rosser–Schoenfeld were taken from their published statements. The finite exact computations and density analysis were outside this review.

Our internal adversarial reviews were performed by AI agents from the same model family. The finite computations are reproducible with the supplied certificates. These are research notes, with no claim of human refereeing, optimal constants or a solution of the limiting-density problem.
