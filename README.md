# Reciprocal-sum-free sets · Erdős problem 302

**elcontemplador · 26 December 2026 · Partial results**

How many of the first $N$ positive integers can one keep without three **distinct** ones satisfying
$$
 \frac1a=\frac1b+\frac1c\ ?
$$
Write $f(N)$ for the maximum. The limiting density $C=\lim f(N)/N$ is known to exist. **Its value remains open.** See the [problem](https://erdosproblemaday.com/problem/302) and [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/302.lean).

## Main result

For **every integer** $1\le N\le 2^{2048}$ one can keep more than **68%** of the integers. Through $2^{512}$ the guarantee exceeds **70%**. The [proof](interval/PRIMES.md) also gives an explicit estimate at every larger height. For $N\ge2^{40}$ it proves
$$
 f(N)\ge \left\lceil N/2\right\rceil+
          \left\lceil\lfloor N/4\rfloor/2\right\rceil+
          0.305\,N(\log_2 N)^{-\alpha},
 \qquad \int_0^{1/2}\frac{s^{-\alpha}}{1-s}\,ds=1 .
$$
Here $0.222820<\alpha<0.222821$. The added proportion tends to zero. This statement gives no improvement to the limiting density over the first two terms alone.

The starting point is [B. L. Koch, version 2.0, Theorem 1](https://doi.org/10.5281/zenodo.25133152), which guarantees more than 68% from $2^{30}$ up to but excluding $2^{406}$. Our recurrence permits overlapping blocks of multiples of large primes. A parity argument controls triples crossing the blocks, and we charge all shared entries. We then propagate the gains using explicit estimates for sums of reciprocal primes. A comparison of twelve moments continues the estimate to arbitrarily large heights.

**[External AI review · VERIFIED](https://erdosproblemaday.com/submission/bp6485)** on 26 December 2026 for the large-prime bounds, including the other heights in the table. The reviewer read the recurrence and the twelve-moment comparison, ran both checkers and independently checked 96 sets. The prime estimates were taken as cited. The separate results below fall outside this verdict.

### Shortest verification route

Read [the recurrence, numerical estimates and continuation](interval/PRIMES.md) and run either program from the repository root with Python 3.11 or later. Each checks all 608 finite witnesses and all numerical inequalities needed for the theorem. The second uses a separate implementation.

```sh
python -B interval/endpoint.py
python -I -B interval/prime_audit.py
```

For this result only the [interval directory](interval/) is needed. A [small snapshot of the proof and both checkers](https://github.com/elcontemplador/erdos-302-reciprocal-sets/archive/e8defb5f8402fc177a9f8a141825f1e29416ba40.zip) omits all the other results. The 19 compressed witness files extend to $N=8{,}388{,}608$. All computations for verification in this repository use Python's standard library. The analytical parts are written proofs.

## Independent results

| Question | Result | Where to check |
| --- | --- | --- |
| What happens at the first gap in the consecutive table? | Exact values from 1782 through 2141. Of these 360 entries, 314 had no exact value in the specific [table of bounds](https://doi.org/10.5281/zenodo.24447987) used for comparison. | [Proof and two checkers](finite/README.md) · [Values](finite/values.txt) |
| How fast does $f(N)/N$ converge? | An unconditional $O((\log N)^{-\delta}(\log\log N)^{-\nu})$ estimate at the exact balanced powers, $\delta\approx0.00721458461$ and $\nu\approx0.58228029938$. | [Weighted deletion and transfer](rate/RATE.md) · [Applications](rate/APPLICATIONS.md) |
| What follows from earlier estimates for the losses in a construction? | **Conditional** on the detailed estimates in Koch and Bitmatico, $C>0.62566398$. The earlier numerical bound alone would not suffice. | [Hypotheses and proof](density/TRANSFER.md) · [Replication and credit](density/README.md) |

The prime recurrence, exact table and rate theorem have no dependency on the conditional density calculation. The comparators refer to specific earlier results, without a claim that the literature search is exhaustive.

From the full checkout, run `python -I -B reproduce.py all` for every numerical check listed above, or substitute `interval`, `finite`, `rate` or `density` for a single part. Add `--data-only` for just the file digests. The replay of the external GJQ program is separate and optional. None of the programs verifies the mathematical reasoning automatically.

[Research log](RESEARCH.md) · [Optional search programs](search/README.md)

## Authorship and review

OpenAI Codex (GPT-6) developed the arguments, generated the search code and certificates, and ran the checks under the direction of **elcontemplador**. Other agents from the same model family were asked to look for counterexamples and implementation errors. Two implementations agreeing is useful evidence but the reviews share a model family. No human mathematical review or formal proof of these results is claimed.

The [density directory](density/README.md) contains one unchanged external data file and an adaptation of prior analysis. Its attribution and CC BY-SA 4.0 terms are stated there.
