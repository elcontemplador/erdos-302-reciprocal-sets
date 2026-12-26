# Verifying the prime recurrence

[Proof and statements](PRIMES.md) · [Problem 302](https://erdosproblemaday.com/problem/302)

From the repository root with Python 3.11 or later, standard library only, run

```sh
python -B interval/endpoint.py
python -I -B interval/prime_audit.py
```

Each command checks all 608 sets, establishes bounds on each interval of real heights and checks the continuation to infinity. They use just the 19 files `j5.xz` through `j23.xz`. No table of optimal values, optimizer, network resource or data from the conditional density calculation is used. On machines with limited memory try the second program first. Its membership arrays use four bytes per integer.

## What to check

1. For the direct sets, a one at bit $i$ of word $k-1$ means that the integer $k$ belongs to set $i$. Use the heights in section 2 of the proof. The largest set has 6,710,157 elements at height 8,388,608. This is a witness value only.
2. The main checker uses coprime shapes in `finite.py`, a stack of levels and fixed-point lower bounds in `renewal.py`, and a rational calculation in `endpoint.py`. The grid consists of 3,088 cells on $[1,512)$, with values zero before 1. Its zeroth moment exceeds 0.05238. The sum of the moment remainder and the prime error after multiplying by $x$ is less than 0.000096 for $x\ge512$.
3. The second checker imports no repository code. It enumerates shapes without imposing coprimality, also checking all primitive shapes. It uses byte counts for cardinalities, integer binary search for cell boundaries, a separate quantization in powers of two, directed enclosures for elementary functions, and jumps of the step function for the moments. The two programs may differ in the last figures of their intermediate bounds. The stated conclusions are tested by inequalities.
4. The mathematical inputs to both calculations are the recurrence and the prime sum inequalities cited in [the proof](PRIMES.md). The code does not prove these analytical inputs.

For the statement about the limiting density, the contribution in (1) divided by $N$ tends to zero. A finite guarantee at a very large height is still a finite guarantee.

This contribution was initiated by elcontemplador. OpenAI Codex (GPT-6) developed and wrote the argument and code, generated the data and ran both checkers. Additional agents from the same model family reviewed the arguments. There is no claim of human refereeing or a formal proof.
