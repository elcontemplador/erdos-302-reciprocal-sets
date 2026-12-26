# Conditional transfer and replication notes

[Transfer of the loss estimates](TRANSFER.md) · [First-crossing estimate](CROSSING.md)

**Scope.** The conclusion $C\ge0.6256639873687293560272$ assumes the specific initial, single-step and terminal estimates in sections 2 and 4 of the transfer note, including the correct implementation of the earlier GJQ certificate. It cannot be inferred merely from $C\ge0.6255954580153067979419$. The other three directories of results in this repository do not use these hypotheses.

## Reproducing the new calculation

From the repository root with Python 3.11 or later run

```sh
python -B density/check.py
python -B density/transfer_check.py density/rows_final.json density/shift.json
```

Both require only the standard library with assertions enabled. Both check the order of the rows, the spatial compatibility and the numerical savings. The primary program checks the original row file digest. The second uses separate arithmetic, including an unpacked recurrence, and recomputes the conclusion. Printed decimal approximations in the diagnostic output are not used in bound decisions.

| Component | Integer, in units of $10^{-22}$ |
| --- | ---: |
| Input improvement over $5/8$ | 5954580153067979419 |
| Partner erasures saved | 566580157767461933 |
| Increase in the payoff lower bound | 118713376458118920 |
| Conditional total above $5/8$ | 6639873687293560272 |

`rows_final.json` and `shift.json` use lists of integer triples. The first two entries are the endpoints of a half-open interval in millionths and the last is a threshold. The 196 reference rows concern depth. The 144 new cells concern the positions of even partners. The compatibility calculation tests all 10,440 unordered pairs including repetitions. At 319 of them the simple product test with factor $1.27$ would have failed even after excluding pairs covered by the individual threshold test. The opposite integer shifts work on these pairs too.

`shift_search.py` is an optional heuristic requiring NumPy. For instance, inside `density` run `python -B shift_search.py rows_final.json candidate.json 20`. It minimizes a preliminary cost and may produce a different schedule. The proofs use the supplied 144 cells and the separate exact check.

## Replaying the input

The original calculation is in [Bitmatico's release](https://doi.org/10.5281/zenodo.25508374), archive `code.zip`. The SHA-256 digest of the downloaded archive was `aa44a2b47d2a5a52dfdff6e64775e8ef4f86ecf91a8cff67acab6a4025470db8`. We inspected the three source files and ran the GJQ profile with Python 3.13 and python-flint 0.8.0. In the extracted `code` directory, the equivalent command is

```sh
python -I -B -u run.py GJQ rows_final.json T_FAST=1
```

Here `T_FAST=1` is the authors' optional lower-memory calculation using integer prefix sums. The reference log used `T_FAST=0`. All eight integers of all 196 rows agreed with `logs/result_final.log`, including the three witness columns, the net gain and the running total. The final sum was 5954580153067979419. The original code and logs are available at the cited source. The program output and the original run are related computations and can share mistakes.

A replay tests reproducibility. It does not independently justify the original loss bounds, the applicability of each auxiliary estimate, or the absence of implementation errors. That distinction is why we retain the hypotheses explicitly.

### Sensitivity to the discrepancy allowance

We also replayed the stricter variant discussed in Bitmatico's Lemma C. In a separate copy of `layer_new.py`, inside `row_factors`, replace `5e-8` by `1e-7` in the calculation and assertion for `Jv`. Keep the same GJQ options. This avoids using a factor of two of additional margin. The first six integer columns were unchanged. The net gain differed on 44 rows, giving the conservative input 5954580150774054488. Recomputing the flow comparison gives 118713376419409185. With the same erasure saving the conditional result becomes $0.6256639873684960925606$, still above $0.62566398$.

To check the two local replays against the original log, from the repository root run `python -B density/compare_logs.py ORIGINAL_LOG REPLAY_LOG STRICT_LOG`. The inputs are the eight-integer-column logs including their final total lines. The script checks the inputs and running totals. It uses the unchanged erasure saving from `check.py`.

## Attribution and license

The 196-row file `rows_final.json` is reproduced without changes from `code/rows_final.json` in [Bitmatico, *Erdős Problem 302: Koch's lower bound C > 0.625481675466 improved to C > 0.625595458015 by sharper estimates and re-optimised parameters in his certificate*, version 1.0, 22 December 2026](https://doi.org/10.5281/zenodo.25508374). Its SHA-256 digest is `d3c2645b8aead9bcc94c2543c1f08d6ddffed5a220e1ec6b5551c77b4995839b`. The underlying work is [B. L. Koch, *Bounds for Erdős Problem 302*, version 2.0 and Supplement A](https://doi.org/10.5281/zenodo.25133152). Both sources are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

The observation schedule, first-crossing calculation, spatial threshold assignment, proof using opposite shifts, count transport and accompanying verification programs here are our additions to that analysis. The material in this directory is distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The original authors have not reviewed or endorsed these changes.
