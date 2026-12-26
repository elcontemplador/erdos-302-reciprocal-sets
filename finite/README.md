# An exact extension of the reciprocal-triple table

**elcontemplador · Erdős problem 302 · December 2026**

Write $f(n)$ for the maximum size of a subset of $[n]$ without a triple of distinct elements satisfying $1/a=1/b+1/c$. Let $R(n)=n-f(n)$. This is the minimum number of vertices meeting all triples, called the minimum cover size. Each row of [values.txt](values.txt) gives an integer $n$ and the exact value of $f(n)$.

The extension covers all 399 values from 1782 through 2180. For instance, $f(1782)=1470$, $f(1788)=1475$, $f(2028)=1676$, $f(2177)=f(2178)=1797$ and $f(2180)=1799$. The entire table is proved here independently of earlier values. These finite computations give no value for the asymptotic density.

## Reproduction

Run from the root with a 64-bit build of Python 3.11 or later, standard library only. Keep assertions enabled.

```sh
python -I -B finite/verify.py
python -I -B finite/compact_audit.py finite
python -I -B finite/export.py
python -B finite/regression.py
```

The first two programs are independent checkers for the same table and compressed trees. The first generates triples by testing the quotient $bc/(b+c)$ for every $2\le b<c\le n$. The second uses $(b-a)(c-a)=a^2$, bit masks, a different component algorithm and a different leaf bound. The third checks the plain text expansion. The fourth tests the reduction against brute force on small hypergraphs and checks that 15 invalid variations on small proofs are rejected. Only the first two commands are intended to prove optimality. No linear programming library, solver answer, or floating point comparison is used by either.

## Proof of the table

### Intervals

$R(n)$ is nondecreasing. A cover at a larger height restricts to a cover at every smaller height. Each line in [table.json](table.json) is `[a,b,r,key,omitted]`. The last field contains exactly $r$ distinct numbers in $[b]$. The checkers verify that every triple up to $b$ meets it. To prove $R(n)=r$ for all $a\le n\le b$ it remains to prove $R(a)\ge r$.

Most lines use a tree at $a$ (`key = a`). For `key = 0` inspect the connected components of the **original** hypergraph at $a$, before any reduction. Compare each component with the edges it already had at height $a-1$. Costs add over the components, and none decreases. For components of at most 16 vertices, exact enumeration proves a lower bound on the increase. Add this to the preceding exact $R(a-1)$.

### Reducing an instance

1. A singleton forces its vertex into the cover. Count each forced vertex once and discard every edge it meets.
2. Keep just the inclusion-minimal edges. In the absence of singletons this removes triples containing an existing pair.
3. If all edges through $u$ contain $v$ as well, any cover using $u$ can replace it by $v$ without increasing its size. Remove $u$ from the choices in all edges. For equal incidences retain the smaller label. Simultaneous removal is sound because a replacement path strictly increases the incidence set or decreases the label with unchanged incidence set. Every path ends at a retained vertex. Conversely a cover of the reduced edges covers the old ones.
4. Repeat to stability. Solve all components other than the unique largest one by exhaustive search. Add their costs to the forced count to obtain $b_0$.

Thus $R(a)=b_0+\tau(G)$ for the remaining component $G$. Canonical order on its edges is lexicographic on increasing tuples. A nonzero key strictly less than $a$ refers to an earlier certified component. Every old edge must contain a current edge, so a current cover also covers the old edges. Its certified lower bound applies here.

### Inequalities in a tree

For the ordinary case with `key = a` we rule out a cover of $G$ of size at most $k=r-b_0-1$. The row system consists of subsets $S_i$ with demands $d_i$. A cover must choose at least $d_i$ vertices in $S_i$.

* Each base edge has demand 1.
* A list of at most six vertices has demand 2 if the base edges contained in the list have empty common intersection and there is at least one such edge.
* An odd collection of $2j+1$ base edges in which each vertex appears at most twice gives demand $j+1$ on their union. This follows by counting incidences with chosen vertices. The same argument permits repeated edges subject to the multiplicity constraint.

Branch on a vertex. The first child forbids it, the second includes it. Along each path write $Y,Z,U$ for the included, forbidden and undecided vertices. A leaf is justified if some row has fewer than $d_i$ available vertices, or by the following integer inequality.

With nonnegative integer weights $w_i$ and positive integer scale $s$, set $L_v=\sum_{i:v\in S_i}w_i$. Every cover has total load at least $\sum_i w_i d_i$. Every cover satisfying the decisions and budget has total load at most
$$
 \sum_{v\in Y}L_v+s(k-|Y|)+\sum_{v\in U}\max(L_v-s,0).
$$
Indeed at most $k-|Y|$ additional vertices may be selected, and only the positive excess over $s$ can require an extra allowance. If $|Y|>k$ the budget is already impossible. The checker requires the lower bound to be **strictly** greater than the upper bound. The second checker instead adds the $k-|Y|$ largest free loads, or all if fewer are available. These checks use arbitrary precision integers.

Both children of each branch are checked and the input must end immediately after the complete tree. By induction on that tree there is no cover within budget. For example, at 1782 the reduction contributes 87, leaving 1,828 edges in the main component and a budget of 224. The archived proof has 3,294 leaves. Thus at least $87+225=312$ omissions are necessary, and the witness through 1787 supplies exactly 312.

### Archive format

The file `a.xz` is an XZ stream. Its first uncompressed line is JSON containing `[a,k,[],extra_rows]`. An extra row is either a list of vertices for a two-hit row, or an object whose key `odd` gives zero-based base-edge indices. The extra rows follow the base edges in the specified order.

The rest is a preorder traversal. Numbers are unsigned base-128 integers with the low seven bits first and the high bit indicating continuation.

| First number | Remaining data |
| --- | --- |
| 0 | A row index with too few available vertices |
| 1 | Scale, number of weights, row index differences starting from index $-1$, then weights with a zero encoding the scale |
| $v+1\ge2$ | Branch on vertex $v$, then the two subtrees |

[Search code](../search/README.md) is supplied for readers interested in generating more instances.

## Previous work

* [OEIS A390395](https://oeis.org/A390395) and [B. L. Koch's consecutive table](https://doi.org/10.5281/zenodo.24446808) give the earlier prefix. [Koch, version 2.0](https://doi.org/10.5281/zenodo.25133152) reports the first gap at 1782.
* [Koch's table of bounds](https://doi.org/10.5281/zenodo.24447987) also contains isolated exact values. For an optional comparison run `python -I -B finite/export.py PATH_TO_CSV` on `work/bounds/tooling/khanukov-v030/prefix-check/Table_1_to_10000.csv` from `Upper_Computation.zip`. The script checks the reference digest and both endpoints for every row in the extension.
* [Rosa's related work](https://github.com/davidautentico/erdos_problems_from_jaen/tree/main/problems/302) includes finite bounds and transfers between prime cutoffs. The counts in this repository are comparisons with a specified table, without a general claim of priority.
