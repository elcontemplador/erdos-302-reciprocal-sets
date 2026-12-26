# A vertex order, violation budgets and counting by size

**elcontemplador · December 2026 · Further results on Erdős problem 302**

Let $\mathcal H_N$ be the hypergraph on $[1,N]$ whose edges are the distinct-denominator reciprocal triples. Write $e(A)$ for the number of edges contained in $A$, and call $A$ legal if $e(A)=0$. This note applies the weighted cover and uniform limit theorem in [RATE.md](RATE.md). In particular $C=\lim f(N)/N$ and
$$
 w(N)=(\log N)^{-\delta}(\log\log N)^{-\nu}
$$
use the exact constants defined there. All estimates are asymptotic. The result near the largest possible size requires a gap, quantified in section 5.

We construct **one ordering** of the integers $1,\ldots,N$. At every cut of the ordering, the number of vertices that occur first in a triple crossing the cut is $O(Nw(N))$. This permits joining two legal sets across any cut at a controlled cost. We derive three consequences.

1. Any two maximum legal sets can be joined by at most $2N$ single-vertex changes through legal sets of size at least $f(N)-O(Nw(N))$.
2. The maximum size allowing at most $k$ triples, divided by $N$, is within $O(w(N))$ of its limiting curve at $k/N$, uniformly in **all** nonnegative integer budgets $k$.
3. For $k/N$ separated below $C$ by any fixed positive constant, the logarithm of the number of legal sets of size exactly $k$, divided by $N$, is given by the pressure transform with error $O(w(N))$. We obtain the endpoint entropy limit for sizes approaching the maximum with a sufficient sublinear gap.

The qualitative limits for the energy, pressure and violation curve are part of the background in [B. L. Koch, supplement, Limits.md](https://doi.org/10.5281/zenodo.25133152). See also **THRESHOLD.md** there for much sharper results on small violation budgets relative to $f(N)$, and **GROUND.md** for entropy bounds near the maximum. The point here is uniform control via an ordering, including a comparison with an exact size constraint.

## 1. Ordering the vertices

A cut after position $i$ has prefix $P_i$ and suffix $Q_i$. Define
$$
 B_i=\{\text{first vertex of }e:\ e\cap P_i\ne\varnothing,\ e\cap Q_i\ne\varnothing,\ e\in\mathcal H_N\},
 \qquad K=\max_{0\le i\le N}|B_i|.
$$
The first vertex is in the order being constructed, regardless of its numerical value. We show that an order exists with $K\ll Nw(N)$.

Use $V_j=\exp(2^j)$, $z_j=2V_j^2$, from a fixed sufficiently large $j_0$ up to the least $J$ with $V_J^2\ge N$. Write $H_j$ for the cover of $V_j<v\le V_j^2$ in (1) of RATE. Begin with all vertices and process levels $J,J-1,\ldots,j_0$. At the start of level $j$ in any unfinished block all edges still internal to the block have $v\le V_j^2$. Split the block by the $z_j$-rough part $d$. No such edge crosses these classes. Concatenate the classes in any order and in each class do the following.

* Put the entries of $H_j$ present in this class first, in arbitrary order.
* Order the remaining entries recursively at level $j-1$. Indeed the remaining induced edges have $v\le V_j=V_{j-1}^2$. After the last level use any order.

For any cut, a crossing edge whose first vertex is put first at level $j$ has all its vertices in the very same class of that level. More explicitly, follow an edge down the recursion until an endpoint belongs to the cover being placed first. It cannot have split across classes before this happens. If the edge crosses the cut, the containing class must straddle that cut. There is at most one such class at each level, since the blocks of the recursion are intervals of positions. Edges reaching the last remaining block are handled by counting all its vertices.

It remains to bound **one class**, uniformly in its rough part. Each of its entries is $n=d s$ with $s$ smooth at $z_j$. There are at most $\sqrt N$ choices with $s\le\sqrt N$. For $s>\sqrt N$ the weight at $n$ in (1) of RATE is greater than $\exp((\log N)/(4\log z_j))$. Thus at level $j$ the cost of the class in first vertices is at most
$$
 \sqrt N+O\left(Nw(V_j)\exp\left(-\frac{\log N}{4\log z_j}\right)\right).
$$
The remaining block at the bottom has at most $O(\sqrt N)$ elements: its smooth parts lie in a fixed smooth set with $\sum s^{-1/2}<\infty$. Summing the display gives $O(Nw(N))$ by the geometric-scale calculation in RATE, section 1.3. In particular the $O(\sqrt N\log\log N)$ contribution is absorbed. This proves the assertion. This argument bounds the **first** vertices. It need not bound the number of all vertices incident to a crossing edge.

The same order works if any edges are dropped. For a fixed vertex at position $h$, membership in $B_i$ is an interval of indices starting at $h$ and ending just before the last position in any edge for which it is first. This interval may be empty. In particular,
$$
 B_{i+1}\subseteq B_i\cup(P_{i+1}\setminus P_i). \tag{1}
$$

## 2. Joining two maxima

For sets $A,D$ define
$$
 U_i=(A\cap Q_i)\cup(D\cap P_i),\qquad
 V_i'=(D\cap Q_i)\cup(A\cap P_i).
$$
If both are built from legal $A,D$, then $U_i\setminus B_i$ and $V_i'\setminus B_i$ are legal: every crossing edge loses its first vertex. Their total size is at least $|A|+|D|-2K$. For two maxima, each of these legal sets has size at least $f(N)-2K$ because the other has size at most $f(N)$.

Pass from $U_i\setminus B_i$ to $U_{i+1}\setminus B_{i+1}$ by removing entries no longer present, then adding new entries. By (1) at most one entry is removed, and every intermediate set is contained in the old or the new legal set. No vertex is removed more than once or added more than once. Thus at most $2N$ single-vertex steps suffice, with minimum size at least $f(N)-2K-1$. Both temporary losses and subsequent recovery are allowed.

## 3. All violation budgets

Write
$$
 f_k(N)=\max_{e(A)\le k}|A|,\qquad
 T_N(t)=\frac1N\max_A\{|A|-t e(A)\},\qquad 0\le t\le1.
$$
Since $N(1-T_N(t))$ is an additive minimum cost with vertex increments in $[0,1]$ (leave the new vertex absent), RATE, section 6 gives $T(t)=\lim_N T_N(t)$ with uniform error $O(w(N))$. Put
$$
 F(x)=\inf_{0\le t\le1}\{T(t)+tx\},\qquad x\ge0.
$$
Then, uniformly for all nonnegative integers $k$,
$$
 \left|\frac{f_k(N)}N-F(k/N)\right|\ll w(N).
$$

It suffices to show that the finite upper bound $M=\min_{0\le t\le1}(N T_N(t)+tk)$ exceeds $f_k(N)$ by at most $2K+1$. The upper bound follows by evaluating it on any admissible set. At a minimizing $t$, there are maximizing sets $A,D$ for the price $t$ with $e(A)\le k\le e(D)$, except possibly at $t=0$ when the full set is already admissible. Indeed the active affine functions have slopes $k-e(A)$, and the left and right derivatives are the smallest and largest active slopes. At $t=1$ there is always a maximizer with no edges, since deleting one vertex per edge repairs any set. At $t=0$ the unique maximizer is the full set. These facts give the stated alternatives including the endpoints.

In the nontrivial case $t>0$, set
$$
 m_i=e(A\cap Q_i)+e(D\cap P_i),\qquad
 m_i'=e(D\cap Q_i)+e(A\cap P_i).
$$
The sum of the two scores $|U_i|-t m_i$ and $|V_i'|-t m_i'$ is at least $2NT_N(t)$, since the uncounted edges on the original sets have nonnegative cost. Each score is at most $NT_N(t)+K$: deleting $B_i$ removes every crossing and loses at most $K$ entries. Each score is therefore at least $NT_N(t)-K$.

We have $m_0\le k\le m_N$. Whenever $m_i$ increases in one step, its increase is at most the degree in $D$ of the newly transferred vertex. This degree times $t$ is at most one, since otherwise removing that vertex would improve the maximizing set $D$. Hence some $i$ satisfies $m_i\le k$ and $t(k-m_i)\le1$. Then $U_i\setminus B_i$ has at most $m_i$ edges and at least $NT_N(t)+tk-2K-1$ entries. This proves the claim without any differentiability assumption on $T$.

The argument also applies if only a chosen family of primitive shapes is forbidden. The estimates are uniform over those families by RATE, section 6.

## 4. Counting legal sets with exactly $k$ entries

Let $I_j$ be the number of legal sets in $[1,N]$ of size $j$. For any activity $\lambda>0$ put
$$
 Z_N(\lambda)=\sum_j I_j\lambda^j,\quad
 P_N(\lambda)=\frac{\log Z_N(\lambda)}N,\quad
 P(\lambda)=\lim_{N\to\infty} P_N(\lambda).
$$
The normalized negative logarithm of the legality probability from RATE, section 6, with $p=\lambda/(1+\lambda)$, gives
$$
 |P_N(\lambda)-P(\lambda)|\ll w(N)\log(1+\lambda) . \tag{2}
$$
This follows since the probability is $Z_N(\lambda)/(1+\lambda)^N$. Let
$$
 s(x)=\inf_{\lambda>0}\{P(\lambda)-x\log\lambda\}.
$$
For each fixed $0<\epsilon<C$, uniformly for integers $0\le k\le(C-\epsilon)N$,
$$
 \frac{\log I_k}N=s(k/N)+O_\epsilon(w(N)). \tag{3}
$$
We make no claim at $k=f(N)$.

For the upper bound, $I_k\lambda^k\le Z_N(\lambda)$. Also $P(1)\le\log 2$ and $P(\lambda)\ge C\log\lambda$ for $\lambda\ge1$ by a maximum set. Thus the infimum defining $s(k/N)$ may be restricted to $\lambda\le\exp(2\log 2/\epsilon)$, and (2) applies with uniform error there.

For the lower bound write $r=k+K$. For sufficiently large $N$ we have $r<f(N)$ and $f(N)-r\ge\epsilon N/2$. Choose $\lambda>0$ so that a random legal set, weighted proportionally to $\lambda^{|A|}$, has probability $1/2$ of size at most $r$. Such a choice exists by continuity, using the limits at zero and infinity.

We first record that
$$
 \lambda\ll_\epsilon 1,\qquad N\lambda\ll_\epsilon r+1. \tag{4}
$$
For $\lambda\ge1$ we have $\lambda^{f(N)}\le Z_N(\lambda)\le 2^{N+1}\lambda^r$ by the choice of $\lambda$. To bound the second quantity use the legal odd integers to get $Z_N(u)\ge(1+u)^{N/2}$. For $0<u\le1$ the probability of size at most $r$ at activity $u$ is bounded above by
$$
 8^r Z_N(u/8)/Z_N(u)
 \le 8^r(1+u/8)^N(1+u)^{-N/2}
 \le \exp(r\log 8-Nu/8).
$$
We used $\log(1+u)\ge u/2$. This probability is nonincreasing with activity, as is seen by comparing the weight ratios of sizes above $r$ to those at most $r$. At $u=\min(1,\lambda)$ it is at least $1/2$. This proves (4).

Take ordered pairs of legal sets $(A,D)$ with $|A|\le r<|D|$. Their total product weight is $Z_N(\lambda)^2/4$. For each pair choose the first $i$ with $|U_i|=r$, which exists since the size changes by at most one at each position. Map the pair to
$$
 \left(i,\ U_i\setminus B_i,\ V_i'\setminus B_i\right).
$$
Both output sets are legal and the first has size between $k$ and $k+K$. For fixed $i$ and fixed output sets the original pair is recovered by specifying its two membership bits at each vertex of $B_i$ and undoing the interchange on the prefix. Thus multiplicity is at most $4^K$. The input weight is at most $\max(1,\lambda)^{2K}$ times the output weight. Summation gives
$$
 \frac{Z_N(\lambda)}{4(N+1)4^K\max(1,\lambda)^{2K}}
 \le \sum_{j=0}^K I_{k+j}\lambda^{k+j}. \tag{5}
$$

To obtain the exact size, count inclusions of legal sets of sizes $k$ and $k+j$. Since every subset of a legal set is legal,
$$
 I_{k+j}\binom{k+j}j\le I_k\binom{N-k}j .
$$
For $k\ge K$ this bounds the ratio of the $j$-th summand on the right of (5) to $I_k\lambda^k$ by $(N\lambda/(k+1))^j\le O_\epsilon(1)^j$, using (4). For $k<K$ the sum of the ratios is at most $\exp(N\lambda)=\exp(O_\epsilon(K+1))$ by the bound $(N\lambda)^j/j!$. In all cases,
$$
 \log I_k\ge \log Z_N(\lambda)-k\log\lambda-O_\epsilon(K+\log(N+1)).
$$
Now (2), (4) and $K\ll Nw(N)$ give the lower bound of (3). The proof uses no uniqueness of an infinite-volume state or of the minimizing activity.

## 5. How close to a maximum can the size be?

The estimates above also give an entropy limit when the distance to the maximum is sublinear. **There is an absolute constant $D>0$ such that** for every sequence of integers $k=k(N)$ with
$$
 \frac{k}{N}\longrightarrow C,\qquad
 k\le f(N)-D Nw(N),
$$
we have $\log I_k/N\longrightarrow s(C)$. There is no assumption that $s(C)>0$. The conclusion does not include exact maxima.

First, $s$ is concave and upper semicontinuous as an infimum of continuous affine functions. On $[0,C]$ it is between $0$ and $\log 2$: use $\lambda=1$ for the upper bound, and for the lower bound use the empty set when $\lambda\le1$ and a maximum set when $\lambda>1$. In particular $s(x)\to s(C)$ as $x\uparrow C$ by concavity and upper semicontinuity.

Fix positive constants $a,b,h$ such that $K\le aNw(N)$, $|f(N)/N-C|\le bw(N)$ and the right side in (2) is bounded by $h w(N)\log(1+\lambda)$. Take $D>b+3a+h$ and enlarge it if necessary so that $D>a$. With $x=k/N$ and $x'=x+(3a+h)w(N)$ we have $x'\le C$ and $r=k+K<f(N)$, so the median activity used in section 4 exists at every sufficiently large $N$. We will not require a constant upper bound on this activity.

For $k/N\to C\ge1/2$ we have $N/(k+1)\le3$ eventually. Thus (5) and the inclusion bound show that
$$
 \frac{\log I_k}N\ge P_N(\lambda)-x\log\lambda-
 \frac{3K}N\max(0,\log\lambda)-O(w(N)).
$$
Indeed, the sum on the right of (5) is at most $(K+1)3^K\max(1,\lambda)^K I_k\lambda^k$. Use (2) and $\log(1+\lambda)\le\log 2+\max(0,\log\lambda)$. When $\lambda\ge1$ the result is at least $s(x')-O(w(N))$, and when $\lambda<1$ it is at least $s(x)-O(w(N))$. Both bounds have lower limit at least $s(C)$. For the reverse inequality use $I_k u^k\le Z_N(u)$ with **any fixed** $u>0$, take the upper limit and then the infimum over $u$. This completes the proof.

### Finite checks

[The small-system audit](cuts.py) tests the two-set arguments on every one of the $2^{10}$ hypergraphs of triples on five labelled vertices, including degenerate cases. The order can be fixed in that test because all labellings occur. The audit checks finite implications of the order property. It is not a test of the asymptotic estimates.

## Relation to the original question

The estimates give information about the finite optima and the number of configurations below them. In particular $F(0)=C$. They do not determine $C$, give a practical numerical error constant, or count the exact maximizing sets asymptotically.
