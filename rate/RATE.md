# Comparing consecutive cutoffs for reciprocal-sum-free sets

**elcontemplador · Research note on Erdős problem 302 · December 2026**

How quickly does the maximum proportion in $[1,N]$ approach its limiting value? We show that one can transfer the full logarithmic saving in a uniform deletion estimate to the convergence rate, including its second logarithm. The main device is a *nonnegative difference of two extremal functions on the same smooth labels*. A weighted cover controls the tails of this difference. There is no numerical assumption about the density, and no search or optimization output enters this proof.

## Statement

Let $f(N)$ be the largest size of a set of positive integers at most $N$ containing no three distinct members satisfying $1/a=1/b+1/c$. All logarithms are natural. Define
$$
 A=2q^{-2}+q^{-3},\qquad \theta=q^{-2},\qquad \gamma=q^{-3},\qquad
 \beta=3(1-\theta),
$$
where $q$ is the solution in $(1.5367,1.5368)$ of
$$
 A\log A-A+1=\beta-\gamma-3A\log q.
$$
Write $\delta$ for this common value and set
$$
 b=\frac1{\log A+3\log q},\qquad
 \nu=\tfrac12+b\log A=\tfrac32-3b\log q,\qquad
 w(x)=(\log x)^{-\delta}(\log\log x)^{-\nu}\quad (x>e).
$$
The derivative of the left side minus the right side is $A'(q)(\log A+3\log q)<0$ there. The endpoint signs are respectively positive and negative, $A>1$, and $Ae^{1/2}<2$. See [the rational checks](constants.py) for these signs and decimal enclosures. Approximately $\delta=0.00721458461$ and $\nu=0.58228029938$. The powers in the theorem are the exact ones above.

**Theorem.** For a constant $C$,
$$
 \left|\frac{f(N)}{N}-C\right|\ll w(N).
$$
The implied constant is absolute and implicit. We also obtain a weighted deletion bound separately on each scale, and an unweighted common deletion bound for the union of scales.

**Context and scope.** The existence of $C$ and the smooth-label decomposition are prior work. [Howe, Huffman, Kohlmeyer and Kruer](https://hexagonmath.org/pdf/2611.00752v1) give explicit removal and convergence estimates. [Koch, RATE, sections 2–5](https://doi.org/10.5281/zenodo.25133152) obtains logarithmic powers $0.00721458$ and $0.58227$ for deletion, and $0.00721458$ and $0.57505$ for convergence. We use Koch's three simultaneous counts and slack argument, giving details with the needed variants below. [Rosa](https://github.com/davidautentico/erdos_problems_from_jaen/blob/main/problems/302/proofs/rate.md) also gives an explicit estimate using a shape cutoff.

Two further precedents in [Koch's supplement](https://doi.org/10.5281/zenodo.25133152) are important. **FINITE_DEVIATION.md** and **ONE_SIDED.md** use nonnegative increments for individual prime cutoffs and rough-part integrals. **SCALING.md** and **PACKING.md** identify the exact first-order exponent $\delta$ for a common deletion set (their $r_0=1/q$), with a matching first-order obstruction for sufficiently large boards. This does not establish optimality of the convergence exponent. Neither positivity alone nor the value of $\delta$ is claimed here.

At the balanced powers above, simply substituting a cutoff $\exp(c\log N/\log\log N)$ into $w$ costs a factor of order $(\log\log N)^\delta$. Our contribution is a way to avoid that loss, using a weighted deletion result and summing the errors for consecutive scales. Comparing secondary exponents at unequal rounded primary exponents can be misleading since any fixed slack in the first power dominates powers of the second logarithm. The result gives neither an optimality claim nor the value of $C$. The saving is small, and this asymptotic estimate is not intended for computing finite values.

## 1. The transfer argument

For $a<b<c$ a forbidden triple has the unique representation
$$
 (a,b,c)=g(uv,u(u+v),v(u+v)),\qquad 1\le u<v,\quad (u,v)=1.
$$
Indeed, writing $(b,c)=h(u,v)$ gives $a=huv/(u+v)$ and $u+v\mid h$. Call $v$ the shape parameter and let $F_V(N)$ be the maximum size when only triples of shape $v\le V$ are forbidden. This cutoff is on $v$, even when the primitive entries of a larger shape have only small prime factors.

An integer is $z$-smooth if its prime factors are all at most $z$, and $z$-rough if they are all larger than $z$. Both classes contain 1. Write $s_z(n)$ for the smooth part of $n$, with multiplicities. Given a large real $V$, set
$$
 z=2V^2,\qquad \xi=\frac1{2\log z},\qquad W(n)=s_z(n)^\xi,\qquad
 \rho_z=\prod_{p\le z}(1-1/p).
$$
We need the following two facts, proved in sections 2–5.

* **Interval count.** In any interval of length $M$, for $\log M/\log z$ sufficiently large, the number of $z$-rough positive integers (for intervals in the positive half-line) is $M\rho_z(1+O(\exp(-c\log M/\log z)))$ with an absolute $c>0$.
* **Weighted cover.** There is a set $H_V$ of positive integers meeting every triple with $V<v\le V^2$. Multiplication by any $z$-rough integer maps $H_V$ into itself. Uniformly for every $N\ge1$,
$$
 \sum_{\substack{n\le N\\ n\in H_V}}W(n)\ll N w(V). \tag{1}
$$

### 1.1. A nonnegative difference

All prime factors of $u,v,u+v$ are at most $z$ for both cutoffs $V$ and $V^2$. Thus each triple is contained in a single class of constant rough part $d$. Dividing that class by $d$ leaves exactly the corresponding constraints on the smooth labels, since $d$ divides the common multiplier. For $t\ge1$ let $D(t)$ be the optimal size on the $z$-smooth labels up to $t$ with cutoff $V$, minus the optimal size on those same labels with cutoff $V^2$. In particular $D(t)\ge0$. It changes only at smooth integers, and its jumps have absolute value at most 1, since each maximum can increase by at most 1 per label. Deleting the cover from an optimum at cutoff $V$ shows
$$
 D(t)\le\#\{s\le t:s\text{ is }z\text{-smooth},\ s\in H_V\}.
$$
Independence of the classes gives the first identity below, and fixed-$z$ periodicity of rough numbers gives the limit
$$
 E_V(N):=\frac{F_V(N)-F_{V^2}(N)}N
 =\frac1N\sum_{\substack{d\le N\\d\ \mathrm{rough}}}D(N/d)
 \quad\longrightarrow\quad
 E_V^*:=\rho_z\int_1^\infty \frac{D(t)}{t^2}\,dt. \tag{2}
$$
Here and in this section rough and smooth refer to $z$. For example, expand $D(t)$ into jumps at $s\le t$. Each such term in the average is bounded by $1/s$, summable over smooth $s$ for fixed $z$. Its limiting coefficient is $\rho_z/s$. The same argument applies to either maximum separately. By (1), $0\le E_V(N),E_V^*\ll w(V)$.

### 1.2. The large-label tail

For any $T>1$, restrict (2) to $d\le N/T$. The labels $s\le\sqrt T$ in the bound for $D$ contribute at most $T^{-1/2}$ after division by $N$. With $s>\sqrt T$, each pair $(s,d)$ gives a different integer $sd\le N$ in $H_V$ with $W(sd)=s^\xi>T^{\xi/2}$. Consequently
$$
 \frac1N\sum_{\substack{d\le N/T\\d\ \mathrm{rough}}}D(N/d)
 \le T^{-1/2}+O\big(w(V)T^{-\xi/2}\big). \tag{3}
$$
The identical bound holds for $\rho_z\int_T^\infty D(t)t^{-2}\,dt$ by taking the limit at fixed $V,T$. In the jump expansion the coefficients tend to $\rho_z/\max(s,T)$. The inequality is therefore uniform even when we subsequently choose $T$ depending on $N$.

### 1.3. Short intervals and summation

Put $U=\log N/\log z$. Suppose first that $U$ is sufficiently large. Taking $T=\sqrt N$ in (3) bounds both tails by $O(N^{-1/4}+w(V)e^{-U/8})$. On $(\sqrt N,N]$ compare the sum in (2) with
$$
 \frac{\rho_z}{N}\int_{\sqrt N}^N D(N/x)\,dx .
$$
Partition the interval into half-open cells of lengths between $N^{1/4}$ and $2N^{1/4}$. In both expressions replace $D(N/x)$ on each cell by its infimum there. The sum of the oscillations is $O(\sqrt N)$ by the jump bound. As a cell contains at most $2N^{1/4}+1$ integers, the normalized cost in either expression is $O(N^{-1/4})$. Apply the interval count to each cell. The relative error is $O(e^{-cU})$ with a possibly smaller $c$. The infima are nonnegative, so the resulting absolute error is at most that relative error times $E_V^*$, which is $O(w(V))$. Thus
$$
 |E_V(N)-E_V^*|\ll w(V)e^{-cU}+N^{-1/4}. \tag{4}
$$
For smaller $U$ we have simply $O(w(V))$. Positivity here avoids a bound in terms of the total mass of all labels.

Take $V_j=\exp(2^j)$ starting at a sufficiently large fixed $j_0$. At the starting cutoff $F_{V_{j_0}}(N)/N$ has a limit with error $O(N^{-1/2})$. Indeed, take a fixed smoothness bound containing the primitive factors. The rough count through $x$ is $\rho x+O(1)$ by periodicity. The error per smooth jump is $O(\min(1/N,1/s))$, and $\sum_s s^{-1/2}<\infty$ over this fixed set of smooth numbers.

Now telescope from this starting term by subtracting $E_{V_j}(N)$ for $j\ge j_0$. For fixed $N$ the sum eventually stops since $v<\sqrt N$ in every triple. The bounds $O(w(V_j))$ are summable, so the limit $C$ is the corresponding difference of limits. More precisely let $k=\lfloor(\log\log N)/\log 2\rfloor$. For $j\ge k-O(1)$ the trivial bounds sum to $O(w(N))$, since $w(V_j)=2^{-\delta j}(j\log 2)^{-\nu}$. For $j<k$ far enough below $k$, we have $U\gg 2^{k-j}$ and
$$
 \frac{w(V_j)}{w(N)}\ll 2^{\delta(k-j)}(1+k-j)^\nu .
$$
Hence (4) sums to $O(w(N))+O(kN^{-1/4})=O(w(N))$. This proves the theorem subject to the two stated facts. In particular (1) also gives, by taking a union over $V,V^2,V^4,\ldots$, a single cover of all shapes $v>V$ containing $O(Nw(V))$ integers up to each $N$.

## 2. A box estimate

We give details to ensure uniformity both in translated intervals and in the two-variable count below. The elementary prime estimates we use are
$$
 \sum_{p\le x}\log p\ll x,\qquad
 \sum_{p\le x}\frac{\log p}{p}\ll\log x,\qquad
 \sum_{p\le x}\frac1p=\log\log x+O(1)\qquad(x\ge2)
$$
by Chebyshev, partial summation and Mertens (see e.g. [Rosser and Schoenfeld](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf)). Put $\ell(x)=\log(2x)$ and $L(x)=1+\log\ell(x)$ for $x\ge1$.

Consider an axis-parallel box in one or two real dimensions with each side at least $M$, and a selection of primes $p\le Y$ with $Y\ge2$. For each prime forbid a set of residue vectors of proportion $\eta_p\le\min(3/p,7/9)$. Let $u_0=\log M/\log Y$. When $u_0$ is sufficiently large, the number of surviving lattice points divided by the volume is
$$
 \prod_p(1-\eta_p)\big(1+O(e^{-c u_0})\big). \tag{5}
$$
This gives the interval count by forbidding zero modulo each prime.

For the proof divide the primes into bands $Y^{2^{-i-1}}<p\le Y^{2^{-i}}$ for $i\ge0$, ignoring empty bands. Each band has $\sum\eta_p\ll1$ and product of local survival probabilities bounded below by an absolute positive constant. Let $I_i$ be the indicator of surviving band $i$. Use the inclusion-exclusion polynomials $U_i$ and $B_i$ ending at orders $m_i=2\lfloor u_0/64+i\rfloor$ and $m_i+1$ respectively in the number of failed tests in that band. Bonferroni gives $B_i\le I_i\le U_i$. Since $0\le I_i\le U_i$, telescoping gives
$$
 0\le\prod_i U_i-\prod_i I_i
 \le\sum_i(U_i-B_i)\prod_{h\ne i}U_h.
$$
Thus the lower polynomial we use is $\prod_i U_i-\sum_i(U_i-B_i)\prod_{h\ne i}U_h$. In a model of independent tests with failure probabilities $\eta_p$, the expectation of $U_i-B_i$ is at most $C_0^{m_i+1}/(m_i+1)!$ for an absolute $C_0$. The sum of these bounds is $O(e^{-c u_0})$ by factorial decay. Dividing each by the band survival probability costs only an absolute factor, so the two bounding polynomials both have expectation $\prod_p(1-\eta_p)(1+O(e^{-c u_0}))$.

To compare either polynomial with the lattice count, each monomial uses a squarefree modulus
$$
 D\le Y^{\sum_{i\ge0}2^{-i}(m_i+1)}
   \le Y^{u_0/16+6}\le M^{1/4}.
$$
Each modulus occurs at most once in the upper product. In the correction sum the band with exactly $m_i+1$ factors, if present, is unique. By the Chinese remainder theorem the joint probability for uniform residues modulo $D$ is the product of the selected local probabilities. Relative to box volume, the error from boundary rounding is $O(D/M)$ in absolute value, by counting points of each residue vector. Summing over all such moduli costs $O(M^{-1/2})$. The product of survival probabilities is $\gg\ell(Y)^{-C_1}$ for an absolute $C_1$ by the prime estimates and the uniform bound $7/9$. Since $u_0\le\log M/\log 2$, the relative rounding cost is absorbed in (5), reducing $c$ if necessary.

## 3. Weighted counts for one integer

Write $\Omega_y(n)=\sum_{p\le y}v_p(n)$. We keep $z,\xi,W$ from section 1. In particular $W$ is completely multiplicative and $1\le W(p)\le e^{1/2}$ at every prime. We prove uniformly for $H\ge1$, integers $B\ge0$, and $2\le X\le z$ that
$$
 \sum_{\substack{n\le H\\\Omega_z(n)>B}} W(n)
 \ll H A^{-B}\ell(z)^{A-1} L(z)^{-1/2}, \tag{6}
$$
$$
 \sum_{n\le H} W(n)\gamma^{\Omega_X(n)}
 \ll H\ell(\min(H,X))^{\gamma-1}. \tag{7}
$$
The extra factor $W$ is needed for (3). We pass from harmonic sums to ordinary sums by an identity for $\log H$.

Suppose first $H\ge2$, and write $y=\min(H,z)$. With $r_p=W(p)A^{\mathbf1_{p\le z}}/p$ we have $r_p\le Ae^{1/2}/p<1$ and
$$
 \prod_{p\le H}(1-r_p)^{-1}\ll\ell(H)\ell(y)^{A-1}.
$$
Indeed, the sum of the squares of the ratios is bounded, and
$\sum_{p\le z}(p^\xi-1)/p\ll \xi\sum_{p\le z}(\log p)/p\ll1$.
After normalization the mass at $\Omega_z=j$ in this product is the probability that a sum of independent geometric variables with ratios $r_p$ for $p\le y$ equals $j$. It is $O(L(y)^{-1/2})$ uniformly in $j$: the modulus of the characteristic function is
$$
 \prod_{p\le y}\left(1+\frac{4r_p\sin^2(t/2)}{(1-r_p)^2}\right)^{-1/2}
 \le \exp\left(-c\sin^2(t/2)\sum_{p\le y}r_p\right).
$$
Use $\log(1+x)\ge x/(1+x)$ and Fourier inversion on $[-\pi,\pi]$, where $\sin(|t|/2)\ge |t|/\pi$. Here $1+\sum r_p\gg L(y)$. Undoing the tilt by summing $A^{-j}$ for $j>B-k$ gives, for any integer $k\ge0$,
$$
 \sum_{\substack{m\le H\\\Omega_z(m)>B-k}}\frac{W(m)}m
 \ll A^{k-B}\ell(H)\ell(y)^{A-1}L(y)^{-1/2}. \tag{8}
$$
Extending the geometric sum to negative $j$ if $k>B$ only enlarges the bound.

For $n\le H$ use the exact identity
$$
 \log H=\log(H/n)+\sum_{p^k\mid n,\ k\ge1}\log p .
$$
Multiply by $W(n)\mathbf1_{\Omega_z(n)>B}$ and sum. The first term is at most $H$ times the left side of (8) with $k=0$. In the second term write $n=p^k m$. We need $\Omega_z(m)>B-k$, and for each fixed $m,k$ we have
$$
 \sum_{p^k\le H/m}W(p)^k\log p
 \ll e^{k/2}\frac{H}{2^{k-1}m}
$$
by Chebyshev, since $t^{1/k}\le t/2^{k-1}$ when $t=H/m\ge2^k$ and otherwise the sum is empty. Insert (8), sum the convergent geometric series with ratio $Ae^{1/2}/2$, and divide by $\log H$. This proves (6) first with $y$ in the logarithmic factors, then with $z$ since $\ell(y)^{A-1}/\sqrt{L(y)}$ is eventually increasing and positive on $[1,\infty)$.

For (7) apply the same identity to the completely multiplicative weight $W(n)\gamma^{\Omega_X(n)}$. Its harmonic sum is at most
$$
 \prod_{p\le H}(1-W(p)\gamma^{\mathbf1_{p\le X}}/p)^{-1}
 \ll\ell(H)\ell(\min(H,X))^{\gamma-1}.
$$
The prime-power estimate still applies, now with geometric ratio $e^{1/2}/2$. Both inequalities for $1\le H<2$ follow directly.

## 4. Counting the primitive shapes

Here we recast the joint prime-count argument of [Koch, RATE, section 3](https://doi.org/10.5281/zenodo.25133152) with (5). For large real $X$ consider $1\le u<v<2X$, $(u,v)=1$. Set $Z=X^{1/K}$ with an absolute constant $K$ sufficiently large for (5). From the increasing list of distinct odd primes at most $Z$ dividing $uv(u+v)$ take the longest initial segment whose product $d$ does not exceed $X^{1/4}$. Let $j_1,j_2,j_3$ count the retained primes dividing $u,v,u+v$ respectively. The three factors are pairwise coprime. For **each** prescribed vector $\mathbf j$ the number $P_X(\mathbf j)$ of pairs satisfies
$$
 \theta^{j_1+j_2+j_3} P_X(\mathbf j)
 \ll X^2\ell(X)^{-\beta}L(X)^{-3/2}. \tag{9}
$$

If the whole list fits, use $R=Z$ and $\sigma=0$. Otherwise let $r$ be the first omitted prime, group by $\sqrt R<r\le R$ with $R=Z^{2^{-i}}\ge 2$, and put $\sigma=1/\log R$. In the second case $d>X^{1/4}/R$. In either case all retained primes are at most $R$. Given $d$ and the assignment of its prime factors to the three coordinates, the divisibility conditions give at most $d$ pairs of residue classes modulo $d$, since each prime prescribes one line.

In each residue pair the remaining two integer variables, after removing the residues and dividing by $d$, lie in a translated square of side $2X/d$. For each odd prime $p\le\sqrt R$ not dividing $d$, none of $u,v,u+v$ can vanish modulo $p$. The three lines have union size $3p-2$, unchanged by the invertible affine substitution. Thus $\eta_p=3/p-2/p^2\le7/9$. The side length is at least $X^{3/4}$, and $\sqrt R\le X^{1/(2K)}$. By (5) and the prime estimates, the number of possibilities for this assignment, summed over residue pairs, is
$$
 \ll \frac{X^2}{d\ell(R)^3}\prod_{p\mid d} h_p,\qquad
 h_p=(1-3/p+2/p^2)^{-1}.
$$
For small $R$ this follows by counting the box directly.

When there is an omitted prime, bound $d^{-\sigma}\le\exp(1-\log X/(4\log R))$ in $d^{-1}=d^{-\sigma}d^{\sigma-1}$. In the other case the extracted factor is 1. After multiplication by $\theta^{\sum j_i}$, the remaining sum of products of prime weights over assignments is bounded by
$$
 \prod_{i=1}^3 \frac{S^{j_i}}{j_i!},\qquad
 S=\sum_{3\le p\le R}\theta h_p p^{\sigma-1}
   =\theta\log\log R+O(1).
$$
Indeed, the unrestricted powers allow repeated primes and include each valid assignment with all permutations within each coordinate. The estimate for $S$ follows from $h_p=1+O(1/p)$ and $\sum_{p\le R}(p^\sigma-1)/p\ll1$. By Stirling's bound at the mode, $S^j/j!\ll e^S/\sqrt{1+S}$ uniformly, also for $0\le S\le1$. This gives the bound $O(X^2\ell(R)^{-\beta}L(R)^{-3/2})$ times the extracted factor. When $R=Z$, the logarithmic factors are comparable to those at $X$. For the other bands the factors needed to convert the bound to $X$ grow at most exponentially in $i$ because $\log X/\log R=K2^i$, while the extracted factor is $\exp(1-K2^i/4)$. Summing proves (9).

## 5. Constructing the weighted cover

Set $m=\log\log z$, $B=\lfloor A m+b\log m\rfloor$. Put in $H_V$ every positive integer $n$ with $\Omega_z(n)>B$. Call the other integers light. Also put in $H_V$ the largest entry of **every** triple of light integers with $V<v\le V^2$. The set is independent of $N$. A rough multiplier leaves all three counts $\Omega_z$ unchanged and preserves $v$, so this construction has the stated closure property.

The first part of the cover has weighted cost $O(Nw(V))$ by (6), since
$$
 A^{-B}\ell(z)^{A-1}L(z)^{-1/2}
 \ll (\log z)^{-(A\log A-A+1)}
      (\log\log z)^{-1/2-b\log A}.
$$
For the second part we may overcount the largest entries by summing over triples. Their weights satisfy
$$
 W(gv(u+v))\le W(g)(2V^4)^\xi\ll W(g).
$$
This is where using a scale ending at $V^2$ is useful.

Take blocks $X\le v<2X$ for $X=2^i V$, $i\ge0$, with $X\le V^2$, keeping the original restriction on $v$. The multiplier lies in $g\le H=N/X^2$, so assume $H\ge1$. For fixed $g$, set $k=\Omega_X(g)$. Since $X\le z$ and all the retained primes in (9) are counted by $\Omega_z$, lightness implies
$$
 l_{ij}=B-k-j_i-j_j\ge0\qquad(1\le i<j\le 3).
$$
This counts multiplicities from the multiplier even if a prime is shared with a primitive factor. For fixed $k$ the three nonnegative integers $l_{ij}$ determine $\mathbf j$ uniquely, and
$$
 \theta^{-\sum_i j_i}=q^{3B}\gamma^k q^{-\sum_{i<j}l_{ij}}.
$$
Summing (9) over all feasible vectors therefore costs at most the factor $q^{3B}\gamma^k(1-1/q)^{-3}$. Now (7) bounds the sum over $g$. The weighted cost of a block, divided by $N$, is
$$
 \ll q^{3B}\ell(X)^{-\beta}L(X)^{-3/2}
              \ell(\min(X,H))^{\gamma-1}
 \ll w(V)(\log V)^{-\gamma}\ell(\min(X,H))^{\gamma-1}.
$$
For the last inequality use $\log X\asymp\log V\asymp\log z$, $\beta-3A\log q=\delta+\gamma$, and $3/2-3b\log q=\nu$.

The blocks with $H\ge X$ contribute $O((\log V)^\gamma)$ to the sum of the last factor alone, since there are $O(\log V)$ blocks. For the rest, $1\le H<X\le V^2$ and successive $H$ decrease by a factor of four. Thus the same sum is $O(\sum_{i\le O(\log V)}(1+i)^{\gamma-1})=O((\log V)^\gamma)$. This proves (1), and completes the proof.

## 6. A uniform version

Let $\mathcal H_N(S)$ have all vertices $1,\ldots,N$, including isolated vertices. Its edges are all multiples within this range of shapes from an arbitrary fixed set $S$ of primitive shapes. Let $\Phi$ be an isomorphism-invariant real functional of finite hypergraphs with the following properties.

* It is additive over disjoint unions.
* Adding edges on a fixed vertex set never decreases it.
* Adding one vertex, together with any incident edges, changes it by a number in $[0,1]$.

Then there is a limit $L(S,\Phi)$ and, **uniformly** over all such choices,
$$
 \left|\frac{\Phi(\mathcal H_N(S))}{N}-L(S,\Phi)\right|\ll w(N).
$$
Indeed, in section 1 take the value at cutoff $V^2$ minus that at $V$ on smooth labels. It is nonnegative by edge monotonicity. Omitting all labels of the cover leaves identical induced hypergraphs and changes each value by between zero and the number omitted. This proves the same bound on $D$. Its jumps have absolute value at most one. Every restriction to a rough part is isomorphic after division to its smooth-label model. Thus additivity gives (2) and all estimates are unchanged, including the uniform bound at the fixed starting cutoff. The full problem uses $\Phi=$ minimum number of vertices meeting all edges.

Examples include minimum vacancies plus any fixed nonnegative penalty per occupied edge, and the negative logarithm of the probability of legality for a Bernoulli sample with parameter $0<p<1$, divided by $-\log(1-p)$. For the latter, adding a vertex multiplies the probability by a number between $1-p$ and 1, by forcing absence and by restriction, respectively. The expected minimum deletions in the induced hypergraph on a Bernoulli sample, divided by $p$, is another example by coupling the samples. [Koch, Limits](https://doi.org/10.5281/zenodo.25133152) gives the underlying qualitative limit arguments. [Applications](APPLICATIONS.md) derives quantitative statements for a prescribed number of violations and for counting legal sets of a given size.

## Sources and reproducibility

* W. Howe, G. Huffman, J. Kohlmeyer and L. Kruer, [An Explicit Removal Estimate for Reciprocal-Sum-Free Sets](https://hexagonmath.org/pdf/2611.00752v1), especially sections 2 and 8.
* B. L. Koch, [supplement for Erdős problem 302](https://doi.org/10.5281/zenodo.25133152), file **proofs/connected-density/RATE.md** inside the supplement. We owe the simultaneous counts, geometric atom argument and three slack sums to this work.
* D. Rosa, [An explicit finite-size bound for Erdős problem 302](https://github.com/davidautentico/erdos_problems_from_jaen/blob/main/problems/302/proofs/rate.md).
* J. B. Rosser and L. Schoenfeld, [Approximate formulas for some functions of prime numbers](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf), Illinois J. Math. 6 (1962), 64–94.

The checker [constants.py](constants.py) verifies the stated numerical brackets with integer and rational arithmetic. The theorem is a written proof. It is independent of the finite certificates and of any imported numerical estimates for $C$.
