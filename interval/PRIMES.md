# A large-prime recurrence with overlapping blocks

**elcontemplador · Erdős problem 302 · December 2026**

## Result

Write $f(N)$ for the maximum size of a subset of $[1,N]$ containing no three distinct numbers satisfying $1/a=1/b+1/c$. Define
$$
 B(N)=\left\lfloor\frac{N+1}{2}\right\rfloor+
       \left\lfloor\frac{\lfloor N/4\rfloor+1}{2}\right\rfloor .
$$
Let $\alpha$ be the unique root in $(0,1)$ of
$$
 \int_0^{1/2}\frac{s^{-\alpha}}{1-s}\,ds=1 .
$$
In particular $0.222820<\alpha<0.222821$. We use $\log$ for natural logarithms and $\log_2$ for base two.

**Theorem.** For every integer $N\ge 2^{40}$,
$$
 f(N)\ge B(N)+0.305\,N(\log_2 N)^{-\alpha}. \tag{1}
$$
In addition, the following bounds hold at **every** integer height in the indicated ranges.

| Range | Lower bound for $f(N)/N$ |
| --- | --- |
| $1\le N<2^{57}$ | $>0.75$ |
| $1\le N<2^{340}$ | $>0.7085$ |
| $1\le N\le 2^{512}$ | $>0.70$ |
| $1\le N\le 2^{1024}$ | $>0.69$ |
| $1\le N\le 2^{2048}$ | $>0.68$ |
| $1\le N\le 2^{65536}$ | $>0.65$ |
| $1\le N\le 2^{4194304}$ | $>0.635$ |

The proof is computer-assisted, using explicit sets of integers, elementary inequalities and published estimates for reciprocal primes. The power saving over $5/8$ goes to zero. This is an all-height **finite** bound, with no improvement to the limiting constant implied by (1).

[B. L. Koch, Bounds for Erdős Problem 302, version 2.0, Theorem 1](https://doi.org/10.5281/zenodo.25133152) uses the disjoint blocks of multiples of primes above $\sqrt{2N}$ and obtains $f(N)>0.68N$ for $2^{30}\le N<2^{406}$. Our changes are a lower prime threshold, a charge for the overlaps, a sum over level sets using harmonic prime bounds, and a moment argument for all subsequent heights. The finite sets are generated afresh. For comparison, at $N=200\cdot 10^{100}<2^{340}$ the second row gives $f(N)>141.7\cdot10^{100}$.

## 1. Which large prime blocks can we use?

Work at real height $X$ and write $N=\lfloor X\rfloor$. Start with Cambie's set $A_0$, the odd numbers through $N/4$ and all integers in $(N/2,N]$. It has $B(N)$ elements. In any triple written in increasing order we have $a<b<2a<c$. Thus if all three entries were present, $a$ would be odd, and $bc=a(b+c)$ would force $b,c$ both even. They would be above $N/2$, forcing $a>N/4$, a contradiction. Equivalently, one can use the cutoffs $X/4,X/2$ in $A_0$, since their floors are unchanged.

Let
$$
 G(X)=\frac{f(\lfloor X\rfloor)-B(\lfloor X\rfloor)}X,\qquad
 Y=\sqrt{X/\kappa},\qquad 1\le\kappa\le 3/2 .
$$
For $X\ge 2^{22}$ we claim
$$
 G(X)\ge\sum_{Y<p\le X}\frac{G(X/p)}p
       -\frac12\left(\sum_{Y<p\le X/Y}\frac1p\right)^2 . \tag{2}
$$
Both sums are over primes. For $\kappa=1$ the second sum is empty.

For each prime $p>Y$ up to $X$, take a maximum legal set through $X/p$ and multiply it by $p$. Use this set on the numbers belonging to the block of multiples of $p$ alone. Delete every number belonging to two blocks. Elsewhere keep $A_0$.

To check legality, write a triple as
$$
 (a,b,c)=g(uv,uw,vw),\qquad w=u+v,\quad 1\le u<v,\quad (u,v)=1 .
$$
This follows by reducing $b/c$ to $u/v$ and using $(uv,w)=1$. No prime $p>Y$ can divide $g$ in a surviving triple, since the entire triple would lie in its block. We have $u^2<X/2$, $v^2<X$, $w^2<2X$. Hence $u<Y$, and a prime greater than $Y$ dividing $v$ or $w$ must equal that factor. If neither factor is such a prime, all three entries would belong to $A_0$.

* If $w$ is a prime above $Y$, then $a$ is even because $u+v$ is odd. Also $a<X/2$. For $a$ to be present, a prime above $Y$ must divide $a$. Only $v$ can supply it. Then $c$ belongs to both blocks and was deleted.
* Otherwise suppose $v=p>Y$ is prime. Because $vw>p^2>2X/3$, we have $g=1$. The number $b=u(u+p)$ is even, and
$$
 b\le (X/p-p)(X/p)=X(X/p^2-1)<X/2 .
$$
Neither $u$ nor $w$ supplies a prime above $Y$ in this case. Thus $b$ is absent.

For counting, the restriction of $A_0$ to each block is exactly its scaled version because $p$ is odd. Its individual gain is $f(\lfloor X/p\rfloor)-B(\lfloor X/p\rfloor)$. If distinct primes $p,q>Y$ divide an integer up to $X$, that integer must be $pq$ since $pq>2X/3$. It was originally in $A_0$. Thus the gain on the exclusive part of each block is at least the gain on the entire block, since the shared entries could only have nonpositive individual gains. The loss of each shared entry is charged once. Divided by $X$, the number of such entries is at most the sum of $1/(pq)$ over the possible unordered pairs. Dropping $pq\le X$ but retaining $p,q\le X/Y$ gives the square in (2). This proves the claim.

## 2. Direct finite data

We supply 32 sets for each $j=5,\ldots,23$. Their heights are $1,\ldots,32$ for $j=5$, and $(33+i)2^{j-6}$ for $0\le i<32$ otherwise. Each data file, for instance **j23.xz**, expands to one little-endian 32-bit word per integer from 1 through $2^j$. A bit denotes membership in the corresponding set. [finite.py](finite.py) checks heights, counts the bits independently, and requires the bitwise AND at the three entries of each triple to be zero. The enumeration uses $w\le\sqrt{2\cdot 2^j}$, $w/2<v<w$, $(w,v)=1$ and all allowed multipliers. It therefore tests all possible triples.

For consecutive heights $n_1,n_2$ with set sizes $a_1,a_2$, a lower bound for $f(n)$ throughout the intervening integers is
$$
 \max(a_1,n-n_2+a_2).
$$
Use the first set, or restrict the second one. We also take the maximum with $B(n)$. This calculation checks $f(n)>3n/4$ for the entire direct range. No optimality assumption on any input set is needed.

Put $x=\log_2 X$. The calculation first bounds $G(2^x)$ from below by a nonnegative step function $q(x)$ on $0\le x<23$, using zero before 1. On a grid cell $[l,h)$ take the minimum over $\lfloor 2^l\rfloor\le n<2^h$ of the certified surplus at $n$ divided by $\min(n+1,2^h)$. The grid spacing is $1/64$. Endpoints are bounded by repeated integer square roots and all divisions use directed rounding. In particular the denominator is rounded up. The profile is stored in units of $10^{-12}$.

## 3. Propagating the profile

We use explicit bounds on the error
$$
 E(t)=\sum_{p\le t}\frac1p-\log\log t-M
$$
with the same Meissel–Mertens constant $M$ throughout. For $L=\log t$ our bounds are as follows.

* For $t\ge2^{22}>2\,278\,383$ use $|E(t)|\le 1/(5L^3)$ from [Dusart 2018, Theorem 5.6](https://doi.org/10.1007/s11139-016-9839-4). [Fan, note 1](https://arxiv.org/pdf/2306.03347#page=5) discusses the corrected input to Theorem 4.2 and specifically confirms the validity of Theorem 5.6.
* At smaller $t$ use $-E(t)\le 1/(10L^2)+4/(15L^3)$, and the same upper bound for $E(t)$ if $t\ge 2^{14}>10\,372$, by [Dusart 2010, Theorem 6.10](https://arxiv.org/pdf/1002.0442#page=10).
* Otherwise use $E(t)\le 1/(2L^2)$ by [Rosser and Schoenfeld 1962, Theorem 5](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7). All endpoints here exceed $2^{10}$.

Let $E_+(s),E_-(s)$ denote the stated upper bounds on $E,-E$ with $t=2^s$, replacing $L$ by $0.693s$ for safety. They hold for **any** $t\ge 2^s$, by monotonicity of each bound and the stated validity ranges. We use no approximation of $M$.

Take $\eta=37/64$ and $\kappa=2^\eta<3/2$, the last inequality following from $2^{101}<3^{64}$. Suppose we have certified $q$ up to $a$ and want a constant bound on $a\le x<b$ with $b+\eta<2a$. In (2) only arguments
$$
 t=\log_2(X/p)<(x+\eta)/2
$$
are used, so the existing profile suffices. Decompose $q$ on $[0,a)$ as a **sum** of weighted interval indicators. At each level take the contiguous intervals on which the profile is at least that level, and sum over differences of consecutive distinct levels. Equivalently, [renewal.py](renewal.py) keeps a stack of increasing heights. A rise opens an interval. A fall closes the lost layers up to that point and keeps the remaining layers open at their original starts. Inserting a final fall to zero gives the stated decomposition, as at each point the total of the open heights equals the profile.

For an interval $[l,h)$ in the decomposition, let $u(x)=\min(h,(x+\eta)/2)$. If $u(a)\le l$ simply use zero. Otherwise the contributing primes lie in
$$
 2^{x-u(x)}<p\le 2^{x-l}.
$$
The sum of their reciprocals is at least
$$
 \min_{z\in\{a,b\}}\log\left(\frac{z-l}{z-u(z)}\right)
     - E_-(a-l)-E_+(a-u(a)), \tag{3}
$$
or zero if this is negative. Indeed $x-u(x)$ is increasing. Before clipping stops, the ratio $2(x-l)/(x-\eta)$ is increasing since $l\ge1>\eta$. Once $u(x)=h$ the ratio is decreasing. Its minimum is therefore at an endpoint. This lets us pay rounding and prime errors on whole intervals of the decomposition.

The overlap cost is bounded above by
$$
 \tfrac12\left(\frac{2\eta a}{a^2-\eta^2}
       +E_+((a+\eta)/2)+E_-((a-\eta)/2)\right)^2 . \tag{4}
$$
For the two prime endpoints $X/Y$ and $Y$, the main term is $\log((x+\eta)/(x-\eta))\le 2\eta x/(x^2-\eta^2)$, decreasing in $x$. The arguments of $E_+$ and $E_-$ come from the large and small endpoints respectively.

Multiply the positive part of (3) by each interval's weight and sum, then subtract (4) and round down to get the next profile value. The grid steps beginning at 23, 64 and 128 are $1/16$, $1/4$ and $1/2$, respectively, through 512. The only required lower logarithm of a ratio is computed as $2\operatorname{atanh}(z)$, with $z$ equal to the difference over the sum. The implementation uses the positive series up to degree 13, rounding down. It rounds the prime errors and overlap charge up. This proves the profile by induction over grid cells.

## 4. Extending to every subsequent height

For clarity, put $c=0.305$, $T=192$, $H=512$ and $m=12$. Numerical inequalities in this section are checked by [endpoint.py](endpoint.py). The defining integral for $\alpha$ increases continuously from $\log 2$ to infinity. Its series is
$$
 2^\alpha\sum_{j\ge1}\frac{2^{-j}}{j-\alpha}.
$$
Using 48 terms, with a bound $2^{-48}/48$ on the unscaled remainder, gives the stated bracket. On the finite grid $40\le x<H$ we check $q(x)\ge c x^{-\alpha}$ using each cell's left endpoint.

Now use (2) with $\kappa=1$, so there is no overlap loss. At $x\ge H$ assume the power bound for the needed smaller arguments $T\le t<x/2$. This induction is justified on successive intervals $[H,2H),[2H,4H),\ldots$. Put
$$
 u(t)=\begin{cases}
 q(t)&0\le t<T,\\
 c t^{-\alpha}&T\le t\le x/2 .
 \end{cases}
$$
Let $A$ be the sum of the rectangle heights in the decomposition of $q$ on $[0,T)$. A weighted interval in $[0,x/2)$ of height $v$ contributes at least its integral against $dt/(x-t)$ minus $10v/x^3$ to the sum in (2). Indeed, both prime endpoints are at least $2^{x/2}$ and $2\cdot(1/5)(2/\log 2)^3<10$. The decreasing power segment can also be integrated over its level intervals, each beginning at $T$, with total weight $cT^{-\alpha}<c$. More explicitly, on $[T,x/2)$ use
$$
 ct^{-\alpha}=\int_0^{cT^{-\alpha}}\mathbf 1_{\{t<(c/v)^{1/\alpha}\}}\,dv .
$$
Hence
$$
 G(2^x)\ge\int_0^{x/2}\frac{u(t)}{x-t}\,dt-\frac{10(A+c)}{x^3}.
$$
The integral with $u(t)$ replaced everywhere by $ct^{-\alpha}$ equals $cx^{-\alpha}$ by the defining equation. To compare the two, define
$$
 M_j=\int_0^T(q(t)-ct^{-\alpha})(t/T)^j\,dt .
$$
For $0\le j<m$ the checker gives $M_j\ge0$. Expand $x/(x-t)$ in powers of $t/x$ and keep the first $m$ terms. For the remainder use $q\ge0$ and $r=T/H<1$. Thus
$$
 x\int_0^T\frac{q(t)-ct^{-\alpha}}{x-t}\,dt
 \ge M_0-\frac{cT^{1-\alpha}r^m}{(m+1-\alpha)(1-r)} .
$$
The right side exceeds $10(A+c)/H^2$. This closes the induction. The contribution of $q$ to each moment is a finite sum of rational numbers. The power integrals are bounded using the root bracket, rational bounds on $\log$ and the positive exponential series with a geometric remainder estimate.

## 5. Translating back to integers

For integer $N$, $B(N)\ge 5N/8-1/4$ by reduction modulo eight. At $N<2^{23}$ use the direct check. On $23\le\log_2 N<512$ take the minimum profile value over the relevant cells, allowing a loss of $1/(4\cdot 2^{23})$. For larger heights use (1), the upper bound $0.222821$ on $\alpha$ and the same allowance. This proves the table. All finite sets used here are supplied in the 19 data files. No hypothesis on the structure of extremizers is required.
