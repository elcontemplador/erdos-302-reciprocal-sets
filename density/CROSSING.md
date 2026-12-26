# First crossings on a discrete observation schedule

This appendix uses the parity model, $M_x$, $D(x)$ and the times $X_i$ from [TRANSFER.md](TRANSFER.md). A single positive threshold $R$ here is any one of the cell thresholds $S_C$ in that note.

## Cost of a crossing

For a fixed threshold R let $\tau$ be the first retained time with $M\ge R$.
Stop at the end if there is no hit. By bounded stopping or by conditioning
on each of the finitely many first-hit events,
$$
 R\Pr(\text{hit})+\sum_{i=0}^{790}
  \mathbb E[(M_{X_i}-R)\mathbf 1_{\tau=X_i,\ \text{hit}}]\le1 .
$$
Only discrete early hits enter the excess. All later ones still cost at least
R. The result holds uniformly as the finite observation horizon increases.
Write $h(R)$ for any certified lower bound on the displayed sum.
The cost over a cell of length $d$ is at most $d(1-h(R))/(2R)$, since half of the integers there are even in the limit.

## Computation of h(R)

Write $D_i=D(X_i)$, and use rational enclosures $L_i\le D_i\le U_i$.
Let $m_i(n)$ be a lower bound for the mass of paths of count n at $X_i$
kept by the following rule at earlier times. Record the lower bound
$$
 \sum_{n:\ z^n\ge R U_i}m_i(n)(z^n/U_i-R)
$$
for the excess of first hits at time i, then keep for the next step only
states with $z^n<R L_i$. Dropped states in the uncertainty interval
contribute nothing. All retained states certainly missed. Round upper and
lower bounds on powers of z outwards for these comparisons.
The initial vector is a lower bound through count 44 and zero thereafter.
Independent increments advance the retained vector by convolution using
the lower kernel $e^{-0.500012}(0.499988)^j/j!$ for $0\le j\le12$ and zero
elsewhere.

For clarity, let $S_j(x)=\sum_{2<p\le x}p^{-j}$. By
[Rosser and Schoenfeld (1962), Thm 5](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7)
and $0.26149<B_1<0.26151$, the difference between $S_1(X_i)$ and
$5.713+i/2+B_1-1/2$ is at most $1/(2\cdot300^2)$.
The step increment of $S_1$ is therefore within $1/90000$ of $1/2$.
The pgf of a step is the exponential of
$\sum_{j\ge1}(s^j-1)(S_j(X_{i+1})-S_j(X_i))/j$.
The higher intensities sum to at most
$\sum_{m>X_i}1/(m(m-1))=1/\lfloor X_i\rfloor<10^{-12}$.
Keeping only unit jumps proves the kernel bound.

For each $2\le j\le44$ enclose $S_j(X_i)$ by summing odd primes to
$P=10000$ with rounding and adding $P^{1-j}/(j-1)$ only for the upper
bound. Use
$$
 \log D_i=\sum_{j\ge1}(z^j-1)S_j(X_i)/j,\qquad
 p_0=\exp(-\sum_{j\ge1} S_j(X_0)/j),\quad
 n p_n=\sum_{j=1}^n p_{n-j} S_j(X_0).
$$
The last two describe the initial count probabilities, by logarithmic
differentiation of the generating function. For $s=1,z$, a common bound for
the tail of $\sum s^j S_j/j$ beyond $J=44$ is
$(s/3)^{J+1}(1+3/J)/((J+1)(1-s/3))$ by geometric and integral estimates.
The log enclosures for $D_i$ are affine in i with slope $0.135$ since
the same bounds apply to higher sums at every i. Only the enclosures,
not the actual log moment, are taken affine.

All final calculations in overshoot.py use integers or fractions. The
positive exponential series has its first omitted term bounded onwards
by a geometric series. The scale $Q=2^{56}$ represents probabilities by
rounding down. To convolve, pack each coefficient as a digit in base
$2^{114}$. Each product coefficient is at most $Q^2$, hence no carries.
After shifting right 56 bits, the low 56 bits of each digit give the
rounded coefficient since the input masses each sum to less than Q.
A mask retains only those digits for safe states. The sum of certified
excesses is rounded down in units of $1/Q$. Each cell is weighted by its
exact rational length.
