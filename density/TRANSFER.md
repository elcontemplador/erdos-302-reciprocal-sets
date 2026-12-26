# Moving the two partner thresholds and comparing count distributions

A conditional result for [Erdős problem 302](https://erdosproblemaday.com/problem/302).

**elcontemplador** · 26 December 2026 · Research with OpenAI Codex

## Result and dependencies

Write $f(N)$ for the maximum size of a subset of $[N]$ avoiding
$1/a=1/b+1/c$ with distinct $a,b,c$. Under the inputs below, we obtain
$$
 \liminf_{N\to\infty} f(N)/N\ \ge\
 5/8+6639873687293560272\cdot10^{-22}
 \ >\ 0.62566398.
$$
This does not determine the limiting density. The numerical conclusion
is conditional. We prove a transfer of bounds on **individual losses**
in an earlier construction. Knowing only an earlier numerical bound
for $f(N)$ would not suffice.

For large-shape removal we use [our proof](../rate/RATE.md#13-short-intervals-and-summation).
The remaining inputs are the per-count loss estimates and positive-payoff
tail estimate in [B. L. Koch, version 2.0, Supplement A](https://doi.org/10.5281/zenodo.25133152),
as sharpened in
[Bitmatico, §§4–8](https://doi.org/10.5281/zenodo.25508374), and their
correct numerical evaluation in the 196-row GJQ certificate. Here
an unconditional per-count estimate means an upper bound on the joint mass of
a mark and the indicated count, before imposing any survival history.
It is independent of the vector of earlier lower bounds. We specify
exactly which properties are needed in §§2 and 4.

Three changes are combined. We observe a martingale only when needed
and account for the excess at its first crossing. We allow two partners
to have opposite integer shifts of a common count threshold. Finally
we compare the propagation of counts to a sharper lower kernel without
recomputing the loss table.

## 1. Setup

Start with the odd numbers through $N/4$ and all integers above $N/2$.
Additional offers are odd a at positions
$$
 a/N=1/2-y\qquad\text{or}\qquad a/N=1/4+y/2,\qquad
 0<y\le 166666/10^6 .
$$
Their total density in a row of depths $(l,h]$ is $3(h-l)/4$.
Use the nondecreasing thresholds R of Bitmatico's rows.

Write a forbidden triple in increasing order and put
$(a,b,c)=g(uv,u(u+v),v(u+v))$ with coprime $1\le u<v$.
Indeed $b/c=u/v$ determines this form by divisibility. We have
$b<2a<c$, so a is odd and then b,c are both even. They exceed $N/2$,
which forces $a>N/4$, so a is an offer. The ratio $u/v$ is at least
$(1-2y)/(1+2y)$ by the bound on c in the first strip or on b in the second.

Fix a sufficiently large finite W and consider shapes with $v\le W$.
Let $\Omega_x$ count the odd prime factors at most x with multiplicity.
On each fixed interval of relative positions and parity, their limiting
valuations are independent with $\Pr(\nu_p\ge k)=p^{-k}$ for odd p.
This follows by the Chinese remainder theorem with truncated valuations,
then geometric tail bounds. Put
$$
 z=127/100,\quad D(x)=\prod_{2<p\le x}\frac{p-1}{p-z},
 \qquad M_x(n)=z^{\Omega_x(n)}/D(x).
$$
This is a nonnegative mean-one martingale over the primes. Use the times
$X_i=\exp(\exp(5.713+i/2))$ for $0\le i\le790$, then every prime above
$X_{790}$ through $2W$, taking $W>X_{790}$. At an even position in a cell
C erase the number at the first retained time with $M_x\ge S_C$.

As in Supplement A §2, observe a shape at $X_0$ when
$\log\log v<5.71$, then at $X_{i+1}$ when
$5.71+i/2\le\log\log v<5.71+(i+1)/2$ for $0\le i<790$.
The later shapes use $\max(X_{790},u+v)$. Each observation includes the
odd primes of $uv(u+v)$, and the martingale is constant between primes.

For an offer in a row with threshold R, try each odd coprime shape
satisfying the ratio bound and $uv\mid a$. Form its two partners even
if they are out of range. At its assigned time x, mark the offer if
$$
 \Omega_x(b)+\Omega_x(c)\le 2\lfloor\log_z(RD(x))\rfloor.       \tag{1}
$$
Keep only unmarked offers. In particular these marks do not use any
information about the actual erasure history of the two partners.

## 2. Why the imported estimates apply to (1)

The test (1) can mark more offers than the two individual tests in
Supplement A. We check the use of these tests in the loss estimates.
Write $B,C',D'$ for the odd counts of $u,v,u+v$ and $K=\Omega_x(g)$.
The candidate count is $n=K+B+C'$ and the left side in (1) is
$2K+B+C'+2D'$.

The entrance and two-prime bounds in Supplement A §§3–4 ignore the
partner tests. In §5 let H be the integer majorant there for the floor in
(1). For $q>1,r\ge1$ put $\theta=1/(qr)$, $\tau=1/r^2$ and
$\gamma=1/(qr^2)$. The inequality used for undoing the tilt follows from
(1) alone:
$$
 \gamma^{-K}=q^K r^{2K}
 \ \le\ q^n r^{2H}\theta^{B+C'}\tau^{D'} .
$$
This gives the identical tilted atom bound and shape sum, including
the refinements of Bitmatico. A separate bound on the larger of B
and C' is unnecessary.

In §6 put $Z_*=X_{790}$ and let $z_t=1.1705$. For a fixed integer J
the second martingale, on offers, is
$$
 T_x=z_t^{\Omega_x(a)-J}D_{z_t}(Z_*)/D_{z_t}(x),\qquad x\ge Z_*,
$$
where $D_{z_t}$ replaces z in D by $z_t$. On offers surviving through
the discrete steps, before processing late marks tied at $Z_*$, use the
signed payoff $\mathbf1_{\{T_{Z_*}<1\}}(1-T_{2W})$.
Retain $K+B+C'\le H'$ from positivity of the offer payoff.
Now use $2K+B+C'+2D'\le2E'$ for the same real envelope
$E'\ge\log_z(RD(x))$. If there is a feasible nonnegative integer K, let
m be the largest under these two inequalities. With the tail base
$z_t=1.1705$, put $x_0=z_t^{m+B+C'-H'}$ and $a_0=\log q/\log z_t$.
Then
$$
 \gamma^{-m}\le
 q^{H'} r^{2E'} \theta^{B+C'}\tau^{D'} x_0^{a_0}.
$$
Summing the charges for $K=m-j$ and maximizing over $0\le x_0\le1$
uses the same bounds. Section 7 only estimates shape sums.

For the time dependence, reveal the position, strip and valuations of
the offer through x. The divisibility and count tests above are measurable
at x. Thus the mass surviving earlier marks advances by an independent
increment before deducting an unconditional upper bound for the new marks.
In the tail, order shapes by x, breaking ties in a fixed order. On a
first mark, the conditional expectation of the signed terminal payoff
is its value at x. Bound it above by its positive part and replace the
first-mark event by the single mark, dropping all previous survival
conditions. Only then use the unconditional law of g given $uv\mid a$.
This explains why the change in (1) leaves the specified estimates applicable.

## 3. Protecting a pair by opposite shifts

Partition normalized even positions in $(1/2,1]$ into cells.
For positions $s,t$ the candidate position is $\xi=st/(s+t)$
and the depth is $\min(2\xi-1/2,1/2-\xi)$. For cells $(a,b],(c,d]$,
a lower bound on the depth is
$$
 \min\big(2ac/(a+c)-1/2,\ 1/2-bd/(b+d)\big).
$$
Take the threshold R of the first row whose right endpoint is at least
this lower bound. If there is no such row, no offer is possible.
Otherwise the actual row threshold is at least R.

For every pair of cells, repetitions allowed, verify the existence of
an integer k with
$$
 S_C\le Rz^k,\qquad S_D\le Rz^{-k}.                             \tag{2}
$$
Orient the larger threshold first and test the least nonnegative integer
meeting the first inequality. If both partners survive, their counts
at the shape observation are strictly below $\log_z(RD(x))+k$ and
$\log_z(RD(x))-k$ respectively. Since k is integral, their sum satisfies
(1), so a real conflict would have marked its offer. The finite rational
test (2) is done on all pairs in shift.json.

The [first-crossing calculation](CROSSING.md) gives a lower bound $h(S)$ for
the expected excess $M-S$ at the first crossing up to $X_{790}$.
Stopping at the first retained crossing or the final horizon gives
$$
 S\Pr(\text{any crossing})+h(S)\le1 .
$$
Consequently the erasure cost is at most
$C_1=\sum_C |C|(1-h(S_C))/(2S_C)$.
The earlier cost was $C_0=\sum 3(h-l)/R$ over the rows.
The rational check gives $C_0-C_1\ge566580157767461933\cdot10^{-22}$.

## 4. A comparison for the flow of counts

Here are the additional numerical hypotheses on the imported certificate.
For each row its lower vectors $m_i(n)$ are nonnegative, the initial
vector has total mass at most one, and for $i<790$
$$
 m_{i+1}(n)\le\left[\sum_{j=0}^{12} w_j m_i(n-j)-L_i(n)\right]_+,
 \qquad
 w_j=e^{-0.500012}\frac{0.499988^j}{j!},                        \tag{3}
$$
where $L_i(n)\ge0$ upper-bounds marks as in §2 at every retained state.
Unretained states are zero. The initial lower bound applies after the
first observation, and $m_6$ vanishes above 39. In the GJQ calculation
this last fact follows from the count cap
$\lceil(6/5)\,8.713\rceil+28=39$.
Freeze J and the chosen tail alternative in each row at the witnesses
recorded in Bitmatico’s `code/logs/result_final.log`. The certified row
survival uses $\sum_n m_{790}(n)p_n-L_*$ for payoffs
$0\le p_n\le1$ and a nonnegative tail cost $L_*$ independent of the vector.
More precisely, the same lower bound applies if $m_{790}$ is replaced
by any proved lower vector at this time. Here $p_n=[1-z_t^{n-J}]_+$
or its lower rounding. The reported gain
$B_0=5954580153067979419\cdot10^{-22}$ satisfies
$$
 \sum_{\rm rows} \frac{3(h-l)}4\left(\sum_n m_{790}(n)p_n-L_*\right)
 \ \ge\ B_0+C_0.                                              \tag{4}
$$
In the original program the convolution, positive-payoff sum and row
contributions are rounded down. Prices and $4/R$ are rounded up.

For $i\ge6$ we have $\log X_i>6000$. The reciprocal-prime estimate
and the bound on higher jump intensities in the first-crossing calculation
allow an error of $\epsilon=3\cdot10^{-8}$ instead of $0.000012$.
In particular, $1/6000^2+10^{-12}<\epsilon$. Every true increment
probability for $0\le j\le12$ is at least $A\lambda^j w_j$, where
$$
 A=1+0.000012-\epsilon,\qquad \lambda=(0.5-\epsilon)/0.499988 .
$$
Use $e^x\ge1+x$ for the first factor.

By induction the actual surviving mass at time $i\ge6$ and count n
is at least $A^{i-6}\lambda^{(n-39)_+}m_i(n)$. This holds at 6 by the cap.
Each convolution term acquires the required factor since
$j+(n-j-39)_+\ge(n-39)_+$. Subtracting the same nonnegative upper
cost and taking positive parts preserves this comparison for a factor
at least one. At a discarded state the claim is automatic.

Set $c_n=A^{784}\lambda^{(n-39)_+}$ and $c=c_{346}$. In each row the
additional survival contribution is at least
$$
 (c-1)\sum_n m_{790}(n)p_n
 -\sum_n (c-c_n)_+ m_{790}(n).
$$
The second term is bounded by
$P=\mathbb E[(c-c_Y)_+]$ with $Y$ Poisson of mean 395.
Indeed (3) is bounded above by iterating the full Poisson(1/2) kernel,
ignoring losses, since $w_j$ is at most its probability at j.
The resulting count is an initial nonnegative count plus a Poisson(395)
variable, with initial mass at most one. Apply the decreasing
nonnegative function $(c-c_n)_+$. Thus by (4) the net additional
contribution is at least
$$
 (c-1)(B_0+C_0)-\frac{3\cdot166666}{4\cdot10^6}P
 \ \ge\ 118713376458118920\cdot10^{-22}.
$$
In flow.py the positive factor c is rounded down for the gain and
the differences $c-c_n$ are rounded up for the penalty.

## 5. Conclusion

Add the savings from §§3 and 4 to $B_0$ once each. Take N to infinity
first at fixed W, then remove the remaining shapes $v>W$ at a cost
$o_W(1)N$ by [the weighted cover](../rate/RATE.md) and let W tend to infinity.
This proves the conditional bound at the start. The earlier threshold
cost and the payoff transport are separate terms in the same inequality.

## Checks and attribution

The 196 triples of integers in [rows_final.json](rows_final.json) are
unchanged from [Bitmatico's GJQ data](https://doi.org/10.5281/zenodo.25508374),
derived from [Koch](https://doi.org/10.5281/zenodo.25133152).
Attribution, sharing terms and the scope of the calculation are in
[the replication notes](README.md).
