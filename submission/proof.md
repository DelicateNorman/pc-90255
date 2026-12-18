# A sharp comparison for random covers in the ice model

**PC-90255: Xinglang Zhang and Zhiqing Cui**

## 1. Scope

Use the conventions of Srimani, Verstraëte and Yang [1] and PC-90255 [2]. Fix an even $d\ge4$, and put $q=d-1$. On a $d$-regular pseudograph with $n$ vertices write
$$
 S_d(n)=2^{-dn/2}\binom d{d/2}^n,\quad
 Z=\varepsilon/S_d(n),\quad F=\log Z,\quad L=\sum_C q^{-|C|}.
$$
Here $\varepsilon$ counts Eulerian orientations, with two choices of tail incidence on each loop. The sum counts each simple cycle once, including each loop and each pair of parallel nonloop edges. All edges are labeled. All logs are natural unless marked otherwise.

Let $B$ be any **connected** $d$-regular base pseudograph, with $b$ vertices and $m=db/2$ edges. Form a random $N$-lift $G$ by choosing a reference direction on each edge and using an independent uniform bijection of the two fibers of size $N$ to join its ends. For a loop use a uniform permutation of the same fiber, with incidences distinguished. Parallel edges get independent permutations. There is no conditioning on the lift being connected or simple. Write $n=bN$.

**Theorem.** Uniformly over these bases and $N\ge1$,
$$
 \mathbb E Z(G)\le C_d^b \sqrt N,\qquad
 \mathbb E L(G)\le \tfrac14\log n+C_d b . \tag{1}
$$
Consequently
$$
 \mathbb E\left|F(G)-\tfrac12\log n\right|
 +\mathbb E\left|L(G)-\tfrac14\log n\right|
 \le C'_d\big(b+\log\log(3n)\big). \tag{2}
$$
For $b=o(\log n)$ this gives
$$
 \frac{F(G)}{L(G)}\longrightarrow 2\quad\text{in mean absolute error and in probability}. \tag{3}
$$
In fact for $b\le A\log n$ there is a constant $c_{d,A}$ for which the probability of $F>c_{d,A} L$ is at most $1/n$ for large $n$. No expansion or mixing assumption on $B$ is used.

For every fixed base we also give an asymptotic equivalent of $\mathbb E Z$ and a base-independent constant term for $\log\mathbb E Z-\mathbb E L$ in (11). The two sides of (1) come from different counts: a sum over integer flows with a local square-root tilt, and a comparison of vertex and edge repetitions of projected walks. For the lower estimates we use [1, §4] and Zhu's preprint [3]. This is a **partial result** on Conjecture C. An exceptional set of covers remains possible, and for a general graph taking $N=1$ gives only an extensive upper bound.


## 2. Counting orientations

### Exact matching formula

Let $U$ be a uniform binary vector of length $d$ and weight $d/2$, and let $p_N(k_1,\ldots,k_d)$ be the point probabilities of a sum of $N$ independent copies of $U$. Use $h_N(a)=2^{-N}\binom Na$. Assign an integer $k_e\in[0,N]$ to each base edge. Its two incidence counts, in reference order, are $k_e,N-k_e$; write $k(v)$ for the resulting list at $v$. Keep just assignments satisfying $\sum_i k(v)_i=Nd/2$. Then
$$
 \mathbb E Z=\sum_{k}
 \frac{\prod_v p_N(k(v))}{\prod_e h_N(k_e)}. \tag{4}
$$
Indeed, independently at each lift vertex choose $d/2$ tail incidences uniformly. Across edge $e$ the bijection must match tails to nontails in both directions. Given the sets, the probability is zero unless counts are complementary and otherwise $1/\binom N{k_e}$, also for a loop. Conditional on the sets these constraints are independent. Multiply by the number of choices of sets and divide by $S_d(n)$ to get (4).

### A local bound

Write $D(x)=x\log(2x)+(1-x)\log(2(1-x))$, with $0\log0=0$. For $t_i=k_i/N$ we claim
$$
 p_N(k)\le C_d N^{-q/2}
 \exp\left(-\tfrac N2\sum_i D(t_i)-c_d N\sum_i(t_i-1/2)^2\right) \tag{5}
$$
with $c_d>0$. This is a strict gain over half the independent binomial cost.

Set $f_i(1)=\sqrt{2t_i}$ and $f_i(0)=\sqrt{2(1-t_i)}$, and put $R=\mathbb E\prod_i f_i(U_i)$. Realize $U$ by a uniform pairing of the $d$ positions, putting one unbiased one and one zero independently on each pair. The law is uniform by permutation symmetry. A pair $(i,j)$ contributes
$$
 r_{ij}=\sqrt{t_i(1-t_j)}+\sqrt{(1-t_i)t_j}\le1.
$$
Also $1-r_{ij}\ge(t_i+t_j-1)^2/2$: the squared total variation of the Bernoulli laws of parameters $t_i,1-t_j$ is at most $1-r_{ij}^2$ by Cauchy–Schwarz on the sums and differences of their square roots. For each pairing $1-\prod r_{ij}$ bounds the average of its individual deficits. Since each pair occurs with probability $1/q$, writing $u_i=t_i-1/2$ gives
$$
 1-R\ge\frac1{dq}\sum_{i<j}(u_i+u_j)^2
 \ge\frac{d-2}{dq}\sum_i u_i^2.
$$

Tilt the slice law by $\prod_i f_i/R$. On the event of the prescribed column sums over all $N$ trials the product of the unnormalized factors is exactly $\exp((N/2)\sum D(t_i))$. Thus $p_N$ is the tilted point probability times $R^N\exp(-(N/2)\sum D(t_i))$. Endpoint coordinates cause no division by zero on this event; if $R=0$ the event is impossible.

When some $|u_i|>1/4$, bounding the tilted probability by one and using half the strict gain absorbs $N^{q/2}$. Otherwise the tilted law gives every slice word probability bounded below by a positive constant depending only on $d$. In the first $q$ coordinates, support differences include all unit vectors (exchange with coordinate $d$). If $\phi$ is the tilted characteristic function on $[-\pi,\pi]^q$, expanding $1-|\phi|^2$ using two independent samples gives a lower bound $c\sum_i(1-\cos\theta_i)\ge c'\|\theta\|^2$. Fourier inversion then bounds each point probability of the sum by $C_d N^{-q/2}$. This proves (5).

### Summing over flows

Stirling's bounds including the endpoints give $h_N(a)\ge c N^{-1/2}e^{-N D(a/N)}$. Since $D(x)=D(1-x)$, the entropy terms cancel in (4). Write $z_e=k_e-N/2$. The summand is at most
$$
 C_d^b N^{(m-qb)/2}\exp\left(-c_d\sum_e z_e^2/N\right). \tag{6}
$$
The constraints say exactly that $z$ is a circulation. Fix a spanning tree. The $r=m-b+1$ chord coordinates determine all tree coordinates by successively balancing at leaves. Loops are chords. Drop the tree terms in the exponential and sum each chord over the entire translate $\mathbb Z-N/2$; each sum costs at most $C_d\sqrt N$. Since $m-qb+r=1$, the first bound of (1) follows.


### The leading constant for a fixed base

Let $M$ be the $m$-by-$r$ linear map extending prescribed chord values to a circulation, so its chord rows form the identity. With $\gamma=2(d-2)/d$, for fixed $B$,
$$
 \lim_{N\to\infty}\frac{\mathbb E Z}{\sqrt N}=
 \left[\sqrt d\left(\frac{2q}{\pi d}\right)^{q/2}\right]^b
 \left(\frac\pi2\right)^{m/2}
 \frac{(\pi/\gamma)^{r/2}}{\sqrt{\det(M^{\mathsf T}M)}}. \tag{7}
$$

For clarity, the whole unconstrained range of the chord lattice before enforcing $|z_e|\le N/2$ is $(\mathbb Z-N/2)^r$. Indeed any Eulerian orientation of $B$ yields a feasible circulation of values $\pm N/2$ by comparison with the reference directions. Every integer change of chord values produces integer changes throughout by leaf balancing. This proves the assertion even when $N$ is odd.

For the original slice law the covariance is $\sigma^2(I-\mathbf1\mathbf1^{\mathsf T}/d)$ with $\sigma^2=d/(4q)$, by constant sum and diagonal variance $1/4$. The first $q$ coordinates have covariance determinant $(\sigma^2)^q/d$, and their inverse covariance form on a centered displacement equals its **full** squared length divided by $\sigma^2$, restoring the last coordinate by zero sum. For $y_i=k_i-N/2$ with $y/\sqrt N$ bounded and $\sum y_i=0$ this gives
$$
 p_N(k)=(1+o(1))\sqrt d(2\pi N\sigma^2)^{-q/2}
           e^{-\|y\|^2/(2N\sigma^2)} .
$$
Indeed apply the inversion argument of (5) to the original law and rescale frequencies by $1/\sqrt N$. The centered characteristic function to power $N$ converges by Taylor expansion to the Gaussian transform, with an integrable Gaussian majorant; the unit phases for the specified displacement give uniform absolute errors after rescaling. On compact displacement sets the limiting density is bounded below. Stirling likewise gives $h_N(N/2+z_e)\sim(2/(\pi N))^{1/2}e^{-2z_e^2/N}$ there.

Each edge displacement is counted twice in the local squared lengths. Thus the remaining exponential is $\exp(-\gamma\|z\|^2/N)$. Sum on the chord lattice divided by $\sqrt N$ in each direction, meaning a Riemann sum of mesh $1/\sqrt N$. Every fixed compact set in those rescaled coordinates is eventually feasible, and (6) controls the tails by Gaussian sums uniformly over both lattice shifts. Integrating $\exp(-\gamma\|Mx\|^2)$ over $\mathbb R^r$ proves (7).


## 3. Counting simple cycles

Project a rooted directed simple cycle of length $j$ to a cyclically nonbacktracking closed walk $W$ on $B$, meaning reversal of the immediately preceding edge is forbidden also across the join. Use the two directions of a loop as inverses. Write $r_v$ for the number of visits to vertex $v$ and $s_e$ for the number of traversals of edge $e$ in either direction. Only consider walks with every $r_v\le N$. At each incidence of $e$ at $v$ the total usage is $s_e\le r_v$, and the $d$ incidence usages sum to $2r_v$. The two used incidences at a visit must be distinct. This applies also to loops.

With $(N)_h=N!/(N-h)!$, the expected weighted count at length $j$ is
$$
 \mathbb E[a_j(G)q^{-j}]=\frac1{2j q^j}\sum_W R(W),\qquad
 R(W)=\frac{\prod_v (N)_{r_v}}{\prod_e (N)_{s_e}}. \tag{8}
$$
Choose distinct fiber labels for visits to each vertex. The cycles prescribe $s_e$ distinct domain images with distinct target labels for each edge permutation, since no incidence is used twice at the same lifted vertex. The probability is $1/(N)_{s_e}$, independently over edges. Each simple cycle gives $2j$ rooted directed traversals, also for a loop and a digon.


### A penalty for spread among incidences

Put $f(h)=-\log((N)_h/N^h)$. The function $f(h)-h(h-1)/(2N)$ vanishes at zero and has nondecreasing increments, since $-\log(1-x)-x$ increases on $[0,1)$. For any such function $g$, $g(s)\le(s/r)g(r)$ for integers $0\le s\le r$, $r>0$. Apply this at $v$ with $r=r_v$ and sum over incidences, twice per edge overall. Using $\sum_v r_v=\sum_e s_e=j$ gives
$$
 -\log R(W)\ge\frac{\sum_v r_v^2-\sum_e s_e^2}{2N}
 =\frac1{4N}\sum_v\sum_{i\text{ at }v}s_{e(i)}(r_v-s_{e(i)}). \tag{9}
$$
At each vertex designate the two most used incidences, breaking ties arbitrarily. Every other incidence has usage at most $2r_v/3$. If $h_v$ is the sum of those other usages and $H_0=\sum h_v$, (9) yields
$$
 R(W)\le \exp[-H_0^2/(24bN)]
$$
since $h_v\le2r_v$. In particular $R(W)\le1$.

If $H_0<\delta j$, then for some designation of two incidences at every vertex fewer than $\delta j$ departures are outside those pairs. For fixed designations, run an ordinary nonbacktracking walk starting on a specified directed edge. At each of the next $j-1$ departures the conditional probability of staying inside is at most $2/q<1$. The probability of fewer than $\delta j$ outside departures is therefore at most
$$
 e^{\delta j}\big(2/q+(1-2/q)e^{-1}\big)^{j-1}
$$
by the exponential moment of minus the count. Fix $\delta>0$ sufficiently small depending only on $d$. Ignoring closure for this upper bound and taking the union over $\binom d2^b$ choices, the total $q^{-j}$ weight of such exceptional walks is at most $C_d b\exp(C_d b-c_d j)$ (there are $db$ first edges and $q$ continuations per step).


### Summing the lengths

Let $P$ be the base nonbacktracking transition matrix on directed edges, each allowed transition of probability $1/q$. All closed walks have total $q^{-j}$ weight $\operatorname{Tr}P^j\le db$. Hence for $J=\lceil\sqrt n+K_d b\rceil$, with $K_d$ sufficiently large, the contribution to (8) summed over $j>J$ is at most
$$
 C_d b \sum_{j>J}\frac{e^{-c_d j^2/n}+e^{-c_d j/2}}j=O_d(b).
$$
Here the two summands use $H_0\ge\delta j$ and the exceptional count, respectively; apply integral comparison from $\sqrt n$.

For the remaining lengths use $R(W)\le1$. The eigenvalue 1 of $P$ is simple: by the pseudograph determinant formula in [1, Proposition 3.1], with $A$ the adjacency matrix (two per loop),
$$
 \det(xI-qP)=(x^2-1)^{m-b}\det(x^2I-xA+qI).
$$
At $x=q$, connectedness makes the adjacency eigenvalue $d$ simple and its quadratic has distinct roots $q,1$. Thus the derivative on the left at $q$ is a nonzero integer, giving
$$
 \prod_{\lambda\ne1}|1-\lambda|\ge q^{-(2m-1)}
$$
for the eigenvalues of $P$ with multiplicity. For $|\lambda|\le1,\lambda\ne1$,
$$
 \operatorname{Re}\sum_{j=1}^J\lambda^j/j\le -\log|1-\lambda|+O(1).
$$
Indeed when $J|1-\lambda|\le1$ use the harmonic sum. Otherwise summation by parts bounds the tail by $2/(J|1-\lambda|)$ in the logarithmic series, with the unit-circle version obtained by radial limits. Summing the traces gives
$$
 \sum_{j=1}^J \frac{\operatorname{Tr}P^j}{2j}
 \le\tfrac12\log J+O_d(b)\le\tfrac14\log n+O_d(b),
$$
since $J/\sqrt n\le 2+K_d b$. This proves the second half of (1).


## 4. Passing to the logarithm and the ratio

We detail the use of the two lower bounds, since a lift may be disconnected and have parallel edges and loops. For fixed $d$ the main theorem of Zhu [3] gives
$$
 F\ge\tfrac12\log n-\tfrac12\log\log n-O_d(1)
$$
on every such graph for large $n$. We need only this logarithmic consequence, not the optimal numerical factor.

The simple-graph lower bound in [1, Theorem 1.2(2)] extends to our pseudographs:
$$
 L\ge\tfrac14\log n-\tfrac12\log\log n-O_d(1). \tag{10}
$$
Here is the small adjustment to [1, §4.2]. Use the largest odd cutoff $M_0\le\sqrt n/10$, $\sigma=n^{-1/2}$ and the cycle sum up to $M_0$. Assume it is below $\log n$, otherwise we are done. Repeatedly delete a vertex whose current truncated incident weight exceeds $\sigma$. After $s$ deletions $s<\sqrt n\log n$ and the original sum dominates $s\sigma$ plus the remaining truncated sum. The **remaining** graph $H$ is simple for all large $n$: any loop or digon alone would exceed $\sigma$. It has at least $dn/2-ds$ edges, so [1, Proposition 3.1] gives nonbacktracking spectral radius at least $q(1-\alpha)$ with $\alpha=ds/(q(n-s))$.

The walk-to-cycle comparison [1, (4.2)] now applies on this simple graph of maximum degree at most $d$, with denominator $q$ and local bound $\sigma$. It bounds its truncated cycle sum below by the sum of the normalized walk traces with coefficients $1/(2j)-3\sigma$, $1\le j\le M_0$. These are nonnegative. Starting at $j_0=2\lceil\log_q n\rceil$, the trace estimate [1, (4.1), or Lemma 3.2] gives a lower bound
$$
 \tfrac12\log((M_0+1)/j_0)-3\sigma M_0-\alpha M_0/2-O(1).
$$
Indeed pair even and odd lengths; non-Perron real eigenvalues contribute nonnegatively, nonreal ones have normalized modulus at most $q^{-1/2}$, and use $(1-\alpha)^j\ge1-j\alpha$. Since $\alpha M_0/2\le s\sigma$, adding back the deletions proves (10). The deletion step needs only the loss of the incident cycle weights, even on the initial pseudograph.


Jensen and (1) give $\mathbb E F\le(\log N)/2+O_d(b)$. The deterministic lower bounds control negative deviations, so (2) follows by $|x|=x+2(-x)_+$. By (10), $L\ge(\log n)/8$ eventually. Thus
$$
 \mathbb E|F/L-2|\le C_d\,(b+\log\log(3n))/\log n .
$$
For the polynomial tail use Markov directly on $Z$: except with probability at most $1/n$, $F\le(\log N)/2+b\log C_d+\log n$. Combining with (10) gives the stated bound when $b\le A\log n$. These conclusions do not bound $F/L$ on every realization, nor do they require that a lift be an expander.

## 5. A base-independent cancellation

For a **fixed** connected base the annealed orientation logarithm and the expected cycle sum obey
$$
 \boxed{\displaystyle
 \log\mathbb E Z-\mathbb E L
 =\tfrac14\log\!\left(\frac{\pi^2 d(d-2)n}{8}\right)
 -\tfrac14\gamma_{\rm E}+o(1) } \tag{11}
$$
where $\gamma_{\rm E}$ is Euler's constant. This concerns the logarithm **after** expectation, not $\mathbb E F$.

### A finer version of the projected walk count

Let $\Delta=\prod_{\lambda\ne1}(1-\lambda)>0$ for $P$ of Section 3, and put $\eta=(1/b-1/m)/2$. Then
$$
 \mathbb E L=\tfrac14\log(N/\eta)+\tfrac14\gamma_{\rm E}
                  -\tfrac12\log\Delta+o(1). \tag{12}
$$

To see this, first replace $R(W)$ in (8) by $e^{-\eta j^2/N}$, allowing all closed walks. We justify a total $o(1)$ error. For fixed $K$ and $j\le K\sqrt N$, eventually all walks are eligible. Expanding $-\log(1-x)$ gives uniformly
$$
 -\log R(W)=\frac{\sum_v r_v^2-\sum_e s_e^2}{2N}
                  +O_K(j^3/N^2).
$$
The same expansion holds for the factorial ratio on open walks using tail counts and traversal counts (without asserting (9) there). On an ordinary walk started on a uniform directed edge the empirical visit and traversal fractions converge in mean square to $1/b$ and $1/m$. Indeed $P$ is doubly stochastic with simple eigenvalue one. Its Cesàro powers converge to uniform averaging by finite-dimensional linear algebra (bounded powers exclude nontrivial Jordan blocks on the unit circle). Thus for any centered function, the lag covariances have vanishing Cesàro average. Summing these covariances with triangular weights gives variance $o(1)$ for the empirical mean. This works also for bipartite bases.

Restricted to cyclically nonbacktracking closed walks the ordinary length-$j$ path probabilities, multiplied by $db/q$, are exactly $q^{-j}$. By (9) the exponents being compared on this subset are nonpositive, so the exponential is 1-Lipschitz there. Consequently the absolute replacement error summed up to $K\sqrt N$ is bounded by
$$
 C_B\sum_{j\le K\sqrt N}\frac1j
       \left(\frac{j^2}{N}\epsilon_j+O_K(j^3/N^2)\right)=o(1),
$$
where $\epsilon_j\to0$ is the mean absolute error in the difference of sums of squared empirical fractions. No conditioning on a return is needed. The tail beyond $K\sqrt N$ vanishes in the iterated limit $N\to\infty$ then $K\to\infty$, by Section 3 and Gaussian summation.

Now sum $e^{-\eta j^2/N}\operatorname{Tr}(P^j)/(2j)$ over $j\ge1$. The nonunit eigenvalues (meaning $\lambda\ne1$) give $-\tfrac12\log\Delta+o(1)$ by summation by parts, including $\lambda=-1$. For the remaining harmonic sum put $T=\sqrt{N/\eta}$. Then
$$
 \sum_{j\ge1}\frac{e^{-(j/T)^2}}{j}-\sum_{j\le T}\frac1j
 \longrightarrow
 \frac12\int_0^\infty\frac{e^{-u}-\mathbf1_{u\le1}}u\,du
 =-\frac{\gamma_{\rm E}}2.
$$
The first limit is a Riemann sum after $u=x^2$, with integrable tails and a bounded integrand near zero. For the second replace $e^{-u}$ by $(1-u/h)_+^h$ with $h$ a positive integer. The integral without the half is $\log h-\sum_{i=1}^h 1/i$ by substitution and the geometric sum. Dominated convergence follows from $1-(1-u/h)^h\le u$ below one and exponential decay above one. This proves (12).


### Determinant cancellation

Write $\tau$ for the number of spanning trees of $B$ (one empty tree if $b=1$). Then $\det(M^{\mathsf T}M)=\tau$: in the Cauchy–Binet expansion a maximal minor is singular if the complementary $b-1$ edges contain a cycle, by its supported circulation. Otherwise those edges are a spanning tree, so the change of chord coordinates is integral with integral inverse, and the minor has absolute value one.

Differentiate the determinant formula in Section 3 at $q$ to obtain
$$
 \Delta=(1-q^{-2})^{m-b}(1-q^{-1})\,q^{1-b} b\tau.
$$
Indeed the product of the nonzero eigenvalues of $dI-A$ is $b\tau$: sum its principal cofactors, each counting spanning trees by Cauchy–Binet on the incidence matrix with a row deleted (loops have zero columns and tree minors have determinant $\pm1$ by leaf removal). Substitution in the **square** of (7) reduces it to $\pi m/\Delta$. Thus $\log\mathbb E Z=\tfrac12\log(\pi m N)-\tfrac12\log\Delta+o(1)$. Subtracting (12) gives (11), since $m^2 N\eta=d(d-2)n/8$. The cancellation compares two expectations and does not prove concentration at constant scale.

## References

1. S. Srimani, J. Verstraëte and J. Yang, [Counting Eulerian Orientations in Regular Graphs](https://arxiv.org/pdf/2611.29726v1), Conjecture C, Proposition 3.1, Lemma 3.2 and §4.
2. X. Zhang and Z. Cui, [Physics Commons PC-90255, proposal #2478](https://github.com/OpenRSI-Foundation/physics-commons/issues/2478), [previous reduction and bounds](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/3c437c92dd7162fb2dacd68749a97f899ceed687/ice).
3. V. Zhu, [A uniform lower bound for Eulerian orientations of regular pseudographs](https://github.com/vzhu08/math-results/blob/5e881c951676b5a1e6c3ce42dd178ea144d8d50c/results/eulerian-orientations/paper.tex), 17 December 2026, main theorem. Used for the lower deviation of $F$ in (2)–(3), not for (1), (7), or the upper tail.
