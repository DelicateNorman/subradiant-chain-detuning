# The price of subradiance in a uniform chain

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. New question and partial results for review.

## 1. Can a fixed tuning range approach the ideal exponent?

Consider a straight chain of longitudinal dipoles spaced by a quarter wavelength. One excitation can radiate very weakly by destructive interference. But does the state keep the right amplitudes as the dipoles exchange excitation? We ask about eigenmodes of the full effective matrix with independently adjustable **real** transition frequencies.

Let $\gamma_N(B)$ be the smallest population linewidth at $N$ sites with detuning spread at most $B$ in single-atom linewidths. The precise matrix is in Section 2. Put
$$
 E(B)=\liminf_{N\to\infty}\frac{-\log\gamma_N(B)}{N},\qquad
 L=\log(1+\sqrt2).
$$
**Question: is $\lim_{B\to\infty} E(B)=2L$?** The spread can depend on the desired exponent, but must then work for all sufficiently long chains.

Our results for review are:

* The ideal exponent $2L$ for the instantaneous radiation quadratic form is also achievable by actual eigenmodes with unrestricted detunings.
* Every $B>0$ gives a positive exponential rate, yet even the limsup at any fixed finite $B$ is strictly below $2L$.
* To reach linewidth at most $4N^2\exp(-2L(N-1))$ the least spread is asymptotic to $(2/\pi^3)(\log N)^3$.
* With spread below one, a 385-site design has an eigenmode of linewidth below $1.21\cdot10^{-36}$ in this ideal model.

Neither a strict gap at each fixed budget nor the price of staying within polynomial factors of the ideal answers the question about the order of limits.

\newpage

## 2. Model and conventions

Use the free-space Markov matrix at a fixed reference wavenumber. Set $a=\pi/2$, the wavenumber times the spacing. For $0\le j,k\le n=N-1$ put
$$
 H_{jj}=d_j-i/2,\qquad
 H_{jk}=-\frac32\frac{e^{ix}(1-ix)}{x^3},\quad
 x=a|j-k|\quad(j\ne k).
$$
This is the longitudinal specialization of [1, Eqs. (5)–(6)] with the common real self-energy removed and single-atom population decay rate one. The real parameters $d_j$ change only the diagonal. No change of wavelength, Green tensor, atom positions or dipole orientation accompanies the tuning. The growing-$N$ problem is for this specified effective model.

For an eigenvalue $\lambda$, the population linewidth is $-2\operatorname{Im}\lambda$. Minimize over all eigenvalues and all $d$ with spread $\max d_j-\min d_j\le B$. A common shift has no effect so we may take $0\le d_j\le B$. This compact optimization has a minimum by continuity of the spectrum as a multiset.

From now on conjugate by the real diagonal $((-1)^j)_j$ and use
$$
 H=D+K=D+J-i\Gamma/2
$$
in this gauge. $D$ is the detuning diagonal; $J,\Gamma$ are real symmetric. In particular $K_{jj}=-i/2$. For distance $m>0$ its coefficient is
$$
 h_m=-\frac{3}{2a^3}(-i)^m(1-iam)/m^3 .
$$
Both $K$ and $J$ have operator norm bounded by an absolute constant, from summable diagonals. The sign change simply moves the dark direction to the positive real point of the Fourier circle.

\newpage

## 3. Radiation on a semicircle

Associate $P(z)=\sum_{j=0}^n u_j z^j$ to a vector $u$ in the sign-changed basis. The instantaneous loss is
$$
 g(u)=u^*\Gamma u
   =\frac34\int_{-1}^1(1-t^2)|P(-e^{iat})|^2\,dt .
$$
Indeed the angular integral of each Fourier term gives $3(\sin x-x\cos x)/x^3$ before the sign change, by twice differentiating $2\sin x/x$. The diagonal is one. Cf. [2, Eq. (10)]. Thus $\Gamma$ is positive definite: a polynomial vanishing on this semicircle is zero.

For a normalized right eigenvector the imaginary part of $u^*Hu=\lambda$ gives
$$
 -2\operatorname{Im}\lambda=g(u)>0 .
$$
For a general vector $g(u)$ need not be a linewidth. We will use both the lower bound from this identity and a separate eigenvalue existence argument in Section 6.

Write $A=\{z:|z|=1,\operatorname{Re}z\le0\}$ for the radiating arc and $S=\max_A|P|$. We will need comparison in both directions:
$$
 c(n+1)^{-4}S^2\le g(u)\le S^2 .
$$
The upper bound follows from the normalized weight. The polynomial loss in the other direction accounts for the possibility that the maximum is at an endpoint where the weight vanishes.

To prove it, and later to treat a finite tuning budget, we first continue polynomials from the radiating arc. We give the argument explicitly for this particular arc to keep track of the two distinct growth factors at the centre and at the opposite point of the circle.

\newpage

## 4. Growth off the radiating arc

On the sphere minus $A$, let $F(z)$ be the root of modulus greater than one of
$$
 w^2-\sqrt2(1+z)w+z=0.
$$
Indeed a unit-modulus root implies $|z|=1$ by $z=w(w-\sqrt2)/(\sqrt2 w-1)$, and then $|1+z|\le\sqrt2$ by the sum of roots. Both roots are unimodular on $A$. Off $A$ their count outside the circle is constant by connectivity, and is one at zero. The root is holomorphic with a simple pole at infinity; $1/F$ maps the complement conformally to the disk by the displayed inverse.

Write $G=\log|F|$ and $G_0=\log\sqrt2$. Then
$$
 G(0)=G_0,\qquad \max_{|z|=1} G(z)=G(1)=L,\qquad
 G(-is)\le G_0\quad(0\le s\le1).
$$
Indeed near zero $F=(1+z+\sqrt{1+z^2})/\sqrt2$; the triangle inequality bounds the circle maximum, and $|F(-is)|^2=1+\sqrt{1-s^2}$. Also $G(z)=G_0+\operatorname{Re}(z)/2+O(|z|^2)$.

The maximum principle for $P/F^n$, including infinity, gives $|P(z)|\le S e^{nG(z)}$. Near the arc $G=O(\sqrt{\operatorname{dist}(z,A)})$ by the quadratic formula: the nearest endpoint or arc point has two unit roots and the square roots can be paired with error of this order. Cauchy's estimate on circles of radius $(n+1)^{-2}$ now gives $|P'|\le C(n+1)^2 S$ on $A$. Thus $|P|\ge S/2$ on a subarc of length at least $c(n+1)^{-2}$. Integrating even at the worst endpoint gives the lower bound of Section 3.

\newpage

## 5. A polynomial with the ideal exponent

Normalize $\|u\|_2=1$. Parseval implies $\max_{|z|=1}|P(z)|\ge1$, so Section 4 gives $S\ge e^{-nL}$. Therefore
$$
 g(u)\ge c N^{-4}e^{-2nL}.
$$
For the reverse bound take the coefficients $c_j$ of the polynomial
$$
 P_n(z)=\operatorname{tr}\left(
 \begin{array}{cc}\sqrt2&z\\ 1&\sqrt2 z\end{array}
 \right)^n=F(z)^n+(z/F(z))^n ,
$$
where the trace is taken **after** the matrix power. This expression is polynomial by the recurrence
$$
 P_0=2,\quad P_1=\sqrt2(1+z),\quad
 P_n=\sqrt2(1+z)P_{n-1}-zP_{n-2}.
$$
For $n\ge1$ the coefficients are positive and symmetric. Expanding the trace sums over length-$n$ labelled circular binary words, with a factor $z$ per one and $\sqrt2$ per equal neighbouring pair, including the closing edge. All numbers of ones occur, and complementation preserves the real weight.

On $A$ the two roots have modulus one, so $\max_A|P_n|\le2$. At 1 we have $P_n(1)\ge e^{nL}$, hence $\|c\|_2\ge e^{nL}/\sqrt N$. It follows that
$$
 g(c/\|c\|_2)\le4N e^{-2nL}.
$$
The arc bound and this trial polynomial determine the optimum instantaneous exponent. Next we show how to get actual narrow eigenmodes without falsely treating an arbitrary small quadratic form as an eigenvalue.

\newpage

## 6. Passing from a trial state to an eigenmode

Let $H=A_0-i\Gamma/2$ with $A_0$ Hermitian, $\Gamma>0$. For a unit vector $u$ set $g=u^*\Gamma u$ and $r=\|A_0 u\|_2$. Write $w$ for the least population linewidth. We claim
$$
 w\le 8N(r+g),\qquad w\le Ng\quad\text{if } r=0.
$$
A common real energy can always be subtracted before applying the test.

Indeed $R=H^{-1}$ exists, with
$$
 \operatorname{Im}R=(R-R^*)/(2i)=R^*\Gamma R/2\succeq0,\quad
 \operatorname{tr}\operatorname{Im}R\le2N/w.
$$
The trace bound follows from the reciprocal eigenvalues, of moduli at most $2/w$. In a unitary triangularization of $R$ the imaginary part stays positive semidefinite, so each of its entries has modulus at most $2/w$ by the two-by-two minors. The strictly upper entries of the triangular matrix thus have modulus at most $4/w$. This gives $\|R\|\le4N/w$ without assuming a well-conditioned eigenbasis.

Now use $1=u^*H R u$. Cauchy–Schwarz in the ordinary and $\Gamma$ inner products gives
$$
 1\le 4Nr/w+\sqrt{Ng/w}.
$$
If $w>8N(r+g)$ this is impossible, and if $r=0$ it gives the stronger statement directly.

For $c$ of Section 5, put $d_j=-(Jc)_j/c_j$, the tuning prescription of [2, Eq. (4)] in our interaction convention. Then $(D+J)c=0$. Hence $w\le4N^2e^{-2nL}$. We do not claim that $c$ itself is a right eigenvector of $H$.

\newpage

## 7. The singularity that makes the ends expensive

Define the generating function
$$
 h(z)=\sum_{m\ge1} h_m z^m
 =-\frac{3}{2a^3}\{\operatorname{Li}_3(-iz)-ia\operatorname{Li}_2(-iz)\},
$$
with $h_m$ from Section 2. On the unit circle the symbol of $K$ is $-i/2+h(z)+h(1/z)$. Inside the disk the same expression, called $T(z)$, uses analytic continuation for the last term. Its cut is $z=-is$, $0\le s\le1$.

Here are the estimates needed, with $t=\log(1/|z|)$, $\kappa=1/(4a^3)=2/\pi^3$:
$$
 \begin{aligned}
 T(z)&=\kappa t^3+O(1+t^2),\\
 |\operatorname{jump}h(1/z)|_{z=-is}
   &\le C(1+\log^2(1/s)).
 \end{aligned}
$$
The first is uniform in angle on either side of the cut.

To verify them, start with $\operatorname{Li}_1(w)=-\log(1-w)$ on the plane slit from 1 to infinity. Higher orders follow by integrating the previous order against $dw/w$, with value zero at zero. The singularity of the integrand at zero is removable. This reproduces the power series inside the disk. On each ray $w=\exp(t+i\alpha)$ the derivative in $t$ lowers the order by one. For $t\ge1$ the first order is $-t+O(1)$ uniformly on the slit plane. At bounded $t$ the higher orders are bounded, since the initial logarithmic singularity is integrable even up to the banks. Integrating twice gives $-t^3/6+O(1+t^2)$ for order three and $O(1+t^2)$ for order two. The leading cubic cancels in the jump.

\newpage

## 8. Continue the finite convolution into the disk

For $P$ from Section 3 denote the polynomial of $Ku$ by $Q_u$. Let $[\,\cdot\,]_{>n}$ select powers strictly above $n$. For $0<|z|<1$ off the cut,
$$
 Q_u(z)=T(z)P(z)-[hP]_{>n}(z)+C_P(z).
$$
Here $C_P$ is the Cauchy integral on the two banks of the slit of $h(1/w)P(w)/(w-z)$, divided by $2\pi i$, with orientation inherited from shrinking a positive outer circle. In particular
$$
 |C_P(z)|\le C \int_0^1
 \frac{|P(-is)|\,(1+\log^2(1/s))}{|-is-z|}\,ds.
$$
Indeed $hP$ gives the lower triangular part before truncation. The other part is the projection onto nonnegative powers of $h(1/w)P(w)$ on the unit circle. This has degree at most $n-1$. Take its Cauchy integral first on a circle just **outside** the unit circle, where the series converges, and shrink to the cut. The pole at $w=z$ contributes $h(1/z)P(z)$. The small circle at zero makes a vanishing contribution by Section 7. The branch point at $-i$ is bounded.

The same identity applies to $J$ by averaging it with the one for the complex-conjugated coefficients of $K$, **without** conjugating $P$. Its symbol $T_J(z)$ has the two reflected cuts, has the same leading real cubic, and is analytic near the positive real axis (continuing across 1 as needed). The power-series branch of $h$ itself continues off its outward ray by Section 7.

We use the norm version of this identity for a necessary condition and its coefficient version for constructions.

\newpage

## 9. A forbidden circle at small radius

Take a normalized right eigenvector, $0\le d_j\le B$, and write $\|\cdot\|_r$ for normalized angular $L^2$ norm at radius $r=e^{-t}\le1/4$. The eigenvalue equation gives
$$
 \|Q_u\|_r\le(B+C)\|P\|_r
$$
since $|\lambda-d_j|\le B+\|K\|$ for every $j$, by taking the expectation in $u$.

The outer tail in Section 8 has norm at most $C r^{n+1}$ by Parseval and boundedness of $h$ on the unit circle. By the arc estimate $|P(-is)|\le S e^{nG_0}$. Also the norm on radius $r$ of $1/(-is-z)$ is $|s^2-r^2|^{-1/2}$ for $s\ne r$, by geometric expansion. Minkowski's inequality gives
$$
 \|C_P\|_r\le C S e^{nG_0}(1+t^3).
$$
In fact from 0 to $2r$ rescale $s=rv$ and integrate the inverse square-root singularity and logarithms. Above $2r$ bound the denominator below by a constant times $s$ and integrate. These finite bounds also justify taking angular norms across the slit.

By Sections 7–8 there is an absolute $C_1$ such that whenever
$$
 B\le\kappa t^3-C_1(1+t^2), \tag{1}
$$
we have $\inf |T(z)|>B+\|K\|+1$ on this circle off the cut. Hence
$$
 \|P\|_r\le C(1+t^3) S e^{nG_0}.
$$
We absorbed the outer tail using $S\ge e^{-nL}$ and $r\le1/4$. This argument uses the full eigenvalue equation, with no condition on the phases of the coefficients.

\newpage

## 10. Propagate the deficit back to the unit circle

The function
$$
 U(z)=\log S+nG(z)-\log|P(z)|
$$
is nonnegative superharmonic off $A$, including infinity, by applying $-\log|\cdot|$ to $P/(S F^n)$. Choose $r$ small enough with (1). On $|z|\le r/2$ the power series and Cauchy–Schwarz give $|P(z)|\le2\|P\|_r$. On the smaller disk $D_r=\{|z-r/4|\le r/8\}$ we have $G(z)\ge G_0+c r$ by Section 4. Thus
$$
 U\ge H:=c n r-C\log(2+t)\quad\text{on }D_r.
$$

Suppose $H>0$. Write $\xi=1/F$ and $\xi_0=\xi(r/4)$. The Green function
$$
 V(z)=\log\left|\frac{1-\overline{\xi_0}\xi(z)}{\xi(z)-\xi_0}\right|
$$
is positive, harmonic outside $D_r$ away from $A$ and vanishes on $A$. On $\partial D_r$ it is at most $C(1+t)$ since $\xi$ is conformal near zero. By the minimum principle $U\ge H V/[C(1+t)]$ outside $D_r$. On the compact part of the unit circle with $G\ge L/2$, $V$ is bounded below by a positive constant independent of small $r$; the pole tends to zero in the original plane.

Choose a unit circle point with $|P|\ge1$. If $G<L/2$ there, $\log S\ge-nL/2$ immediately. Otherwise the Green function estimate applies and $U\le\log S+nL$. Consequently
$$
 \log S+nL\ge\min\{nL/2,\ c' H/(1+t)\} .
$$

\newpage

## 11. Consequences for the detuning budget

For fixed $B$, choose $t$ large but fixed so that (1) holds and $r=e^{-t}$ is sufficiently small. Then $H$ of Section 10 is at least $cnr/2$ for large $n$. By Sections 3 and 10,
$$
 \limsup_{N\to\infty}\frac{-\log\gamma_N(B)}{N}
 \le 2L-\frac{c_2 e^{-t}}{1+t}<2L
$$
for a positive absolute $c_2$. For large $B$ one may take $t=(B/\kappa)^{1/3}+C_2$ for a sufficiently large fixed $C_2$, by expanding the cube. The guaranteed deficit shrinks rapidly as the budget increases. This is a one-sided estimate, not an asymptotic equivalent.

Now let $B_N^*$ denote the least spread allowing linewidth at most $4N^2 e^{-2nL}$. It is finite by Section 6 and attained by compactness after a common shift. Such linewidth forces $\log S+nL=O(\log n)$ by Section 3. Set
$$
 t=\log n-3\log\log n,\qquad r=(\log n)^3/n .
$$
If (1) held, Section 10 would give $\log S+nL$ at least a positive constant times $(\log n)^2$, impossible for large $n$. Hence
$$
 \liminf_{N\to\infty} B_N^*/(\log N)^3\ge\kappa .
$$
This necessity argument also works with any fixed polynomial prefactor instead of $4N^2$.

A matching construction must bound the compensation $(Jc)_j/c_j$ even where $c_j$ is exponentially small relative to its central values. Simply taking absolute values of the matrix entries against the trial vector would miss the cancellations needed here.

\newpage

## 12. Where to extract each coefficient

Use the trace polynomial $P_n$ of Section 5. For $0<r\le1$ let
$$
 m(r)=r F'(r)/F(r)
 =\tfrac12\left(1+\frac{r-1}{\sqrt{1+r^2}}\right).
$$
In particular $m'(r)=(1+r)/(2(1+r^2)^{3/2})>0$, $m(r)\asymp r$, and $m(1)=1/2$. For $1\le j\le n/2$ choose $r$ by $m(r)=j/n$. Put $t=\log(1/r)$.

We need the following estimates, with absolute constants:
$$
 \begin{aligned}
 |P_n(re^{i\theta})|&\le P_n(r)\exp(-c n r\sin^2(\theta/2)),\\
 c_j r^j&\ge c'\,P_n(r)/\sqrt{1+nr}.
 \end{aligned} \tag{2}
$$
The first holds for $n\ge2$ throughout $0<r\le1$. Interpret the ratio to $P_n(r)$ as a characteristic function on circular words, with the real weights of Section 5 multiplied by $r$ per one. Choose an independent set of $\lfloor n/2\rfloor$ nonadjacent sites and condition on the remaining bits. The selected bits are then independent. At each, the odds of a one are between $r/2$ and $2r$ by the two neighbouring bonds. Thus for success probability $p$, $p(1-p)\ge c r$. The modulus squared of the single-site characteristic function is $1-4p(1-p)\sin^2(\theta/2)$. Multiply, then average, to get the bound.

In particular the angular integral of the modulus with normalized measure is at most $C P_n(r)/\sqrt{1+nr}$. We next justify why extracting coefficient $j$ does not lose another large factor.

\newpage

## 13. Local coefficient estimate

For $nr\to\infty$ use the coefficient integral with factor $e^{-ij\theta}$. Uniformly for $0\le r\le1$ and small real $\theta$,
$$
 \log\frac{F(re^{i\theta})}{F(r)}
 = i m(r)\theta-\tfrac12 r m'(r)\theta^2+O(r|\theta|^3).
$$
There is a fixed complex neighbourhood of the positive segment where the chosen root is nonzero and analytic. Each angular derivative brings at least one factor of $r$, giving the uniform remainder. The contribution of the other root relative to the first is exponentially small there, since $|z/F(z)^2|$ is uniformly less than one nearby.

Set $b=nr m'(r)\asymp nr$. With $\theta=v/\sqrt b$ the linear term cancels $-ij\theta$ and the normalized integrand tends to $e^{-v^2/2}$. The first estimate in (2) gives an integrable Gaussian majorant on the rescaled interval by $|\sin(\theta/2)|\ge|\theta|/\pi$. Hence
$$
 \sqrt b\,c_j r^j/P_n(r)\longrightarrow 1/\sqrt{2\pi}.
$$

If $nr$ stays bounded along a sequence with $n\to\infty$, pass to a subsequence with fixed positive integer $j$. Then $nr\to2j$ and the uniform expansion $\log F(z)=G_0+z/2+O(z^2)$ gives $P_n(re^{i\theta})/P_n(r)\to\exp(j(e^{i\theta}-1))$. Its coefficient $j$ is $e^{-j}j^j/j!>0$.

These alternatives give the second bound of (2) by contradiction along any putative sequence violating it, since a finite set of indices has positive minimum. The proof includes positions next to the ends as well as positions a fixed fraction of the chain length from them.

\newpage

## 14. Compensation away from the two end sites

Take $1\le j\le n/2$ with its radius from Section 12. Extract the $j$th angular Fourier coefficient on that circle in the identity of Section 8 for $J,c$. Multiply by $r^{-j}$. The outer tail contributes zero because $j\le n$.

For the symbol term subtract $\kappa t^3$. By Section 7 the remaining multiplier is $O(1+t^2)$ uniformly, so by (2) and the integral estimate in Section 12, its contribution in absolute value is at most $C(1+t^2)c_j$.

For each cut the Cauchy kernel with pole at $\pm is$ contributes nothing to a nonnegative angular coefficient if $s<r$. For $s>r$ its coefficient before applying $r^{-j}$ has modulus $r^j/s^{j+1}$. The norm estimate in Section 9 permits the integration interchange. By the two roots on the imaginary segment,
$$
 |P_n(\pm is)|\le2e^{nG_0}.
$$
Therefore the cut contribution to the angular coefficient before dividing by $r^j$ is bounded by
$$
 C e^{nG_0}\int_r^1(r/s)^j(1+t^2)\frac{ds}{s}
 \le C e^{nG_0}(1+t^2)/j .
$$
Divide by $c_j r^j$ and use $P_n(r)\ge e^{nG_0}$ and $nr\asymp j$ in (2). The same estimates at $r=1$ follow by the circle symbol identity itself. We conclude
$$
 (Jc)_j/c_j=\kappa t^3+O(1+t^2).
$$
Reflection gives the other half of the chain. The missing case $j=0$ is different because the cut integral no longer has the factor $(r/s)^j$ to localize it.

\newpage

## 15. The end sites

For $k=2,3$ introduce
$$
 I_k=\sum_{m=1}^n \frac{c_m(-i)^m}{c_0 m^k}
 =\int_0^1\left(\frac{P_n(-is)}{c_0}-1\right)
          \frac{(\log(1/s))^{k-1}}{(k-1)!}\frac{ds}{s},
$$
by elementary integration of each monomial. Here $c_0=e^{nG_0}$. From 0 to $1/n$ the parenthesis is bounded by $Cns$: use positivity and $P_n(1/n)/c_0=O(1)$ from the root formula. This portion is $O(1+\log^{k-1}n)$. On $[1/n,1]$ the constant $-1$ contributes $-(\log n)^k/k!$.

For the remaining term deform the segment to $s=-iv$, $1/n\le v\le1$, with connecting circular arcs and the continuous logarithm in this quarter annulus. The inner arc costs $O(1+\log^{k-1}n)$ by the same positivity estimate. On the outer arc $-is$ lies on $A$, so the normalized polynomial is bounded and the cost is $O(1)$. On the rotated segment,
$$
 |P_n(-v)|/c_0\le 2 e^{-c n v}.
$$
Indeed $F(-v)=(1-v+\sqrt{1+v^2})/\sqrt2$ decreases from $\sqrt2$ to 1 with log derivative bounded away from zero, and the second root is no larger in modulus. Integration with $nv$ as variable costs $O(1+\log^{k-1}n)$.

Thus $I_k=-(\log n)^k/k!+O(1+\log^{k-1}n)$. Taking the real part of $-3(I_3-iaI_2)/(2a^3)$ yields
$$
 (Jc)_0/c_0=\kappa (\log n)^3+O(1+\log^2 n).
$$

\newpage

## 16. The sharp cubic logarithm

Recall $d_j=-(Jc)_j/c_j$ and $t=\log(1/r)$ in Section 14. Since $m(r)\asymp r$ and $j\ge1$, $0\le t\le\log n+C$. Sections 14–15 imply uniformly
$$
 -\kappa(\log n)^3-O(1+\log^2 n)\le d_j\le O(1+\log^2 n).
$$
The end sites reach the leading negative term. At the centre $t$ is bounded and the shifts stay bounded. The spread of this construction is therefore $\kappa(\log n)^3+O(1+\log^2 n)$.

Section 6 applies to the full effective matrix and gives linewidth at most $4N^2 e^{-2nL}$, so this spread is an upper bound for $B_N^*$. Combining with the necessary bound from Section 11 proves
$$
 \lim_{N\to\infty}\frac{B_N^*}{(\log N)^3}
 =\kappa=\frac{2}{\pi^3}.
$$
Here and throughout, logarithms are natural. We have optimized over possible actual eigenmodes, not just over exact ways to make $c$ an eigenvector of the real part.

These estimates suggest two different notions of near optimality. Staying within polynomial factors of $e^{-2nL}$ forces an unbounded tuning range. Staying within an arbitrarily small **fixed loss in the exponent** permits an exponentially larger linewidth. The first necessity result does not rule out achieving the second goal at a fixed budget depending only on that loss.

We next show that any positive spread, however small, already permits exponential suppression. The argument uses the same vector $c$ but relaxes the cancellation away from its central region.

\newpage

## 17. Uniform compensation in the bulk

For $j/n$ in any fixed $[\alpha,1/2]$ with $\alpha>0$, use the same coefficient argument as Section 14 but now subtract $T_J(r)$ instead of $\kappa t^3$. We obtain uniformly
$$
 (Jc)_j/c_j=T_J(r)+o(1),\qquad m(r)=j/n .
$$
Indeed $r$ stays in a compact subinterval of $(0,1]$ where the symbol is analytic in a neighbourhood of the positive segment. Thus $T_J(re^{i\theta})-T_J(r)=O(|\theta|)$ for small $|\theta|$, uniformly. The integral estimate with this extra weight is $O(P_n(r)/(nr))$ by the Gaussian bound in (2). After dividing by $c_j r^j$ it is $O((nr)^{-1/2})$.

Away from that angular neighbourhood the multiplier is bounded, including one-sided values on the cuts, and the Gaussian estimate is exponentially small compared to the coefficient. The cut term of Section 14 is $O(\sqrt{1+nr}/j)$ after the division, which also tends to zero. This proves the formula, with the reflected version near the other end.

Because $T_J$ is continuous at $1$, for **every** $B>0$ we can choose $\alpha<1/2$ so close to $1/2$ that for large $n$ all the compensators with
$$
 \alpha n\le j\le(1-\alpha)n
$$
lie within $B/3$ of $-T_J(1)$. Use their exact values on that interval. Elsewhere use the value of the central site $\lfloor n/2\rfloor$. The resulting spread is less than $B$.

This argument fixes the fractional width of the retained region before taking the length limit. The shifts outside cost nothing extra in spread, but we must estimate how badly their replacement spoils the trial vector.

\newpage

## 18. Exponential narrowing at any positive spread

For the $\alpha$ of Section 17 let $m(r_\alpha)=\alpha$. Then $r_\alpha<1$ and
$$
 b_\alpha=L-\log F(r_\alpha)+\alpha\log r_\alpha>0.
$$
In fact $\log F(r)-\alpha\log r$ has derivative $m(r)-\alpha$ in $\log r$, so its strict minimum lies at $r_\alpha$ and its value at 1 is $L$.

By coefficient positivity, for $j<\alpha n$,
$$
 c_j\le r_\alpha^{-j}P_n(r_\alpha)
 \le 2\exp(n(L-b_\alpha)).
$$
The other end has the same bound. Relative to $\|c\|_2\ge e^{nL}/\sqrt N$, the vector on the discarded sites has norm at most $2N e^{-n b_\alpha}$. There the change in each compensator is at most $C(1+\log^3 N)$ by Section 16. Since the original compensation was exact, for $u=c/\|c\|_2$ the new residual satisfies
$$
 \|(D+J)u\|_2\le C N(1+\log^3 N)e^{-n b_\alpha}.
$$
Applying Section 6 proves $E(B)\ge b_\alpha>0$. We used $b_\alpha<2L$, immediate from its formula.

More generally, for each fixed $0<\alpha<1/2$, Section 17 permits some finite $B(\alpha)$ because $T_J$ is bounded on $[r_\alpha,1]$. Letting $\alpha$ tend to zero gives $r_\alpha\sim2\alpha$ and therefore
$$
 L-G_0\le\lim_{B\to\infty} E(B)\le 2L .
$$
The limit exists by monotonicity. The left bound comes from relaxing the real compensation on the ends; we do not know if the associated loss in exponent is necessary.

\newpage

## 19. Finite witnesses at spread below one

The file **design.py** generates the coefficients and the detunings, so no decimal sequence of approximate site frequencies is needed. For the fixed-budget examples use full compensation on $|2j-n|\le 3n/4$ and the central value elsewhere. Apply the first inequality of Section 6. For comparison use all sites and the second inequality without a spread cap.

$$
\begin{array}{c|cc|cc}
 &\multicolumn{2}{c|}{\text{central region}}&
 \multicolumn{2}{c}{\text{full compensation}}\\
 N&\text{spread}< &w<&\text{spread}<&w<\\\hline
 129&1&2.35\cdot10^{-11}&10&6.30\cdot10^{-95}\\
 257&1&5.91\cdot10^{-24}&14&1.82\cdot10^{-192}\\
 385&1&1.21\cdot10^{-36}&17&3.40\cdot10^{-290}
\end{array}
$$
Here $w$ means the smallest actual eigenwidth for that particular diagonal. These are certified **upper** bounds. They need not be close to the true eigenwidth.

For example at $N=385$ the central design has spread below $0.905$, residual below $3.926\cdot10^{-40}$ and trial radiation below $8.83\cdot10^{-293}$. The latter number alone is not a linewidth certificate for this design. The residual term dominates the bound using Section 6.

The significance of the examples is mathematical. The ideal model permits exact choice of real frequencies with no calibration cost, dephasing or additional loss. No claim about experimental resolvability of the quoted figures is intended. For the asymptotic question a tuning range is bounded but the precision within that range may depend on the chain length.

\newpage

## 20. Recomputing the witnesses

To avoid square roots in the coefficient recursion use $2^{n/2}P_n$. The two previous polynomials then have multipliers $2(1+z)$ and $-2z$. An independent integer check counts circular words. For $0<j<n$ the scaled coefficient is
$$
 \sum_{k=1}^{\min(j,n-j)}
 \frac nk\binom{j-1}{k-1}\binom{n-j-1}{k-1}2^{n-k}.
$$
With $k$ runs of ones and $k$ runs of zeros there are $2k$ unequal bonds. Mark a run of ones by its starting site and compose the two totals into positive lengths. Divide by $k$ because the word has that many marks. The two endpoint coefficients are $2^n$.

At precision $4n+192$ bits **design.py** computes $Jc,\Gamma c$ in Arb arithmetic with exact signs for the trigonometric values at multiples of $\pi/2$. For the central case it takes an upper bound on each absolute residual before squaring. For the full case the real residual is identically zero by construction. The final comparisons are against rational thresholds, not floating eigenvalues.

**audit.py** switches back to physical alternating signs, forms integer autocorrelations and sums the two rational moment contributions with common denominators before inserting $\pi$. It separately evaluates the complex outgoing exponential for exchange. The widths of the trial states, full spreads, endpoint shifts and central-design residuals agree to relative error below $10^{-40}$ with the high-precision results. Two deliberately excessive claims at $N=129$ fail.

Ordinary floating-point cancellation is serious: in a double precision trial at $N=129$ a normalized end convolution returned zero, while the exact-design end shift is about $-10.76312$. The numerical audit is a cross-check, not a replacement for the intervals or the analytic certificates.

\newpage

## 21. What remains to be shown

At every finite $B>0$, combining the estimates gives
$$
 0<E(B)\le \limsup_{N\to\infty}
 \frac{-\log\gamma_N(B)}{N}<2L.
$$
Thus letting $B$ grow only **after** taking the long-chain limit is the issue. Equivalently, for every $\epsilon>0$, can one choose a finite spread $B_\epsilon$ and arrange at least one eigenmode of linewidth at most
$$
 \exp\big(-(2L-\epsilon)N\big)
$$
for every sufficiently large $N$? Use half the requested $\epsilon$ in passing from the liminf formulation. The spread, not the pattern, is required to be independent of $N$.

A positive answer could supply real diagonals with a provable eigenvalue estimate. Section 6 gives a sufficient certificate in terms of a real-part residual and trial radiation, but an exact eigenpair or another justified spectral argument is equally suitable. Even a long-lived transient can be misleading if the argument relies on a normal matrix.

For a negative answer one needs a deficit independent of all finite budgets in the liminf exponent. The lengths at which an obstruction occurs may depend on the budget. Section 11 supplies only a budget-dependent deficit. Conversely the fact that an unbounded sequence of budgets is required to match an optimum within a polynomial factor is insufficient for a negative answer.

Changing the positions, turning off the coherent exchange, adding imaginary on-site terms, or optimizing only the initial far-field power would answer different physical questions. The Green function is fixed here: tuning means adding the diagonal of Section 2 and nothing else.

\newpage

## 22. Sources and modelling distinctions

[1] A. Asenjo-Garcia, M. Moreno-Cardoner, A. Albrecht, H. J. Kimble and D. E. Chang, [Exponential improvement in photon storage fidelities using subradiance and “selective radiance” in atomic arrays](https://arxiv.org/abs/1703.03382v2), 2017. See Eqs. (5)–(6), the single-atom normalization and the longitudinal polarization discussion. In the longitudinal contraction the two tensor coefficients in Eq. (6) sum to $2(1-ix)$. With Eq. (5) this gives the off-diagonal in Section 2. Figure 8 shows a localized mode in a linear chain with spatially varying lattice constant. Our positions are fixed.

[2] A. A. Makarov and V. I. Yudson, [Quantum Engineering of Superdark Excited States in Arrays of Atoms](https://arxiv.org/abs/2006.15623v1), [Phys. Rev. A 102, 053712](https://doi.org/10.1103/PhysRevA.102.053712), 2020. Equations (3)–(4) give diagonal tuning for a chosen real vector. Equations (7) and (10) give the angular loss and longitudinal matrix. Their short-chain estimate concerns a sample much shorter than a wavelength. Our length grows at fixed spacing and the full complex matrix determines the eigenwidth.

[3] I. Volkov et al., [Non-radiative configurations of a few quantum emitters ensembles: evolutionary optimization approach](https://arxiv.org/abs/2311.07809v2), [journal reference](https://doi.org/10.1063/5.0189405). Figure 4 and its discussion compare regular and optimized spacings, including an exponential fit. Again the control variables there are geometric.

The order-of-limits question is our own. The cited works motivate the model and the control, not the strict budget gap or the cubic logarithm claim. Sections 3–18 give the derivations for review.
