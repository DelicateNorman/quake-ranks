# When the next large earthquake is less likely

**A threshold test for magnitude-dependent ETAS**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
26 December 2026 / Results offered for review

### The observable

Raise the lower magnitude cutoff in a stationary earthquake catalog. At each cutoff, relabel the largest fifth of the retained population **large**. Sample a retained event at random by event count, and look at its next retained neighbor in time. Write
$$
 C(d)=P_d(\text{large now and large next})-1/25 .
$$
Thus $5C(d)$ is the change from $1/5$ in the chance that the next event is large when the current one is large. No spatial filtering or assignment of pairs to the same family is used.

### Result and open question

In the model of Spassiani and Sebastiani [1], the direct offspring distribution shifts **up** with increasing parent magnitude. Still, there are fixed parameter values with
$$
 C(0)>0,\qquad C(\log 10)<0,\qquad C(d)>0
 \quad\text{for all sufficiently large }d. \tag{1}
$$
Here $d$ is in exponential slope units. The middle cut keeps one event in ten on average. We prove this by two different limits. We do **not** fit a regional catalog or assume such a strong variation in productivity is typical.

**Question.** Can one fixed model have three increasing finite cuts with strict signs $-,+,-$? This asks whether two negative ranges can be separated by a positive signal. A zero touch alone does not count. By the eventual positivity proved here, another return to positive would then be forced.

### Why the signs can disagree

The first event can win the race to supply its own successor. Moderate parents are more productive than small ones yet can still favor small children relative to the whole population of triggering edges. A different effect arises inside a burst: two close events see a similar mix of potential parents. Sections 5–11 separate these effects; Sections 12–14 address very high cutoffs. All results concern population probabilities.

\newpage

## 1. Model and normalization

Measure time in units of the short-time Omori scale and use $x=\beta(m-m_0)\ge0$ for magnitude. Fix
$$
 \mu>0,\quad 0<n,\epsilon,\theta,q<1 .
$$
Immigrants arrive in a stationary Poisson process of rate $\mu$, with independent density $f(x)=e^{-x}$ on the half-line. For each event with mark $x$ independently, generate a Poisson cloud of children of intensity
$$
 k(x) g(t)\,dt\, K_x(dy),\qquad
 k(x)=n\epsilon e^{(1-\epsilon)x},\qquad
 g(t)=q(1+t)^{-1-q},\quad t>0 ,
$$
with $t$ the delay and $y$ the child's mark. Use the same rule recursively. Set
$$
 \begin{aligned}
 h(x)&=1-2e^{-\epsilon x},\quad v(y)=1-2e^{-y},\\
 K_x(dy)&=f(y)[1+\theta h(x)v(y)]\,dy .
 \end{aligned} \tag{2}
$$
This is [1, preprint (92)] with $\epsilon=1-a/\beta$ and $\theta=C_1$, Poisson reproduction and unbounded magnitudes. It has
$$
 K_x([y,\infty))= e^{-y}[1+\theta h(x)(1-e^{-y})].
$$
For every $y>0$ this is strictly increasing in $x$.

### The two magnitude laws

Write $f_*(x)=k(x) f(x)/n=\epsilon e^{-\epsilon x}$. Then $E_f v=E_* h=0$, and integrating $K_x$ against $f_*$ gives $f$. Generation $j$ from an immigrant has expected mark measure $n^j f\,dx$. A cluster is finite almost surely since its expected size is $1/(1-n)$. Superposition gives a stationary, simple and locally finite process of intensity $L=\mu/(1-n)$, by expectation and continuity of times. Every future half-line contains infinitely many retained immigrants at each finite cutoff.

In particular, the parent of a typical edge has density $f_*$, not $f$. Confusing these laws can hide the sign change.

\newpage

## 2. Statements with constants

Retain events with $x\ge d$, $d\ge0$. All other events keep triggering. Allow any fixed top fraction $0<p<1$, using $p=1/5$ in the question. Put
$$
 r=e^{-d},\quad c=r p(1-p),\quad
 A(x)={\bf1}_{x\ge d-\log p}-p,\qquad
 C_p(d)=E_d[A(X_0)A(X_1)] .
$$
Here $E_d$ samples by stationary retained event count (Palm expectation), with 1 the next retained event. Both marginals have density $f_d=f{\bf1}_{x\ge d}/r$: shifting a sum over consecutive retained events changes only boundary terms. Thus $C=C_{1/5}$. Only $d$ changes when reading one model at several cuts.

**Theorem A (strong productivity variation).** Fix $d,\mu,n,q,p$ and $s>0$. As $\epsilon\downarrow0$ take $\ell=\epsilon\log(1/\epsilon)$ and $\theta=s\ell$. Then
$$
 \frac{C_p(d)}{\theta c\ell}\ \longrightarrow\
 s c\,S(n,q)-n(1-n)(1-p)\widehat g(\mu r),\qquad
 \widehat g(b)=\int_0^\infty e^{-bt}g(t)\,dt. \tag{3}
$$
The constant $S$ in Section 9 is positive and independent of $p,d,\mu,s$. The limiting right side is strictly decreasing in $d$. This is a pointwise limit at fixed cuts.

**Theorem B (rare observations).** Fix the entire model including $\epsilon,\theta$ and fix $p$. With $b=E_*[v h]=2\epsilon/[(1+\epsilon)(1+2\epsilon)]$,
$$
 \frac{C_p(d)}{\theta c\, e^{-\epsilon d}}
 \ \longrightarrow\ \frac{n(p^\epsilon-p)}{1-n\theta b}>0
 \quad (d\to\infty). \tag{4}
$$

**Consequence.** Fix $n=q=1/2,\ \mu=1,\ p=1/5,\ s=8$. All sufficiently small positive $\epsilon$ with $\theta=8\ell$ give (1). The last cutoff need not be uniform in $\epsilon$. This is an existence theorem; no particular finite $\epsilon$ is inferred from a limiting sign.

\newpage

## 3. Sampling an event and its relatives

Here are two ways to sample histories. In both we start with a typical event of the **uncut** process at zero, denoting expectation by $E^0$. Conditioning its mark to exceed $d$ gives $E_d$.

### Following ancestry

Let $J$ be the number of edges back to the immigrant. Under $E^0$,
$$
 P^0(J=j)=(1-n)n^j,\qquad X_0\sim f
$$
independently. Backward delays have independent density $g$, independently of marks. Given the child mark $y$, its next ancestor has conditional density
$$
 f_*(x)[1+\theta h(x)v(y)]. \tag{5}
$$
This follows by multiplying the intensity measures on a path and reading them backward, using Section 1. It also holds when sampling with the cutoff after changing $X_0$ to density $f_d$.

At every ancestor add independent ordinary offspring clouds **in addition** to the singled-out path child; grow each cloud recursively. Add an independent copy of the stationary process, and grow the selected event's descendants ordinarily. This construction follows by summing over choices of a path: selecting a point in a Poisson sum integrates that point against the intensity and leaves a fresh Poisson process for all the others. The latter identity follows by removing one index in the Poisson series on finite sets, then exhaustion. Apply it first to immigrants, then at each path generation. This proof only uses the finite first moment of cluster size.

### Sampling by birth intensity

For the past marks $x_i$ of ages $u_i>0$ define
$$
 \Lambda=\mu+\sum_i k(x_i)g(u_i),\quad
 B=\sum_i k(x_i)h(x_i)g(u_i),\qquad z=B/\Lambda .
$$
At an ordinary time $E\Lambda=L$. The past under $E^0$ is weighted by $\Lambda/L$, since each past event can issue a fresh child at rate $k g$ and the independent immigrant rate is $\mu$. Hence $\Lambda$ is finite there too, without a second moment. Given this past, $X_0$ has density $f(x)[1+\theta z v(x)]$; $z$ is the conditional mean score $h$ of its parent, counting an immigrant birth as score zero, before revealing $X_0$.

\newpage

## 4. An exact race for the next event

Let $H$ be the score $h$ of the direct parent of a birth, zero for an immigrant birth. Reveal a birth's identity and whether it passes the cut before revealing its exact mark. Conditional on passing,
$$
 E[A(X)\mid H,\text{pass}]=\theta c\,W(H),\qquad
 W(H)=\frac{H}{1+\theta(1-r)H}.
$$
Indeed $E_d^{\,f}v=1-r$ and $E_d^{\,f}(Av)=c$, where $E_d^{\,f}$ integrates just against $f_d$. The formula holds at the first passing birth: failure of earlier births and the arrival time are resolved without its exact mark. In particular, with $H_1$ the next retained birth's parent score,
$$
 C_p(d)=\theta c E_d[A(X_0)W(H_1)]. \tag{6}
$$

### Two competitors

Given the uncut Palm past, run the future **without** the selected event's offspring. Call the next passing time and parent score $T,H_o$. This future includes children born after zero from all past shocks, hidden cascades, and new immigrants. Conditional on the past, it is independent of the selected mark by the independent Poisson increments in Section 3. Against it race the descendants of a mark $x$ at zero. Let $U,H_u$ be their first passing time and score, with $U=\infty$ and score zero for no passage. There are no finite ties.

Using $P^0(X_0\ge d)=r$ in (6) gives the identity
$$
 \begin{aligned}
 C_p(d)/(\theta c)&=\theta c E^0[zW(H_o)]+D,\\
 D&=E^0\!\int f_d(x)A(x)[1+\theta z v(x)]\\
 &\quad{}\times E_x[{\bf1}_{U<T}\{W(H_u)-W(H_o)\}]\,dx .
 \end{aligned} \tag{7}
$$
The outer expectation includes the old future; $E_x$ covers only the new subtree. The first term is what remains if the current birth cannot supply its successor. The second is exactly the correction for replacing that successor. A chosen event's future siblings belong to the old side.

\newpage

## 5. The replacement term at a fixed cut

Through Section 11 take the limit in Theorem A. Let $G(t)=\int_0^t g$. A typical ordinary mark produces any children with probability at most
$$
 m_\epsilon=E_f[\min(1,k)] = O(\ell).
$$
Indeed split at $x_*=\log(1/(n\epsilon))/(1-\epsilon)$, so $k(x_*)=1$, $x_*\sim\log(1/\epsilon)$ and the mass beyond is $O(\epsilon)$. Below it integrate $n\epsilon e^{-\epsilon x}$. Also $E_f[k^2; x\le x_*]=O(\epsilon)$, by integrating the exponential with exponent $1-2\epsilon$ for small $\epsilon$.

For $x\le x_*$, two or more direct children cost at most $k^2/2$ in probability. Any grandchildren cost at most $2 k m_\epsilon$ by (2). Ignoring these possibilities, the replacement needs just one direct child by $T$ that passes the cut. The exact one-child factor is $k e^{-k}$; replacing it by $k$ costs at most $k^2$. Its passing probability is $r[1+\theta h(x)(1-r)]$, and its parent score is $h(x)$.

For fixed $r>0$ the tail $x>x_*$ in (7) costs $O(\epsilon/r)$. The preceding errors, averaged below the split, cost $O((\epsilon+\ell^2)/r)$ since $|W|\le2$ eventually. Replacing $W(H)$ by $H$ and the two factors $1+O(\theta)$ by one costs $O(\theta\ell/r)$. Thus
$$
 D=E^0\left[G(T)\int_d^{x_*} n\epsilon e^{-\epsilon x}
       A(x)(h(x)-H_o)\,dx\right]+o(\ell).
$$
Here $r$ cancels against the normalization of $f_d$. Uniformly on this integration interval $h(x)=-1+o(1)$. Only a bounded initial length has $A(x)\ne 1-p$. Consequently
$$
 D/\ell=-n(1-p)E^0[G(T)(1+H_o)]+o(1). \tag{8}
$$
The negative sign reflects the **edge-weighted** median $\log(2)/\epsilon$: even the parents close to $x_*$ lie far below it.

\newpage

## 6. Quiet times and bursts

### At an ordinary time

The stationary background almost surely has finite local counts. As $\epsilon\downarrow0$, the probability of seeing any triggered event in a fixed time window tends to zero, even though its expected count does not. To see this, first discard contributions from immigrants more than $M$ time units before the window. For a window $[0,K]$, their expected count is bounded by
$$
 \mu K\sum_{j\ge1} n^j P(D_1+\cdots+D_j\ge M)
$$
where delays $D_i$ have density $g$. This goes to zero as $M\to\infty$ uniformly in $\epsilon$. Of the remaining immigrants the expected number having any offspring at all is at most $\mu(M+K)m_\epsilon$.

Also $\Lambda\to\mu$ in probability at ordinary times. Contributions of ages $>M$ have expectation $Ln\int_M^\infty g$, and in a bounded past window only immigrants remain with high probability. Their finite collection of productivities tends to zero in probability since their mark law is fixed.

### At a typical event

Conditional on $J=0$, the remaining process is just this stationary background. Then $T$ converges in law to an exponential of rate $\mu r$, $H_o\to0$ in probability and $z\to0$ in probability. We can restrict to a bounded window first since the next passing immigrant gives an exponential upper bound.

Conditional on $J\ge1$, $\Lambda\to\infty$ in probability: even the direct parent has $\epsilon x$ of order one with a bounded density relative to an exponential by (5), so $k(x)\to\infty$ in probability. Its age has the fixed law $g$. Across the next interval of length $u$, pre-existing sources have total birth rate at least $(1+u)^{-1-q}\Lambda$ and pass with probability at least $r(1-\theta)$. Hence $T\to0$ in probability. From (8), using boundedness,
$$
 D/\ell\to -n(1-p)(1-n)\widehat g(\mu r).
$$
The Laplace transform enters by averaging $G$ at the exponential waiting time. No independent thinning of the actual aftershock process has been assumed.

\newpage

## 7. The score seen twice

We next show
$$
 E^0[z W(H_o)] = E^0[z^2]+o(1). \tag{9}
$$
The immigrant part is negligible by Section 6. On $J\ge1$, ignore for a moment children of sources born after zero. Given the past, the first passing birth from pre-zero sources or new immigrants has time $T'$ and its source is sampled with weights
$$
 k(x_i)g(u_i+T')[1+\theta h(x_i)(1-r)]
$$
plus immigrant weight $\mu$. This follows by ordinary thinning of the **direct** independent Poisson clouds, given the past. $T'\to0$ by the same bound used for $T$. Each weight compared with its zero-time unthinned value has ratio in
$$
 [(1+T')^{-1-q}(1-\theta),\,1+\theta].
$$
Thus the conditional mean score differs from $z$ by a quantity tending to zero in mean, by boundedness. Conditioning also on ancestry does not alter the fresh Poisson increments.

Why can one ignore new sources here? Before $T'$ the expected number of failed births from the old sources is at most $1/[r(1-\theta)]$, by exposing their birth marks in order. Each failed birth has probability at most $2m_\epsilon/(1-r)$ of having any children, since its conditional density below $d$ is bounded by $2f/(1-r)$ for small $\theta$ (use $(1+\theta)/(1-\theta)\le2$). For $r=1$ there are no failures. A union bound shows that the chance of a change in the winning source tends to zero. Finally $W(H)-H=O(\theta)$ uniformly. This proves (9).

### A caution about the variance

Although $\Lambda$ diverges in the burst component, replacing the ratio $B/\Lambda$ by a ratio of unconditional means is unjustified. For small $\epsilon$, even the productivity second moment under $f$ is infinite. We compute the limiting score variance by resolving the largest ancestor in the Palm history. We need only a bounded ratio, not convergence of the intensity in mean.

\newpage

## 8. One very productive ancestor

Fix $J=j\ge1$ and the ages. In scaled variables $y_i=\epsilon x_i$ for the ancestors, their joint law converges in total variation to independent unit exponentials. For fixed $j$ the density ratio in (5) is between $(1-\theta)^j$ and $(1+\theta)^j$, even conditional on the starting mark. Fix a realization with distinct positive $y_i$ and unique maximum $y$. Write
$$
 w=1-e^{-y},\quad a=nw,\quad K=k(y/\epsilon),\quad
 R_a=\sum_{l\ge0}a^l g^{*(l+1)}
$$
with convolution in time. Let $t>0$ be the maximum ancestor's age. We claim that in conditional probability
$$
 \frac{\Lambda}{K}\to R_a(t),\qquad
 \frac{B}{K}\to w g(t)-(1-w)R_a(t). \tag{10}
$$

First separate the ordinary offspring trees attached to each path vertex. For a vertex of productivity $K'$ their expected total descendant productivity is at most $2K'n/(1-n)$: its child law is bounded by $2f$ and each generation from $f$ preserves that density in expectation. Multiplication by $\sup g=q$ bounds the rate. Other ancestors with $K'/K\to0$ can therefore be dropped, including their own birth rates as sources. The independent background has finite mean rate. Only the largest vertex and its ordinary trees remain. Generations beyond a fixed depth $m$ cost at most $2q n^{m+1}/(1-n)$ in expected normalized absolute rate.

### Removing oversized marks

The probability of **any** ordinary descendant of this vertex exceeding mark $y/\epsilon$ is at most
$$
 2K e^{-y/\epsilon}/(1-n)=2n\epsilon e^{-y}/(1-n).
$$
Prune on first crossing that level. For $0<\delta<y$ further prune at $(y-\delta)/\epsilon$. The normalized mean rate lost in this second step is $O(\delta)$, with $n,q$ fixed. Indeed sum over all vertices in the strip, even overcounting: their expected total productivity divided by $K$ is at most $2n\delta/(1-n)$ by integration under $f_*$, and each costs at most $q[1+2n/(1-n)]$ times its productivity including descendants. These arguments apply to the signed rate as well.

\newpage

## 9. Concentration and averaging

In the further pruned trees, the largest allowed productivity $K_-=k((y-\delta)/\epsilon)$ satisfies $K_-/K\to0$. For any fixed generation the sum of a test $k(x)F(x,u)$ over its members born before zero, $|F|\le C$, divided by $K$, concentrates at its mean. Indeed, given the previous generation, the mean is a sum of the same type with test bounded by $2n C$ (keep the pruning). Expected conditional variance of the normalized sum is at most a constant times $K_-/K$, using the Poisson variance identity, $k^2\le K_- k$ and the first moment bound in Section 8. Iterate total variance back to the fixed vertex. This covers $F=g(u)$ and $F=h(x)g(u)$.

At fixed depth $l\ge1$, the $l$ kernel correction factors in (2) converge uniformly to 1. Integrating productivity at each retained step then gives limiting mean
$$
 a_-^l g^{*(l+1)}(t),\qquad
 a_-=n w_-,\qquad w_-=1-e^{-(y-\delta)}.
$$
For the signed rate multiply this by $w_- -1$, the mean of $2u-1$ on $[0,w_-]$. Depth zero contributes $g(t)$ or $(2w-1)g(t)$. Taking the pruning error to zero and the depth to infinity proves (10), since all series are dominated by geometric tails.

### The constant in (3)

In the limiting Palm experiment the $w_i$ are independent uniforms. For the maximum to be at distance $i$ edges back, $1\le i\le j$, with value in $dw$ and age in $dt$, the unconditional weight at depth $j$ is
$(1-n)n^j w^{j-1}g^{*i}(t)\,dw\,dt$.
Sum over $j\ge i\ge1$. By (9), (10), positivity of $g$, bounded convergence of ratios and the geometric tail of $J$, we obtain
$$
 S=n(1-n)\int_0^1\!\frac{dw}{1-nw}
 \int_0^\infty R_{nw}(t)
 \left(w\frac{g(t)}{R_{nw}(t)}-(1-w)\right)^2 dt . \tag{11}
$$
The measure before the square has total mass $n$; the remaining $1-n$ contributes zero. Together with Sections 5–6 this proves (3).

\newpage

## 10. Certifying the two fixed signs

Since $R_{nw}\ge g$ and $\int R_{nw}=1/(1-nw)$, Cauchy–Schwarz gives
$$
 1-nw\le I(w)=\int_0^\infty g^2/R_{nw}\le 1 .
$$
In (11) the inner integral is
$$
 w^2 I(w)-2w(1-w)+(1-w)^2/(1-nw). \tag{12}
$$
The lower substitution is positive after integration: it is a square divided by $1-nw$, nonzero near zero. At $n=1/2$ elementary integration yields
$$
 \frac{1}{12}\le S\le 2\log 2-\frac54 < \frac{14}{100}.
$$
For example, the difference between the two integrals is $\int_0^1 w^3/(8-4w)\,dw$.

For $q=1/2$ integrate by parts and substitute $u=\sqrt{b(1+t)}$ to get
$$
 \widehat g(b)=1-e^b\sqrt{\pi b}\,\operatorname{erfc}(\sqrt b).
$$
At $n=q=1/2,\ \mu=1,\ p=1/5,\ s=8$, the limit in (3) is
$$
 F(r)=\frac{32}{25} r S-\frac15 \widehat g(r).
$$
In particular the following outward enclosures suffice:

| Retained fraction $r$ | $\widehat g(r)$ | $F(r)$ |
|:--|:--|:--|
| $1$ | $(0.242,0.243)$ | $(0.058,0.127)$ |
| $1/10$ | $(0.594,0.595)$ | $(-0.109,-0.101)$ |

The supplied rational checker uses a convergent expansion for each transcendental quantity. The signs can also be checked without special functions: $\widehat g(1)<1/2$ by bounding $g$ by $1/2$; $\widehat g(1/10)\ge e^{-1/10}(1-1/\sqrt{2})>1/4$ by using $[0,1]$. These inequalities already suffice. The common denominator $\theta c\ell$ is positive. Thus both strict signs hold simultaneously for every sufficiently small $\epsilon$.

\newpage

## 11. Independent check by the direct parent

There is a way to verify the sign example without calculating the time profile in (10). In fact the lower bound in Section 10 comes directly from a statistic of the Palm past.

Write $H_0$ for the selected birth's parent score (zero if immigrant). Under $E^0$ we have $z=E^0[H_0\mid\text{past}]$. Consider the past statistic
$$
 M_\epsilon=1-\exp\{-\epsilon\log(1+\Lambda)\}.
$$
Given fixed scaled ancestors as in Section 8, $\epsilon\log(1+\Lambda)$ converges in probability to their maximum $y$. The lower bound uses just the maximum vertex's rate $K g(t)$. The upper bound follows by Markov's inequality from the conditional first moment $O_j(1+K)$, with no pruning. On $J=0$ the limit is zero. Hence $(M_\epsilon,H_0)$ converges in law to $(W_*,H_*)$, where $W_*$ is the maximum of $J$ uniforms and $H_*$ is twice the first uniform minus one; both zero on $J=0$.

On $w>0$ the limiting maximum density is $n(1-n)/(1-nw)^2$. Conditional on the maximum, the probability that the direct parent is the maximizer is $1-nw$ (sum the geometric weights, with one choice versus $j$). Otherwise its uniform value has mean $w/2$. Thus
$$
 m(w)=E[H_*\mid W_*=w]=w(1-nw)-(1-w),\quad w>0,
 \qquad m(0)=0.
$$
Using $E^0 z^2\ge E^0[2H_0\phi(M_\epsilon)-\phi(M_\epsilon)^2]$ for any continuous $\phi$ on $[0,1]$ and approximating $m$ in mean square (interpolate near zero keeping the atom), we get
$$
 \liminf E^0 z^2\ge E[m(W_*)^2].
$$
This is exactly the lower integral in Section 10. Conversely $\limsup E^0 z^2\le n$ by Section 6. Even this loose upper bound gives $F(1/10)<0$ using the table. Hence the two signs follow also from a first moment argument that never sums a renewal profile. The sharper coefficient in (11) describes additional information retained by the ages.

\newpage

## 12. Very high cut: isolating one family

Now fix all model parameters. Write $\eta=e^{-\epsilon d}=r^\epsilon$. We need small errors **after** extracting the factor $\theta c$ in (6). Since $W$ is bounded by $1/(1-\theta)$ this becomes a question about the parent of the next retained event.

Under $E_d$ split the future into:

1. an independent stationary background (all other immigrant clusters);
2. relatives in the distinguished cluster outside the selected event's own descendant tree;
3. the selected event's descendants.

### Relatives

Path ancestors themselves are in the past. An ancestor with mark $x$ produces, in its ordinary side trees, at most $2k(x)r/(1-n)$ expected retained births by the same domination as in Section 8. Its conditional mark density going backward is bounded by $2f_*$. With $K_0=2/(1-n)$,
$$
 E_*\min(1,K_0 r k(X))=o(\eta).
$$
Indeed choose $\alpha$ strictly between $\epsilon$ and $\min(1,\epsilon/(1-\epsilon))$ and use $\min(1,u)\le u^\alpha$; $E_* k^\alpha<\infty$. Multiplying by $2E_d J$ proves that the chance of any competing relative is $o(\eta)$.

### A typical cluster has at most one visible birth to first order

Let $N$ count retained events in an ordinary immigrant cluster. Then $EN=r/(1-n)$ and
$$
 E[N;N\ge2]=o(r). \tag{13}
$$
To see this, size-bias by the retained births, exactly the distinguished cluster of Section 3. Its other visible births can include path ancestors (probability at most $2\eta E_d J$), their ordinary off-path families as just bounded, and descendants of the selected event. The latter have expected number at most
$$
 2r E_{f_d} k/(1-n)=2n\eta/(1-n).
$$
All three terms vanish. This proves (13) despite unbounded cluster variance. For a child subtree whose initial density is $K_x$, the same $o(r)$ bound holds uniformly in $x$ by domination by $2f$.

\newpage

## 13. The first visible birth in the background

Let $T_b,H_b$ denote the next retained time and parent score in the independent background, starting at time zero, and write $W_b=W(H_b)$. This is a time sample and may be biased relative to an event sample. Nevertheless
$$
 E W_b=o(1). \tag{14}
$$

Keep only immigrant clusters with exactly one retained event. By independent Poisson marking and time displacement these singletons form a stationary marked Poisson process of rate $\mu P(N=1)\sim Lr$, independent of all multiple clusters. The parent score of a singleton includes the possibility of an unobserved parent. The event-sampled average of $W$ across **all** retained events is exactly zero: the mean of $A$ is zero and the conditional formula of Section 4 applies at birth. By (13) and boundedness the singleton score $W$ therefore also has mean $o(1)$. The first future singleton has that same score law.

The expected number of multiple-cluster retained births before this singleton is their rate $\mu E[N;N\ge2]$ divided by the singleton rate, by independence. This tends to zero, proving (14). Also $P(T_b\le M)\le Lr M$ for every fixed $M$.

### One descendant normally supplies the whole signal

Given $X_0=x$, the retained descendant count $V$ is a sum over a Poisson number of independent child subtrees. The expected number in subtrees with multiplicity is $k(x)o(r)$ by (13). The number of subtrees with any retention is Poisson with mean at most $K_0 r k(x)$. For singleton subtrees, the expected number accompanied by another hit subtree is at most
$$
 K_0 r k(x)\min(1,K_0 r k(x))
$$
by Poisson insertion. Averaging over $x=d+u$ with $u\sim f$ gives
$$
 E_d[V;V\ge2]=o(\eta).
$$
Indeed $r k(d+u)/\eta=n\epsilon e^{(1-\epsilon)u}$ is integrable against $f$ and the minimum goes pointwise to zero. These bounds use neither sibling independence after size bias nor finite second moments.

\newpage

## 14. High-cut coefficient

The expected number of visible descendants born later than $M$ is bounded by
$$
 2 n\eta \sum_{j\ge1} n^{j-1}P(D_1+\cdots+D_j>M).
$$
The series tends to zero with $M$. For a visible descendant by $M$, the chance of displacement by the independent background is at most $LrM$. First take $d\to\infty$ and then $M\to\infty$. By Sections 12–13, in (6) we may start with $W_b$, then add $W(H_i)-W_b$ for **each** visible descendant $i$, with error $o(\eta)$ in that expectation. Indeed multiple hits cost at most a constant times $E_d[V;V\ge2]$, and relatives can first be removed at bounded cost times their probability. The initial term vanishes by independence and centering. The subtractions contribute $o(\eta)$ by (14), independence and $E_d V=O(\eta)$.

Conditional on $x$, the expected sum of $W$ over passing direct children is $r k(x)h(x)$, because the denominator cancels the passage factor. To propagate this through generations observe that
$$
 \int K_x(dy) k(y)h(y)=n\theta b h(x),
 \qquad b=E_*[v h].
$$
Thus the expected sum over all passing descendants is $r k(x)h(x)/(1-n\theta b)$. The recursion is absolutely summable by the first moment bound. Integration against $f_d$ gives
$$
 \frac{C_p(d)}{\theta c}
 =\frac{n\eta}{1-n\theta b}
 \left[(p^\epsilon-p)-\eta(p^{2\epsilon}-p)\right]+o(\eta).
$$
This is (4); the displayed subleading contribution from integrating the marks is **not** claimed to dominate the error.

Finally $C_p$ is continuous at every finite $d$: couple under the uncut Palm law with the indicator of a retained start and divide by $r$. Almost surely no mark equals either limiting boundary; until the next event exceeding $d+1$ there are only finitely many decisions. Dominated convergence applies. Thus (1) really requires at least two sign changes. It does not rule out further ones.

\newpage

## 15. What a finite counterexample would need

For the unresolved question a scan over cutoffs would need to find a **negative, positive, negative** triple, with the *same parameters*, and validate all three signs. Here is one possible rigorous approach that does not require simulating an infinite past.

Use the retained Palm construction of Section 3 and keep the first $j_0$ ancestral levels, treating $J>j_0$ as failure with probability $n^{j_0+1}$. Take a time horizon $M$; failure to have a passing background immigrant costs $e^{-\mu r M}$. Ignore background roots before $-B_0$, at cost at most
$$
 \mu M\sum_{j\ge1}n^j\min\{1,j(1+B_0/j)^{-q}\}
$$
by Section 6 and a union bound on delays. Ignore background generations after $m$ at cost $L M n^{m+1}$, from the stationary rate. These costs vanish in the indicated order: choose the horizon, then the lookback and generation limits.

For the selected birth and its at most $j_0$ ancestors, bound their marks by $b_0\ge d$, charging $e^{-(b_0-d)}+2j_0 e^{-\epsilon b_0}$. Ordinary trees attached to them, including the new descendants, then cost at most
$$
 (1+j_0)\,2 k(b_0)n^m/(1-n)
$$
in probability of any birth beyond generation $m$ from its attachment. This follows by integrating direct children against at most $2f$. No bound on the lengths of path delays is needed if they are integrated directly.

These are error bounds for omitting events, not quadrature estimates. With $|A(X_0)A(X_1)|\le1$, one may output zero if there is no successor in the approximation and charge twice the total error probability. One would still have to enclose the finite-history expectation, e.g. by capping counts and marks with explicit tail costs and bounding integrals on cells that straddle a change of chronological order. We have no such triple. The signs in Section 10 are for the limit and are tested by a much smaller checker.

### A failed shortcut

Equation (3) has at most one sign change in $d$, but is not uniform as $r\downarrow0$. Using it to infer a negative tail at fixed parameters contradicts (4). In the opposite direction, (4) has a vanishing prefactor as $\epsilon\uparrow1$. Neither estimate controls all intermediate cuts.

\newpage

## 16. Sources and scope

1. I. Spassiani and G. Sebastiani, [Magnitude-dependent epidemic-type aftershock sequences model for earthquakes](https://doi.org/10.1103/PhysRevE.93.042134), Phys. Rev. E **93**, 042134 (2016). See [preprint](https://arxiv.org/abs/1504.05868v1), Observation 3 and Appendix C, Eq. (92), for the model. Their Section 5 discusses inter-event times. See also the [companion study](https://doi.org/10.1002/2015JB012398) ([preprint](https://arxiv.org/abs/1508.04152)) on real and simulated catalogs.
2. S. Mikami and T. Hatano, [Earthquake magnitude clustering revealed by information gain](https://doi.org/10.1103/r5b3-8h6v) (2026), [preprint](https://arxiv.org/abs/2612.16266v1), Figs. 1–3 and discussion. We use their preceding-event quintile perspective and varying thresholds. Our symmetric top-fifth indicator is distinct from estimating a slope or a KL divergence.
3. A. Saichev and D. Sornette, [Renormalization of branching models of triggered seismicity from total to observable seismicity](https://doi.org/10.1140/epjb/e2006-00242-6) (2006), [preprint](https://arxiv.org/abs/physics/0507024). The distinction between hidden events and absent events is essential here.
4. G. Petrillo and J. Zhuang, [Verifying the Magnitude Dependence in Earthquake Occurrence](https://doi.org/10.1103/PhysRevLett.131.154101) (2023), [preprint](https://arxiv.org/abs/2307.01432). See the discussion of chronological pairing versus declustering.
5. D. Gossett, M. R. Brudzinski, Q. Xiong and J. C. Hampton, [The Pattern of Earthquake Magnitude Clustering Based on Interevent Distance and Time](https://doi.org/10.26443/seismica.v3i2.1094) (2024), including the supplementary empirical-rank comparison.
6. S. Nandan, G. Ouillon and D. Sornette, [Are Large Earthquakes Preferentially Triggered by Other Large Events?](https://doi.org/10.1029/2022JB024380) (2022), [preprint](https://arxiv.org/abs/2104.04592v2). A different model of parent dependence and forecasting.

**Scope.** This question is proposed here. We do not attribute the sign-window conjecture to these authors. This is a stationary temporal calculation with a hard lower cutoff, no upper cutoff, no spatial selection, no short-term masking and mark-independent delays. The sign examples should not be used as estimates of seismic risk.

Equal proposer contributions, including guidance and computing resources. Model and software disclosed in the accompanying guide.
