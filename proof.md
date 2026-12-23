# Sublinear variance in one-dimensional ballistic deposition

## 1. Statement

Use the exact model in [Physics Commons PC-90623](https://github.com/OpenRSI-Foundation/physics-commons/issues/5010). Each integer site has an independent rate-one Poisson clock. Starting with all heights zero, at a ring at $x$ replace $h_x$ by $\max(h_{x-1},h_x+1,h_{x+1})$.

**Theorem.** There is an absolute constant $C$ such that

$$
 \operatorname{Var} h_0(t) \le C\frac{t}{\log(2+t)}\qquad(t\ge1).
$$

This is a computer-assisted partial result. The only computational input is the [speed lemma](speed.md), with two finite integer tests. The theorem leaves the exponent $2/3$ open.

We use the reversed paths of [Penrose](https://arxiv.org/abs/math/0608540) in the formulation of [Sudijono, equations (7)–(8), Theorem 1.1](https://arxiv.org/pdf/2609.24056). Start a path at zero. At each ring of its current site it can stay for one unit of reward or jump to either neighbour for zero reward. Let $F_t(z)$ be the largest reward at endpoint $z$, with $-\infty$ for an unreachable site, and $H_t=\max_z F_t(z)$. A superscript $a,x$ specifies a fresh path starting at time $a$, site $x$, with the subscript still denoting **duration**. For the duality $h_0(t)\stackrel{d}=H_t$, trace the alternatives in each original update backwards in time. Reversal of the independent clocks on $[0,t]$ preserves their law. A self predecessor earns one and a neighbouring predecessor earns zero. The flat initial data permit an arbitrary terminal site in reversed time. The same reversal works jointly for all starting sites using the same clocks, and also with any single ring deleted. Finiteness of the paths follows from the path count in [speed.md](speed.md).

The obstacle to a direct variance proof is that deleting a single ring can cause an arbitrarily large loss. The key estimate below is a moment of order **strictly above two** for the deletion losses summed over the rings. Two features of one dimension make this possible.

* A large loss forces a long stretch of a maximizing path to move nearly at the speed of the outermost reachable site. Such stretches sacrifice reward by the speed lemma and cannot occupy much of a maximizing path.
* Over a shorter time interval, every large-loss ring must be compulsory for mere reachability, irrespective of reward. Coalescence of the earliest horizontal crossings bounds the number of these rings.

Spatial averaging and a Boolean variance argument will then yield the logarithmic gain. Constants $c,C>0$ may change from line to line.

## 2. Concentration and mean estimates

Write $v=\lim_{t\to\infty}\mathbb E H_t/t$ and $m(t)=\mathbb E H_t\le vt$. We use Sudijono's concentration estimate for $t\ge1$,

$$
 \Pr(|H_t-m(t)|>u)\le C\exp[-cu^2/(t+u)] .
 \tag{1}
$$

The estimate $0\le vt-m(t)\le C\sqrt{t\log(2+t)}$ follows as in [Kuang, #5397, equation (4)](https://github.com/fykuang02/PC-90623/blob/40df6efc01e84343357bb54857ce12082a3854fc/README.md). Indeed the expected number of reachable sites at time $t$ is $O(1+t)$ by the path count. Conditional on the past, each such site has future maximum distributed as $H_t$ over the next $t$ units, and $H_{2t}-H_t$ is at most the maximum of these future maxima. A union bound and integration of (1) give $m(2t)\le 2m(t)+C\sqrt{t\log(2+t)}$. Sum after dividing by $2t$ along doublings. For durations below one we will also use the path count directly.

### Arrival at a prescribed site and reward

Let $T(z,k)$ be the first time a path reaches $z$ with reward at least $k$, $z\in\mathbb Z$, $k\in\mathbb Z_{\ge0}$. Scores never decrease. Put $\mu(z,k)=\mathbb E T(z,k)$ and $n=|z|+k$. Following a fixed route shows $\mu(z,k)\le n$. The following version of Sudijono's remaining-time argument gives

$$
 \Pr(|T(z,k)-\mu(z,k)|>u)\le 2\exp[-cu^2/(n+u)] .
 \tag{2}
$$

Here is a justification for this target. Work first in a finite interval containing zero and $z$, suppressing moves out of it and capping scores at $k$. With $r$ the expected remaining time, an update at site $i$ decreases $r$ by $d_i\ge0$ by monotonicity. At each pre-target state the first-step equation gives $\sum_i d_i=1$, so $d_i\le1$. All required states have finite mean remaining time by the fixed-route bound. Up to the target time $T$, the process $s+r(\text{state at }s)-r(\text{initial})$ is a martingale with unit slope and jumps $-d_i$. Its exponential with parameter $\lambda$, compensated by subtracting $2\lambda^2(s\wedge T)$ in the exponent, is a supermartingale for $|\lambda|\le1$ by $e^{-\lambda d}-1+\lambda d\le 2\lambda^2 d$ on $[0,1]$. At deterministic time $s=\mathbb E T+u$ on $\{T>s\}$ the martingale is at least $u$. At $s=\mathbb E T-u\ge0$ on $\{T<s\}$ the stopped martingale is at most $-u$. Taking the appropriate sign and $|\lambda|=u/(4(n+u))$ gives (2). Increasing the intervals gives convergence of the hitting times and means by the fixed-route domination and finiteness of any realized path.

### A quantitative convexity estimate

For integer vectors $w=(z,k)$ as above write $|w|_1=n$. Concatenation at a hitting time, using fresh clocks thereafter, gives subadditivity of $\mu$. It is also 1-Lipschitz in the sum norm by adding horizontal steps and using monotonicity and the cost of one additional stay for a reward increment. Define $g(w)=\lim_{j\to\infty}\mu(jw)/j$. Subadditivity gives this limit, and $g$ extends by homogeneity and continuity to a convex function on $\mathbb R\times[0,\infty)$. In detail, it is subadditive and homogeneous for positive integer multiples on the lattice, so rational scaling is well defined and the Lipschitz bound extends it to real arguments. We have $g(z,0)\le |z|$. We need the uniform bound

$$
 0\le \mu(w)-g(w)\le C\sqrt{n\log(2+n)} .
 \tag{3}
$$

We give a short planar argument. Take a realizing path to $2w$ at time $T(2z,2k)$. Its reward on arrival is exactly $2k$ if the first arrival occurs by a stay, but might be larger if it arrives horizontally. In the latter case **count only the first $2k$ stays** as reward. This convention is used only for the following division of the path. Plot the horizontal coordinate and this counted reward, starting at $(0,0)$ and ending at $2w$. Regard the steps as a continuous piecewise linear curve. There is a subarc with displacement $w$. For $k>0$, first perturb the second coordinate to be strictly increasing by adding $\epsilon$ times the path parameter on $[0,1]$. Slide an interval of half the resulting total vertical increase from the start to the end. Its horizontal displacement is continuous and the initial and final values sum to $2z$. Take a subarc with horizontal displacement $z$ and pass to a subsequential limit as $\epsilon\downarrow0$. For $k=0$ use the intermediate value theorem on the first coordinate. Rounding the cuts to vertices costs at most two in the sum norm. The middle piece and the combined outside pieces therefore each have total displacement within two of $w$.

With probability at least $1-C(2+n)^{-3}$, $T(2z,2k)\le Cn$, all visited sites are within $Cn$ of zero and, simultaneously for every subpath, the mean arrival time for its displacement and counted reward is bounded by its duration plus $C\sqrt{n\log(2+n)}$. Indeed (2) and the path bound give the first two claims. Apply (2) to all integer start times and sites in this box, all displacements of size at most $2Cn$ and all reward targets at most $2n$. There are only polynomially many tests. Round the starting time of a subpath down, waiting at its start site and taking any rewards available until its actual start. This increases the comparison time by at most one. Every actual subpath earns at least the counted reward. These statements also hold for subpaths beginning just after an event. Constants can be enlarged for small $n$.

Apply this estimate to the at most three pieces, then subadditivity for the two outside pieces and the Lipschitz bound for rounding. This gives $2\mu(w)\le T(2z,2k)+C\sqrt{n\log(2+n)}$ on the good event. Take expectations, using $\mu(w)\le n$ on the exceptional event. Iterating the resulting inequality over doublings gives (3).

## 3. How many whole blocks can be fast?

Fix $t\ge1$ and choose one maximizing path $P$ to achieve $H_t$, for example by the canonical rule in [speed.md](speed.md). For an integer $L\ge1$, divide time into blocks of length $L$ starting at zero. Let $K$ count the complete blocks on which the absolute displacement of $P$ is at least $0.999L$. Then

$$
 \mathbb E K\le C\,t\log(2L)/L^2 .
 \tag{4}
$$

To see this, fix $k\ge1$ with $kL\le t$. Ignore the event that some path from the origin uses more than $C_0t$ rings. Its probability is at most $Ce^{-ct}$ for a sufficiently large $C_0$. Choose $k$ disjoint complete blocks and prescribe the start and end sites of $P$ on each of them. The number of choices consistent with the ring bound is at most

$$
 \exp\big[C k\log(2+t/k)\big].
$$

Indeed the time choices cost at most $\binom{\lfloor t/L\rfloor}{k}$. Starting from zero, the list of $2k$ site increments, including the intervening displacements, has total absolute value at most $C_0t$. Count these increments by signs and weak compositions.

For each choice, use in each selected interval the maximum reward from its prescribed start to any site at distance at least $0.999L$. Denote these variables by $Y_i$, possibly $-\infty$. In each intervening interval, including the initial and final ones, use the unrestricted maximum from its prescribed start, with duration $r_j$. The resulting random variables are independent for fixed choices, by their time intervals. In particular there is no conditioning of their laws on the optimizing path.

Let $B$ be the number of $Y_i$ exceeding $1.933 L$. The [speed lemma](speed.md) gives $\Pr(B>k/2)\le C^k e^{-c kL}$. Otherwise the sum of all the segment rewards is bounded above by

$$
 vt-\tfrac12(1.937-1.933)kL+\sum_i Z_i ,
$$

where the $Z_i$ can be taken to be the positive parts of the unrestricted maxima minus $v$ times their respective durations, on **all** selected and complementary intervals. This uses $v\ge1.937$ and the unrestricted bound also on the exceptional selected intervals. For an interval of duration $r$, (1), $m(r)\le vr$ and the path bound for $r<1$ imply

$$
 \mathbb E e^{\lambda Z_i}\le C \exp[C\lambda^2(r+1)]
 \qquad(0\le\lambda\le c).
$$

For example integrate the tail bounded by $C\exp[-c\min(u^2/(r+1),u)]$ and complete the square on the Gaussian part. Since there are at most $2k+1$ intervals, Chernoff's inequality with $\lambda$ a sufficiently small multiple of $kL/t$ gives

$$
 \Pr\big(\textstyle\sum_i Z_i>0.0009 kL\big)
 \le C^{2k+1}\exp[-c k^2L^2/t].
$$

The same bound for $H_t<vt-0.0009 kL$ holds, with possibly smaller $c$ and a larger prefactor, when $kL$ exceeds a sufficiently large constant times $\sqrt{t\log(2+t)}$, by (1) and the bound on $vt-m(t)$. Outside these tail events and with $B\le k/2$, the proposed segment rewards total at most $vt-0.0011 kL$, below $H_t$, so the prescribed choice cannot witness $K\ge k$.

Combining the bounds, for $k\ge A t\log(2L)/L^2$ with $A$ sufficiently large and $k\ge1$, we have

$$
 \Pr(K\ge k)\le Ce^{-ct}+C\exp[-c k^2L^2/t] .
$$

Indeed $t/k\le L^2$ in this range, so the count of choices is absorbed in the exponent, and $k^2 L^2/t\ge A k\log(2L)$ dominates the required multiple of $\log(2+t)$ since $t\le kL^2$. To sum the tail, terms with $k< A t\log(2L)/L^2$ contribute at most that threshold. For the other terms use $e^{-c k^2L^2/t}\le C t/(k^2L^2)$. This proves (4), including when the threshold is below one.

## 4. A local count of compulsory rings

Consider fixed space-time endpoints of an interval, one at site $a$ and the other at site $b$. Assume the second is reachable. Temporarily disregard the reward. A ring is *compulsory* if deleting it makes the second endpoint unreachable from the first. In one dimension the earliest crossing is achieved by moving directly towards $b$ at every available ring. Indeed every route must cross all intervening edges in the specified order. If $a=b$ no ring is compulsory.

Let $r=|b-a|\ge1$. Use the clocks from the fixed start time onwards, extending indefinitely if necessary. Write $A_i$ for the $i$th ring used by the direct earliest path, for $1\le i\le r$. For each $i$, let $I_i$ indicate that skipping $A_i$ and thereafter using the earliest route results in a strictly later arrival at $b$. Any compulsory ring must be among those with $I_i=1$, simultaneously for every feasible deadline.

If we only test delay through the $j$th crossing, $j\ge i$, its probability is at most $C/\sqrt{j-i+1}$. Immediately after skipping the ring the lag is a fresh exponential $Q_0$. At each subsequent site, given lag $d$, the earlier copy waits an exponential $P_l$. If $P_l>d$ the two routes merge at that ring. Otherwise the updated lag is $d-P_l+Q_l$ for a fresh exponential $Q_l$, by independent increments on this site. These exponentials can be chosen mutually independent since the successive sites are distinct. Survival of the delay for $s=j-i$ more steps requires

$$
 \sum_{l=1}^h P_l\le \sum_{l=0}^{h-1}Q_l \qquad(1\le h\le s).
$$

Merging the two sequences of arrival times gives independent fair labels. The event implies that in the first $s$ labels the number of $P$ arrivals never falls below the number of $Q$ arrivals. By reflection at the first negative partial sum this has probability $\binom{s}{\lfloor s/2\rfloor}2^{-s}\le C/\sqrt{s+1}$.

For $i_1<\cdots<i_j$, stop each delay test just before the next skipped crossing, with the last one run through $r$. These necessary tests use successive disjoint groups of site clocks. The random entry time of the earliest path into the next group is determined by the preceding groups, and the bound is uniform conditional on that time by independence and stationarity. Consequently with $i_{j+1}=r+1$,

$$
 \Pr(I_{i_1}=\cdots=I_{i_j}=1)
 \le\prod_{h=1}^j C(i_{h+1}-i_h)^{-1/2}.
$$

Summing over the positive gaps whose sum is at most $r$ gives

$$
 \mathbb E\binom{\sum I_i}{j}\le (C'\sqrt r)^j.
$$

In particular for $1\le r\le m$ the probability of more than $m^{0.55}$ compulsory rings is at most $C e^{-c m^{0.05}}$. Use $j=\lfloor c_0 m^{0.05}\rfloor$ with $c_0$ small, and $\binom{N}{j}\ge(N/j)^j$ for $N\ge j$. All bounds refer to the unconditioned clocks, with the event requiring reachability as well as many compulsory rings.

## 5. Sampling rare events along a path

Index unit cells by $b=(x,u)\in\mathbb Z\times\mathbb Z_{\ge0}$ with time range $[u,u+1)$. Write $N_b$ for their ring counts, using full cells even if they cross the final time. We record an elementary estimate for the dependence introduced by selecting a path after seeing the clocks.

Suppose cells are marked with probabilities at most $p$, with independence within each residue class modulo $R$ in the two coordinates. For the cells visited by $P$, including all columns traversed in each time interval, we have

$$
 \mathbb E\sum_{b\ {\rm visited}}\mathbf 1_{\{b\ {\rm marked}\}}
 \le C R^2 (1+t)\sqrt p .
 \tag{5}
$$

Indeed the visited cells form a lattice walk from zero of length at most $\lceil t\rceil$ plus the number of path rings. For fixed length bound $n$, if the walk visits $k$ distinct marked cells in one class, their first-visit order has total sum-norm displacement from zero at most $n$. Signs and weak compositions count these lists by $4^k\binom{n+2k}{2k}$, giving a probability at most $(C(n+1)\sqrt p/k)^{2k}$ for $k\le n+1$. Summing shows the expected maximum count over such walks is at most $C(n+1)\sqrt p$, including when $(n+1)\sqrt p<1$ by summing the geometric bound when sufficiently small.

To remove the length bound take $n=\lceil C_0(1+t)\rceil$ and then its successive doublings. For walks whose length lies between $n$ and $2n$, the path count gives probability $C e^{-cn}$ and the visited cells lie in a deterministic box of $O(n^2)$ cells. Cauchy–Schwarz gives an expected marked count there at most $C n^2 \sqrt p e^{-cn/2}$. Summing, and adding the residue classes for the initial length bound, proves (5).

We can also sum over dyadic level sets of nonnegative local weights. In particular any family $Z_b$ with fixed dependence range and uniformly bounded moments of every order satisfies

$$
 \mathbb E\sum_{b\ {\rm visited}} Z_b \le C_Z(1+t).
 \tag{6}
$$

For marks of range polynomial in $m$ and probability at most $C e^{-c m^\delta}$ with fixed $\delta>0$, we also have

$$
 \mathbb E\sum_{b\ {\rm visited}} N_b\,\mathbf 1_{\{b\ {\rm marked}\}}
 \le C_A(1+t)m^{-A}
 \tag{7}
$$

for any fixed $A>0$. Use Cauchy–Schwarz over the joint sum and expectation with (5) and (6) for $N_b^2$. No independence between a cell's count and its mark is required.

## 6. Large losses from deleting a ring

For a ring $e$ in the time range of interest put $D_e=H_t-H_t^{\setminus e}$, with the superscript indicating deletion in the same clocks. This is nonnegative by monotonicity. Only rings used by $P$ can have $D_e>0$.

Fix a sufficiently large integer $m$ and set $L=\lceil m^{9/5}\rceil$. We first explain what happens in an ordinary unit cell $b=(x,u)$ outside a local exceptional event. All exceptions below can be defined using only clocks at distance $O(L)$ in space and time from $b$ and have probability at most $C e^{-c m^\delta}$ for some fixed $\delta>0$.

Let $e$ occur at $s\in [u,u+1)$ on $P$. Let $j=\lfloor u/L\rfloor$ and let $a=\min(t,(j+2)L)$, $d=a-u\le2L$. Put $z=P(a)-x$ and denote by $k$ the reward of the portion of $P$ starting immediately before $e$ and ending at $a$, including the choice at $e$. We may ignore rings at deterministic interval boundaries, which almost surely do not occur. Define $b_L=L^{0.54}$, so $b_L=o(m)$.

First suppose $a=t$. Any reward earned on this portion is at most $H_d^{u,x}$, by starting at $x$ at time $u$ and waiting until $e$. If $d\ge1$, deleting $e$ still permits the path to wait at $x$ until $u+1$ and then achieve $H_{d-1}^{u+1,x}$. By (1) and the mean estimate both of these maxima are within $C b_L$ of $v$ times their respective durations outside the stated exception. For $d<1$ the original reward is at most $C b_L$ by the path count except with exponentially small probability. Hence $D_e<m$ in either case.

Next suppose $a<t$. We claim that $D_e\ge m$ forces

$$
 |z|>0.9998 d .
 \tag{8}
$$

Suppose $|z|\le0.9998d$. Outside the exceptional event $k\le C_1 L$ for a fixed sufficiently large $C_1$, by the path bound. Write $T^{u,x}(z,k)$ for the time from $(u,x)$ needed to reach $x+z$ with reward at least $k$. Since the original path realizes this target within time $d$, estimates (2) and (3) give $g(z,k)\le d+C b_L$. Put $k'=\max(0,k-m+1)$. If $k'=0$, then $g(z,k')\le0.9998d$. Otherwise, with $\gamma=(m-1)/k$, convexity gives

$$
 g(z,k')\le (1-\gamma)g(z,k)+\gamma g(z,0)
 \le d+C b_L-0.0002\gamma d .
$$

Since $d\ge L$ and $k\le C_1 L$, in both cases $g(z,k')\le d-cm$ for large $m$. Applying (2) and (3) from $(u+1,x)$ yields $T^{u+1,x}(z,k')\le d-1$. Thus after deletion one may wait until $u+1$, reach the same endpoint by $a$, wait there if needed and follow the rest of the original path. This loses at most $m-1$, proving (8).

For clarity, these applications of (2) are simultaneous over all $|z|\le2L$ and $0\le k\le C_1L$ for the two fixed starts. Deviations of size $b_L$ have probability at most $C\exp(-c L^{0.08})$ per test. One can use the clocks restricted to $[x-C_2L,x+C_2L]$ and a horizon $C_2 L$ for a sufficiently large constant $C_2$. More explicitly, it suffices to mark failures of the implications

$$
 T^{u,x}(z,k)\le d\ \Longrightarrow\ g(z,k)\le d+C b_L,\qquad
 g(z,k)\le d-1-C b_L\ \Longrightarrow\
 T^{u+1,x}(z,k)\le d-1
$$

using restricted paths. These are events up to duration $2L$. Also mark any path from the given starts using at least $C_2 L$ rings within that duration, which is detectable at its first $C_2 L$ rings and exponentially unlikely. Taking integer constants and increasing $C_2$ if necessary gives the same local tests for the terminal maxima. This ensures locality without conditioning on $P$.

Finally the displacement from $(u,x)$ to any site reachable by $(j+1)L$ has absolute value at most $(j+1)L-u+0.0002L$, except with probability $Ce^{-cL}$. This follows from the earliest direct horizontal path, whose number of steps in a given direction up to the block boundary has Poisson law of mean $(j+1)L-u$. Mark the failure, which can again be detected locally by reaching the first forbidden column. Subtracting this bound from (8) shows displacement at least $(1-0.0002\cdot 2-0.0002)L>0.999L$ on the entire next block $[(j+1)L,(j+2)L]$. In summary, outside marked cells every deletion loss of size at least $m$ occurs in a block **immediately preceding** a block counted in (4).

### Counting within a block

Partition each block of length $L$ into deterministic subintervals of length at most $\ell=\lfloor m/100\rfloor$, using $O(L/m)$ pieces and integer cuts, with a possible final truncation at $t$. We impose two more local tests on each cell in such a piece.

* Mark if a segment of $m$ consecutive rings on any path in that piece can include a ring at $x$. Such a segment starts within distance $m$ of $x$ and stays within distance $2m$ of $x$. For each possible start site, one may start at the beginning of the piece, waiting there until the segment begins. Thus the probability is at most $(2m+1)(3e\ell/m)^m$ by the path bound. If a ring of $P$ in an unmarked cell occurs in that piece then $P$ uses fewer than $m$ rings in the piece, since otherwise one could select $m$ consecutive rings containing it.
* Mark if for any two sites within distance $m$ of $x$ and at distance at most $m$ from each other, the reachable endpoints at the start and end times of the piece have more than $m^{0.55}$ compulsory rings. This is detected by direct crossings within the spatial interval between them up to the deadline. The bound of §4 and a polynomial union bound give the required small probability.

For each ring $e$ with $D_e\ge m$ in an unmarked cell, consider the two actual endpoints of $P$ on the piece. The ring must be compulsory for reachability between them. Otherwise a replacement earns at least zero, loses fewer than $m$ units and allows continuation. The same two endpoints apply to all such rings in the piece, so there are at most $m^{0.55}$ of them.

Combine (4), (7) and the count per piece. With $A$ arbitrarily large, we obtain

$$
 \mathbb E\#\{e:D_e\ge m\}
 \le C_A t m^{-A}
 + C\frac{t\log(2L)}{L^2}\frac Lm\,m^{0.55}
 \le C t\,m^{-2.25}\log(2m).
 \tag{9}
$$

The estimate for bounded $m\ge1$ follows by enlarging the constant, since the expected number of rings on $P$ is $O(t)$. Summing dyadically proves

$$
 \mathbb E\sum_e D_e^{\,2.1}\le Ct .
 \tag{10}
$$

## 7. Encoding the Poisson clocks by independent bits

For each unit cell encode its Poisson(1) count by the quantile of a uniform variable, then the times of its labelled rings by independent uniforms on that cell, using countably many time variables and retaining the first $N_b$. Encode all uniforms by independent unbiased binary digits. Use full cells and ignore rings beyond $t$. Write $\partial_i X$ for the difference between $X$ and its value after flipping bit $i$. We show

$$
 \sum_i\mathbb E(\partial_i H_t)^2\le C t .
 \tag{11}
$$

For a count bit of place $j\ge1$ it suffices to treat decreases and multiply by two by the flip symmetry. When the old and new counts are $n>n'$, delete rings with labels $n,n-1,\ldots,n'+1$ in this order. The squared change is at most $n$ times the sum of the squared individual changes. A deletion at level $k$ sees the independent times of the first $k$ labels, exactly as if the count had been $k$. The count uniform is independent of these times and the other cells. For any $k\le n$, the probability of starting at $n$ and crossing below level $k$ is at most $\min(p_n,2^{-j})$, where $p_n=e^{-1}/n!$, since the uniform must be within $2^{-j}$ above the threshold. Thus the coefficient of the expected squared deletion at level $k$ is at most

$$
 2\sum_{n\ge k} n\sum_{j\ge1}\min(p_n,2^{-j})
 \le C\sum_{n\ge k}n p_n(1+\log(1/p_n))
 \le C k^3 p_k,\qquad k\ge1.
$$

Here $\log(n!)\le n\log n$ and the remaining factorial tail is summable uniformly after division by $k^3p_k$. Summing over cells bounds the count-bit contribution by $C\mathbb E\sum_e N_{b(e)}^3 D_e^2$, since the last labelled deletion is among all the deletions at a given count. Rings after $t$ have zero deletion cost.

For a time bit at place $j$ the labelled event moves by $2^{-j}$. Both outcomes dominate the outcome with that event deleted. It suffices to bound the decrease from the larger outcome by its deletion cost, and multiply by two by symmetry. A change requires crossing the terminal time or a ring on the same column or within two columns. Indeed the updates at columns at distance greater than two have disjoint supports. For each cell let $\delta_b$ be the minimum of 1, all positive pairwise time spacings among the rings of the same unit time interval within two columns of the central column, and the distances of these times to $t$. Null ties may be ignored. Then at most $C(1+\log(1/\delta_b))$ bit places can matter per event. The union bound conditional on the counts, followed by averaging, gives $\Pr(\delta_b<r)\le Cr$ for $0<r<1$, uniformly in $t$.

Set $Z_b=1+N_b^3+\log(1/\delta_b)$. These marks have all finite moments and fixed dependence range. By (6), $\mathbb E\sum_{e\ {\rm used\ by}\ P} Z_{b(e)}^{21}\le Ct$, applying (6) to $N_b Z_b^{21}$. The losses vanish off $P$, so Hölder's inequality with exponents $21/20,21$ and (10) gives

$$
 \mathbb E\sum_e D_e^2 Z_{b(e)}
 \le \big(\mathbb E\sum_e D_e^{2.1}\big)^{20/21}
      \big(\mathbb E\sum_{e\ {\rm used\ by}\ P} Z_{b(e)}^{21}\big)^{1/21}
 \le Ct .
$$

This proves (11).

## 8. Spatial averaging and the variance bound

Use the same reversed clocks for all seeds, and let $X_x$ be the unrestricted maximum from site $x$. Write $M=\lfloor t^{1/4}\rfloor$, $A=M^{-1}\sum_{x=0}^{M-1} X_x$. For a bit $i$ associated with a cell $b$,

$$
 \Pr(\partial_i X_x\ne0)
 \le 2\Pr(\text{the chosen maximizing path from }x
               \text{ uses a ring in }b).
$$

Indeed if the value decreases, the original maximizing path must have used a ring there. Removing all rings in the cell retains any path that uses none of them, and adding rings cannot hurt. Use flip symmetry for increases. Make the same translation-equivariant choice of path at each seed, such as the canonical history at the leftmost maximizing endpoint. For fixed $i$, summing the probabilities over all seeds gives at most $C\log(2+t)$. By translation this sum is bounded by twice the expected number of rings on the chosen path from zero during the specified unit interval. The expected number of possible sites at the start of the interval is at most $C(1+t)$. Conditional on this set, the path bound over the next unit interval and a union bound give the claimed logarithmic estimate.

Consequently, by Cauchy–Schwarz over the seeds and the randomness, followed by (11),

$$
 \sum_i \|\partial_i A\|_1^2
 \le \frac{C\log(2+t)}{M}
      \sum_i\frac1M\sum_{x=0}^{M-1}\mathbb E(\partial_i X_x)^2
 \le Ct\frac{\log(2+t)}M,
 \qquad
 \sum_i\|\partial_i A\|_2^2\le Ct .
 \tag{12}
$$

For clarity, the following elementary Boolean estimate suffices. For a square-integrable function $Y$ of independent fair signs and integer $k\ge1$,

$$
 4\operatorname{Var}Y\le
 \frac1k\sum_i\|\partial_i Y\|_2^2+
 3^k \left(\sum_i\|\partial_i Y\|_1^2\right)^{1/2}
      \left(\sum_i\|\partial_i Y\|_2^2\right)^{1/2}.
 \tag{13}
$$

To prove it for finitely many signs, expand in the orthonormal basis of square-free monomials. Each squared coefficient of degree $d$ contributes $4d$ times its value to the sum of squared $L^2$ differences, giving the high-degree bound for $d>k$. For the low degrees use the projection $P_k$ onto degrees at most $k$. Every polynomial $Z$ of degree at most $k$ satisfies $\|Z\|_4\le 3^{k/2}\|Z\|_2$. Indeed write $Z=U+\sigma V$ in the last sign. By Cauchy–Schwarz the fourth moment is at most $(\|U\|_4^2+3\|V\|_4^2)^2$. Induct in the number of signs using degrees $k,k-1$ and the trivial constant case. Therefore

$$
 \|P_k B\|_2^2=\mathbb E[B P_k B]
 \le \|B\|_{4/3}3^{k/2}\|P_k B\|_2,
 \qquad \|B\|_{4/3}^2\le\|B\|_1\|B\|_2.
$$

Apply this to each difference $B=\partial_iY$, sum, and use Cauchy–Schwarz to obtain (13). For countably many signs pass through the conditional expectations on finite prefixes, which converge in $L^2$ and contract the norms of the corresponding bit differences.

Since $3^k\sqrt{\log(2+t)/M}=o(1/\log t)$ for $k=\lfloor\log(t)/20\rfloor$, equations (12)–(13) give $\operatorname{Var} A\le C t/\log t$ for large $t$.

It remains to compare the spatial average to one height. For $0\le x<M$, by joint reversal the pair $X_0,X_x$ has the law of the two flat heights $h_0(t),h_x(t)$. In the original forward dynamics $h_0(t+r)\ge h_x(t)$ whenever an ordered succession of rings at $x-1,x-2,\ldots,0$ occurs during the next $r$ units, for $x>0$. This event is independent of the past and has probability of failure at most $Ce^{-cr}$ for $r\ge2x$. Since $h_0$ is nondecreasing, taking $r=2M+C_0\log(2+t)$ with $C_0$ large gives

$$
 \mathbb E (X_x-X_0)_+\le m(t+r)-m(t)+O(1)
 \le C(r+\log(2+t)).
$$

The last estimate follows from the same seed decomposition as in §2, using (1) over duration $r$ and the expected $O(t+1)$ reachable sites at time $t$. The maximum has mean at most $vr+C(\sqrt{r\log(2+t)}+\log(2+t))$. Equal means give the same order bound on the absolute difference. Its fourth moment is $O(t^2)$ by (1). Interpolation yields

$$
 \mathbb E|X_x-X_0|^2
 \le(\mathbb E|X_x-X_0|)^{2/3}
    (\mathbb E|X_x-X_0|^4)^{1/3}
 \le C t^{5/6}
$$

uniformly over the averaging window. Jensen's inequality gives this bound also for $\mathbb E|A-X_0|^2$. The variance bound for $A$ now proves the theorem, with bounded times covered by (1).
