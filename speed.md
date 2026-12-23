# A speed penalty for nearly horizontal paths

This note proves the velocity separation used in [the variance argument](proof.md). The estimates use the unmodified Poisson clocks of the question. The finite inequalities are checked by [verify.py](verify.py) with [recorded output](check_output.txt).

## Paths

Start a path at one site of $\mathbb Z$. At every ring of its current site it can stay for one reward or step left or right for zero reward. No other changes are made. Ignoring a ring and staying for zero reward is harmless for lower comparisons, since earning the reward only helps. Let $F_t(z)$ be the maximum reward at site $z$ starting from zero, with value $-\infty$ when unreachable. At a ring at $x$ with old score $a=F_{t-}(x)$ the rule is

$$
F_t(x)=a+1,\qquad
F_t(x\pm 1)=\max(F_{t-}(x\pm1),a).
$$

Write $H_t=\max_z F_t(z)$. A prescribed sequence of $k$ choices has independent rate-one exponential waiting times by the fresh increments at each ring. A union bound over $3^k$ choices gives probability at most $(3et/k)^k$ of any path using at least $k$ rings by time $t$. This justifies the construction and gives a linear bound on $\mathbb E H_t$ for $t\ge1$. Continuing at a maximizing endpoint shows superadditivity, so $v=\lim_{t\to\infty}\mathbb E H_t/t=\sup_{t>0}\mathbb E H_t/t$ exists. For real times the supremum also follows directly by tiling a long time by copies of a fixed duration and using nonnegativity.

**Speed lemma.** We have $v\ge1.937$. For numerical constants $c,C>0$,

$$
 \Pr\big(\exists z:\ |z|\ge0.999t,\ F_t(z)\ge1.933t\big)
 \le C e^{-ct}.
 \tag{S}
$$

## Lower bound on unrestricted growth

Retain a window of nine consecutive columns, initially centred at zero with only zero active. Run the stated updates and keep the following restrictions.

* Rings outside the window or on inactive columns are ignored. At an active end of the window, the update sends the old score to the neighbouring column outside. Shift the window one step toward that new column if its score exceeds the opposite end's updated score. Discard all outside columns in either case.
* Deactivate all scores strictly more than three below the current maximum.

This gives a pathwise lower bound by monotonicity, also when a column is discarded and later readmitted. The maximum increases by one exactly when a current maximizing site rings. Subtract the maximum, encode inactive columns by $-4$, and identify mirror images. The resulting finite process has nine rate-one transition attempts, including possible identities. Reflection preserves the list of transitions up to permutation and the number $c(w)$ of maximizing columns.

The verifier generates all reachable normalized profiles from the initial profile. For every generated profile $w$ with successors $w_i$ it checks an integer potential $u$ satisfying

$$
 10^8 c(w)+\sum_{i=1}^{9}(u(w_i)-u(w))>1.937\cdot 10^8.
$$

To produce $u$ start at zero and repeat 120 times, simultaneously replacing each entry by the floor of $(10^8 c(w)+\sum_i u(w_i))/9$. The displayed inequality itself is checked afterwards. There are 5,655 states. The generator of the retained maximum plus $10^{-8}u$ is therefore at least 1.937. Integration and boundedness of the correction prove the lower bound on $v$.

## Upper bound for rapid horizontal spread

We retain a superset of the paths needed to realize the optimal score at every endpoint. A *canonical* maximizing history can be defined at every reachable column, starting with the sole initial path. On a ring its own column uses the old history extended by a stay. At either neighbour keep the old history on an equal score and use the incoming history only on strict improvement. Thus every prefix of a retained canonical history was canonical at its current column at the corresponding time.

For each candidate path individually keep six competitor scores relative to its own current score at offsets $-3,-2,-1,1,2,3$. Values $-3,\ldots,3$ represent lower bounds on these relative scores, and the extra symbol $-4$ means no information. It is treated as $-\infty$. Start with no information. When reducing a score below $-3$ forget it, and cap scores above 3 at 3. Capping or forgetting preserves the lower bounds. The central column has the candidate itself at relative score zero.

Here are all transitions on the seven clocks around the candidate.

1. On a noncentral ring, update the competitor scores by the path rule, truncating as above. If a positive score is transmitted into the centre, kill the candidate. At the centre an equal incoming score leaves the old history intact.
2. On the central ring, branch into the three choices. Reject either horizontal child if its destination had a recorded score at least zero before the ring. The pre-existing history there wins a tie. For the other children set the centre score to 1 and raise its two neighbours to at least 0 in the old frame. For a stay subtract 1 throughout to change the reference score. For a horizontal move recenter the seven columns, forgetting the newly exposed outermost column. In all cases retain only the six offsets.

At any instant each finite competitor value plus the path's score is bounded above by the true optimal score at that site. This follows by induction from the same max update, with exterior arrivals omitted. In particular every rejection is sound for the canonical histories. For example, when a horizontal child is rejected on a tie, its own score is at most the pre-existing maximum at the destination. A path killed at the centre by strict improvement also cannot represent the canonical history there. Noncentral clocks outside the tracked interval can only improve actual competitor scores. It follows that every final canonical history survives the pruning along its prefixes, even though many other histories can also survive.

Put $\alpha=0.36$, $\beta=0.41$ and $\gamma=\alpha+1.93\beta=1.1513$. Give each living candidate with location $z$, reward $k$ and competitor state $w$ weight

$$
 e^{\alpha z+\beta k} u(w).
$$

Here $u$ is a strictly positive integer vector on the $8^6$ states and a killed branch has weight zero. Let $w_-,w_0,w_+$ denote the central children and $w_j$ the six noncentral successors. The verifier checks

$$
69768\,u(w_-)+150682\,u(w_0)+143334\,u(w_+)
  +100000\sum_j u(w_j)<815130\,u(w).
$$

After division by $100000$ the three multipliers dominate $e^{-\alpha},e^\beta,e^\alpha$, respectively, by the degree-12 Taylor sum with a geometric remainder bound. The right multiplier becomes $7+\gamma$. To construct the integer vector start at $10^9$ and iterate 70 times, taking the floor of the left side divided by $815130$. The final strict checks are separate from this iteration.

Thus the infinitesimal drift of the total weight is bounded above by $\gamma$ times the total weight. Although candidates share clocks, the drift of their sum is additive. Equivalently one can sum the conditional expected changes for the finitely many active branches at each event. Stopping when any path reaches a prescribed number of choices makes branch count, location, reward and relevant clock set bounded. The stopped discounted weight is a nonnegative supermartingale, with discount also stopped. Removing this stopping by Fatou's lemma and the path bound above gives expected total weight at most $C e^{\gamma t}$.

On the right-going event of (S), a canonical history contributes at least $(\min u)\exp[(0.999\alpha+1.933\beta)t]$. The coefficient in this exponent exceeds $\gamma$ by $0.00087$. Markov's inequality and reflection prove (S).
