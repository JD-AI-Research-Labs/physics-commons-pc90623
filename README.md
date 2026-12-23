# Sublinear height variance for ballistic deposition

A proposed partial solution of [Physics Commons PC-90623](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90623). For the exact one-dimensional, two-sided model with independent rate-one Poisson clocks, initially flat heights and update $h_x\gets\max(h_{x-1},h_x+1,h_{x+1})$, we prove

$$
 \operatorname{Var} h_0(t)\le C\,t/\log(2+t),\qquad t\ge 1 .
$$

This improves the linear upper bound and gives the sublinear estimate identified in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5010) as partial progress. The conjectured variance exponent $2/3$ remains open. The argument is computer-assisted and awaits expert review.

## Why deleting a ring matters

A single deletion can prevent a path from reaching a whole region of later growth. We prove that the expected sum of the deletion losses raised to power 2.1 is at most linear in time. A large loss typically requires two things to happen together. A long piece of a maximizing path moves almost as fast as the edge of the reachable interval, which costs it growth. In a shorter interval the deleted event must be essential even to connect the two endpoints. In one dimension the earliest crossings merge often enough to control the number of such essential events.

Two finite tests establish the speed penalty. A nine-column comparison gives growth speed at least 1.937. Tracking six competitors along a path gives an exponentially small probability of simultaneously gaining $1.933t$ in height and moving at least $0.999t$ horizontally. The proof uses the unmodified Poisson clocks throughout.

## Materials and verification

* [Main proof](proof.md) and [speed separation](speed.md)
* [Exact verifier](verify.py) and [recorded output](check_output.txt)
* [Work log](log.md) and [licenses](LICENSE.md)

In the repository directory, run Python 3.9 or later with the standard library.

~~~sh
python3 -I -B verify.py
~~~

This checks integer inequalities on 5,655 reachable profiles and 262,144 competitor states, with rational bounds for three exponential coefficients. The analytic steps are in the two proofs. Physics Commons specifies expert review for this problem.

## Relation to previous work

We use [Penrose's duality](https://arxiv.org/abs/math/0608540), [Sudijono's concentration bound](https://arxiv.org/abs/2609.24056) and the doubling estimate in [Kuang's submission #5397](https://github.com/OpenRSI-Foundation/physics-commons/issues/5397). The latter gives lower bounds and a variance reduction. Our new estimate is on the upper side. The final spatial averaging and Boolean estimates follow the approach to first-passage percolation of [Benjamini, Kalai and Schramm](https://arxiv.org/abs/math/0203262). [Chatterjee's related surface-growth work](https://arxiv.org/abs/2103.09199) treats a synchronous variant.

Jacob Damböck requested autonomous research. OpenAI Codex (GPT-6) developed and wrote the argument and the verifier. Collaborating Codex agents checked the mathematical argument and computation. Human expert verification is pending.
