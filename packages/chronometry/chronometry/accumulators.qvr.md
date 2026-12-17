---
title: "Accumulator models of choice and latency"
description: "Scores a choice and its latency under the Wiener diffusion model or a race of linear ballistic accumulators."
---

Accumulator models explain a choice and its latency by one process: evidence
accumulates until it reaches a boundary, which determines the response, and the
time of arrival determines the latency. This module scores two such models. In
the diffusion model, one process moves between two boundaries. In the linear
ballistic accumulator, each response has its own process, and the first to reach
its threshold wins.

## Diffusion

In the model of [Ratcliff (1978)](https://doi.org/10.1037/0033-295X.85.2.59),
evidence starts between the boundaries $0$ and $a$ and follows

$$X_0 = w\,a, \qquad \mathrm{d}X_t = v\,\mathrm{d}t + \mathrm{d}B_t,$$

where $v$ is the drift, $0 < w < 1$ the relative starting point, or bias, and $B$
a standard Brownian motion. The decision time is the first $t$ at which $X_t$
reaches $0$ or $a$, and the observed latency adds a nondecision delay.
`wiener_score` returns the log joint density of the boundary and the latency.
The densities for the two boundaries each integrate to the probability of that
response, so that they sum to one over both. The variance of the increments is
fixed at one, which sets the scale of $a$ and $v$. Parameters estimated with
another convention, such as a standard deviation of $0.1$, must be rescaled.

## Linear ballistic accumulation

In the linear ballistic accumulator (LBA) of [Brown and Heathcote
(2008)](https://doi.org/10.1016/j.cogpsych.2007.12.002), an accumulator starts at
a point $k$ drawn uniformly from $[0, A]$ and rises at a constant rate $d$ drawn
from $\mathcal{N}(v, s^2)$, so that it reaches the threshold $b \geq A$ at time

$$T = \frac{b - k}{d} \quad\text{if } d > 0.$$

An accumulator whose rate is not positive never finishes. The noise thus lies
between trials and not within them.

For $t > 0$, let $z_- = ((b - A)/t - v)/s$ and $z_+ = (b/t - v)/s$. With $\phi$
the standard normal density and $\bar\Phi$ its survival function, the density
and cumulative probability of $T$ are (Brown & Heathcote, 2008, §3 and
Appendix A)

$$
\begin{aligned}
f(t) &= \frac{v[\bar\Phi(z_-)-\bar\Phi(z_+)]+s[\phi(z_-)-\phi(z_+)]}{A},\qquad
\\
F(t) &= \frac{st}{A}\left[z_+\bar\Phi(z_+)-z_-\bar\Phi(z_-)
                           +\phi(z_-)-\phi(z_+)\right].
\end{aligned}
$$

When $A = 0$, the starting point is fixed, and the cumulative probability is
$\bar\Phi((b/t - v)/s)$.

The responses form an [independent race](races.qvr.md). The joint density of a
response and its time is the density of the winner times the survival
probabilities $1 - F_j(t)$ of the others, and a deadline contributes the product
of all of the survival probabilities. As $t$ grows, $F(t)$ approaches
$\bar\Phi(-v/s) < 1$, the probability of a positive rate. With probability
$\prod_j \Phi(-v_j/s_j)$, then, no accumulator ever finishes. A study that
discards trials without a response should divide by the probability that at least
one does.

When $A/(st)$ is small, the differences in the formulas lose precision, since
they subtract nearly equal numbers. The implementation then averages the
fixed-start law over $k$ by three-point [Gauss–Legendre
quadrature](https://en.wikipedia.org/wiki/Gauss%E2%80%93Legendre_quadrature).

```qvr
import chronometry as C
import chronometry.races as R
import observation as O
import std.data as D
import std.math as M

export family Boundary : Type
    constructor Lower : Boundary
    constructor Upper : Boundary

export record Diffusion {boundary : Real, delay : Real, bias : Real, drift : Real}

export define wiener_score(p : Diffusion, side : Boundary, time : Real) : D.Result[O.Problem, Real] !{} =
    let boundary <- C.positive(p.boundary)
    let delay <- M.finite(p.delay)
    let drift <- M.finite(p.drift)
    if boundary && delay && drift && p.delay >= 0.0 && p.bias > 0.0 && p.bias < 1.0 then
        let elapsed <- M.finite(time)
        if elapsed && time > p.delay then
            let law = Wiener(boundary=p.boundary, ndt=p.delay, bias=p.bias, drift=p.drift)
            case side
                Lower =>
                    return D.Ok(weight_value(log_prob(law, -time)))
                Upper =>
                    return D.Ok(weight_value(log_prob(law, time)))
        else
            return D.Err(O.InvalidObservation)
    else
        return D.Err(O.InvalidParameters)

export record Ballistic {threshold : Real, start_range : Real, drift : Real, drift_sd : Real}
export record Passage {density : Real, cumulative : Real}

define ballistic_valid(p : Ballistic) : Bool !{} =
    let threshold <- C.positive(p.threshold)
    let spread <- C.positive(p.drift_sd)
    let drift <- M.finite(p.drift)
    return threshold && spread && drift && p.start_range >= 0.0 && p.start_range <= p.threshold

define normal_tail(z : Real) : Real !{} =
    return 0.5 * erfc(z * 0.7071067811865476)

define normal_density(z : Real) : Real !{} =
    return 0.3989422804014327 * exp(-0.5 * z * z)

define fixed_start(margin : Real, drift : Real, scale : Real, elapsed : Real) : Passage !{} =
    let rate = margin / elapsed
    let z = (rate - drift) / scale
    let cumulative <- normal_tail(z)
    let probability <- normal_density(z)
    if probability == 0.0 then
        return {density = 0.0, cumulative = cumulative}
    else
        return {density = probability * (rate / elapsed) / scale, cumulative = cumulative}

define narrow_start(p : Ballistic, elapsed : Real) : Passage !{} =
    let origin = p.threshold - p.start_range
    let left <- fixed_start(origin + 0.1127016653792583 * p.start_range, p.drift, p.drift_sd, elapsed)
    let middle <- fixed_start(origin + 0.5 * p.start_range, p.drift, p.drift_sd, elapsed)
    let right <- fixed_start(origin + 0.8872983346207417 * p.start_range, p.drift, p.drift_sd, elapsed)
    let weight = 5.0 / 18.0
    return {density = weight * (left.density + right.density) + (4.0 / 9.0) * middle.density, cumulative = weight * (left.cumulative + right.cumulative) + (4.0 / 9.0) * middle.cumulative}

define at_passage(p : Ballistic, elapsed : Real) : Passage !{} =
    if elapsed <= 0.0 then
        return {density = 0.0, cumulative = 0.0}
    else
        let finite <- M.finite(elapsed)
        if not finite then
            let eventual <- normal_tail(-p.drift / p.drift_sd)
            return {density = 0.0, cumulative = eventual}
        else
            let upper = (p.threshold / elapsed - p.drift) / p.drift_sd
            if p.start_range == 0.0 then
                fixed_start(p.threshold, p.drift, p.drift_sd, elapsed)
            else
                let lower = ((p.threshold - p.start_range) / elapsed - p.drift) / p.drift_sd
                let earlier <- normal_tail(lower)
                let later <- normal_tail(upper)
                if earlier == 0.0 || later == 1.0 then
                    return {density = 0.0, cumulative = later}
                else
                    let width = (p.start_range / elapsed) / p.drift_sd
                    if width < 1e-3 then
                        narrow_start(p, elapsed)
                    else
                        let lower_density <- normal_density(lower)
                        let upper_density <- normal_density(upper)
                        let delta = lower_density - upper_density
                        let diff = earlier - later
                        let cumulative = later + (delta - lower * diff) / width
                        let density = (p.drift * diff + p.drift_sd * delta) / p.start_range
                        return {density = max(0.0, density), cumulative = min(1.0, max(0.0, cumulative))}

export define ballistic_passage(p : Ballistic, elapsed : Real) : D.Result[O.Problem, Passage] !{} =
    let valid <- ballistic_valid(p)
    if not valid then
        return D.Err(O.InvalidParameters)
    else
        if elapsed >= 0.0 then
            let evaluated <- at_passage(p, elapsed)
            return D.Ok(evaluated)
        else
            return D.Err(O.InvalidObservation)

export define ballistic_score(clocks : D.List[Ballistic], delay : Real, seen : R.Record) : D.Result[O.Problem, Real] !{} =
    let valid_delay <- M.finite(delay)
    if valid_delay && delay >= 0.0 then
        case clocks
            D.Nil =>
                return D.Err(O.NoAlternatives)
            D.Cons(_, _) =>
                case seen
                    R.Finish(winner, time) =>
                        let valid <- C.positive(time)
                        if valid && winner >= 0 then
                            score_ballistic(clocks, time - delay, D.Some(winner), 0.0)
                        else
                            return D.Err(O.InvalidObservation)
                    R.Deadline(time) =>
                        let valid <- C.positive(time)
                        if valid then
                            score_ballistic(clocks, time - delay, D.None, 0.0)
                        else
                            return D.Err(O.InvalidObservation)
    else
        return D.Err(O.InvalidParameters)

define score_ballistic(
    clocks : D.List[Ballistic], elapsed : Real, winner : D.Option[Int], total : Real,
) : D.Result[O.Problem, Real] !{} =
    case (clocks, winner)
        (D.Nil, D.None) =>
            return D.Ok(total)
        (D.Nil, D.Some(_)) =>
            return D.Err(O.InvalidObservation)
        (D.Cons(clock, rest), _) =>
            let valid <- ballistic_valid(clock)
            if valid then
                let passage <- at_passage(clock, elapsed)
                case winner
                    D.None =>
                        score_ballistic(rest, elapsed, D.None, total + log1p(-passage.cumulative))
                    D.Some(index) =>
                        if index == 0 then
                            score_ballistic(rest, elapsed, D.None, total + log(passage.density))
                        else
                            score_ballistic(rest, elapsed, D.Some(index - 1), total + log1p(-passage.cumulative))
            else
                return D.Err(O.InvalidParameters)
```

## Examples

With $b = 1$, $A = 0.5$, $v = 1$, and $s = 1$, the density at $t = 0.5$ is
$0.99663$ and the cumulative probability is $0.31563$. In a race between two such
accumulators with a nondecision time of $0.25$, the joint density of either
response at $0.75$ is the first number times one minus the second, and the
probability that neither has finished by a deadline of $0.75$ is the square of one
minus the second. The remaining tests check that an unbiased diffusion without
drift reaches its two boundaries with equal density and that $F(t)$ approaches
$\bar\Phi(-1) \approx 0.8413$ at long times.

```qvr
define ballot_fixture() : Bool !{} =
    let clock : Ballistic = {threshold = 1.0, start_range = 0.5, drift = 1.0, drift_sd = 1.0}
    let clocks : D.List[Ballistic] = D.Cons(clock, D.Cons(clock, D.Nil))
    let passage <- ballistic_passage(clock, 0.5)
    let won <- ballistic_score(clocks, 0.25, R.Finish(1, 0.75))
    let deadline <- ballistic_score(clocks, 0.25, R.Deadline(0.75))
    case (passage, won, deadline)
        (D.Ok(value), D.Ok(log_winner), D.Ok(log_survival)) =>
            let survival = 1.0 - 0.31562680981374647
            let marginals = abs(value.density - 0.9966326039016646) < 1e-12 && abs(value.cumulative - 0.31562680981374647) < 1e-12
            let scores = abs(exp(log_winner) - 0.9966326039016646 * survival) < 1e-12 && abs(exp(log_survival) - survival * survival) < 1e-12
            return marginals && scores
        _ =>
            return false

define symmetric_wiener() : Bool !{} =
    let params : Diffusion = {boundary = 1.0, delay = 0.2, bias = 0.5, drift = 0.0}
    let left <- wiener_score(params, Lower, 0.6)
    let right <- wiener_score(params, Upper, 0.6)
    case (left, right)
        (D.Ok(a), D.Ok(b)) =>
            let finite <- M.finite(a)
            return finite && a == b
        _ =>
            return false

test "ballistic passage reproduces the independent marginal and race scores" [numbers=float64] =
    expect ballot_fixture()

test "centered zero-drift diffusion has equal density at either boundary" [numbers=float64] =
    expect symmetric_wiener()

define long_horizon() : Bool !{} =
    let clock : Ballistic = {threshold = 1.0, start_range = 0.5, drift = 1.0, drift_sd = 1.0}
    let forever <- M.inf()
    let late <- ballistic_passage(clock, 1e18)
    let eventual <- ballistic_passage(clock, forever)
    case (late, eventual)
        (D.Ok(a), D.Ok(b)) =>
            return abs(a.cumulative - b.cumulative) < 1e-12 && abs(a.cumulative - 0.8413447460685429) < 1e-12 && a.density > 0.0 && b.density == 0.0
        _ =>
            return false

test "a very long finite horizon approaches the probability of positive drift" [numbers=float64] =
    expect long_horizon()
```

## References

- Brown, S. D., & Heathcote, A. (2008). The simplest complete model of choice response time: Linear ballistic accumulation. *Cognitive Psychology*, 57(3), 153–178. [doi:10.1016/j.cogpsych.2007.12.002](https://doi.org/10.1016/j.cogpsych.2007.12.002)
- Ratcliff, R. (1978). A theory of memory retrieval. *Psychological Review*, 85(2), 59–108. [doi:10.1037/0033-295X.85.2.59](https://doi.org/10.1037/0033-295X.85.2.59)
