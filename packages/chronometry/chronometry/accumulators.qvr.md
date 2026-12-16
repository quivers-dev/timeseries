# First passage in choice and latency models

The Wiener model uses a single diffusion between two boundaries.
A response records the boundary reached and the elapsed time, including
the nondecision delay. The registered Wiener law scores the two sides
on opposite signs of the time axis. `wiener_score` takes the boundary and
time separately and evaluates the corresponding joint density.

In a linear ballistic accumulator (LBA), each response has an independent
clock. The start location is uniform on $[0,A]$, the threshold is $b>0$
with $b\geq A$, and the rate is normal with mean $v$ and standard deviation
$s>0$. For a positive rate $d$, the decision time is $(b-K)/d$, with $K$
the sampled start. A nonpositive rate leaves the clock unfinished.
An exact finish has the winning clock's density times the other clocks'
survival probabilities. A deadline records that every clock remains
unfinished. The survival law includes the event of drawing nonpositive
rates for every clock. [Brown and Heathcote (2008), §3 and Appendix A](https://doi.org/10.1016/j.cogpsych.2007.12.002)

For decision time $t>0$, let $z_- = ((b-A)/t-v)/s$ and
$z_+ = (b/t-v)/s$. With $\phi$ the standard normal density and $\bar\Phi$
its survival function, the passage density and cumulative probability are

$$
\begin{aligned}
f(t) &= \frac{v[\bar\Phi(z_-)-\bar\Phi(z_+)]+s[\phi(z_-)-\phi(z_+)]}{A},\qquad
F(t) &= \frac{st}{A}\left[z_+\bar\Phi(z_+)-z_-\bar\Phi(z_-)
                           +\phi(z_-)-\phi(z_+)\right].
\end{aligned}
$$

For a fixed start ($A=0$) the cumulative probability is
$\bar\Phi((b/t-v)/s)$ and the density follows by the change of variable
$d=b/t$. The response probability at an infinite horizon is
$\bar\Phi(-v/s)$. A study that drops unfinished trials conditions on at
least one clock eventually crossing. For a narrow standardized start
interval the evaluator averages over the starts by three-point
Gauss–Legendre quadrature, since the two normal terms in the closed
form can round to the same value.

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

A threshold of one, a start range of one half, and a standard normal
scale with drift one yield passage density $0.9966326039016646$ at half a
second. The cumulative probability is $0.31562680981374647$. With
two identical independent clocks, either winning response at that time
has the same joint density, whereas a deadline has their product survival.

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
