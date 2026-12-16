# Fixation scores

For a fixation whose intended location is among the offered positions, the
location contributes its softmax score. The observed dwell time contributes
the score of the latency law associated with that location, conditional on
the predictors of the trial. If the dwell time is missing, only the location
contributes to the likelihood. The same rule admits a stop action when it
is included among the offered locations.

```qvr
import chronometry as C
import chronometry.choice as Choice
import chronometry.events as E
import chronometry.laws as Latency
import observation as O
import std.data as D

export define fixation(
    module L : C.LatencyLaw, logits : D.List[Real], selected : Int, duration : C.Duration,
    parameters : L.Params,
) : D.Result[O.Problem, Real] !{} =
    let time_score <- E.score(L, parameters, duration)
    let choice_score <- Choice.choice(logits, selected)
    case (time_score, choice_score)
        (D.Ok(time), D.Ok(position)) =>
            return D.Ok(time + position)
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)

export define lognormal_fixation(
    logits : D.List[Real], selected : Int,
    duration : C.Duration, log_mean : Real, log_sd : Real,
) : D.Result[O.Problem, Real] !{} =
    fixation(Latency.LogNormalLaw, logits, selected, duration, {mu = log_mean, sigma = log_sd})
```

For equal logit positions, the location contributes $\log(1/2)$.
A missing duration adds zero. An exact duration of 1 under a unit
log-normal law additionally contributes $-\frac12\log(2\pi)$.

```qvr
define fixation_example() : Bool !{} =
    let offered = D.Cons(0.0, D.Cons(0.0, D.Nil))
    let missing <- lognormal_fixation(offered, 1, C.Missing, 0.0, 1.0)
    let exact <- lognormal_fixation(offered, 1, C.Time(1.0), 0.0, 1.0)
    case (missing, exact)
        (D.Ok(a), D.Ok(b)) =>
            return abs(a - log(0.5)) < 1e-12 && abs(b - a + 0.9189385332046727) < 1e-12
        _ =>
            return false

test "location and dwell time contribute separate factors" [numbers=float64] =
    expect fixation_example()
```
