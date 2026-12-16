# Series noise

A series model scores residuals $r_i=y_i-\mu_i$. We first define the vector score for fully observed Gaussian residuals, then extend it to account for missing samples by propagating the conditional mean and variance.

## Gaussian scores

For a stationary first-order autoregression with innovation variance $\sigma^2$ and $|\rho|<1$, an initial residual has variance $\sigma^2/(1-\rho^2)$, and each later residual is normal with mean $\rho r_{i-1}$ and variance $\sigma^2$. `gaussian_ar1_log_scores` restarts the stationary term wherever `first` is true.

```qvr
import observation as O
import std.data as D
import std.math as Math

define normal(value : Real, mean : Real, sd : Real) : Real !{} =
    let z = (value - mean) / sd
    return -0.9189385332046727 - log(sd) - 0.5 * z * z

define positive_sd(sd : Real) : Bool !{} =
    let valid <- Math.finite(sd)
    return valid && sd > 0.0

# Vector form for observed samples. The predecessor of a segment's first
# element can name that element itself. Supply a positive innovation scale
# and a coefficient strictly within (-1, 1).
export define gaussian_ar1_log_scores[n : Nat](
    response : Real[Fin n], mean : Real[Fin n],
    predecessor : Real[Fin n], first : Bool[Fin n], innovation_sd : Real, rho : Real,
) : Real[Fin n] !{} =
    let residual = response - mean
    let initial = sqrt(1.0 - rho * rho)
    let delta = residual - rho * residual[int(predecessor)]
    let innovation = select(first, initial * residual, delta)
    let z = innovation / innovation_sd
    return -0.9189385332046727 - log(innovation_sd) - 0.5 * z * z + select(first, log(initial), 0.0)
```

At a missing sample, the predictive state $(m,V)$ becomes $(\rho m,\sigma^2+\rho^2V)$ and contributes zero to the total. At an observed residual $r_i$, the model scores $\log\mathcal{N}(r_i;m,V)$ and advances the state to $(\rho r_i,\sigma^2)$.

```qvr
export record GaussianRow {mean : Real, value : D.Option[Real]}

# Regularly sampled residuals. Start each run separately. A missing row advances
# the process and integrates over that sample, retaining the later correlation.
export define gaussian_ar1(
    rows : D.List[GaussianRow], innovation_sd : Real, rho : Real,
) : D.Result[O.Problem, Real] !{} =
    let valid <- positive_sd(innovation_sd)
    if valid && abs(rho) < 1.0 then
        let innovation = innovation_sd * innovation_sd
        let stationary = innovation / (1.0 - rho * rho)
        let valid_variance <- positive_sd(stationary)
        if valid_variance && innovation > 0.0 then
            gaussian_steps(rows, innovation, rho, 0.0, stationary, 0.0)
        else
            return D.Err(O.InvalidParameters)
    else
        return D.Err(O.InvalidParameters)

define gaussian_steps(
    rows : D.List[GaussianRow], innovation : Real, rho : Real,
    predicted_residual : Real, variance : Real, total : Real,
) : D.Result[O.Problem, Real] !{} =
    case rows
        D.Nil =>
            return D.Ok(total)
        D.Cons(row, rest) =>
            case row.value
                D.None =>
                    gaussian_steps(rest, innovation, rho, rho * predicted_residual, innovation + rho * rho * variance, total)
                D.Some(value) =>
                    let valid_value <- Math.finite(value)
                    let valid_mean <- Math.finite(row.mean)
                    if valid_value && valid_mean then
                        let residual = value - row.mean
                        let density <- normal(residual, predicted_residual, sqrt(variance))
                        gaussian_steps(rest, innovation, rho, rho * residual, innovation, total + density)
                    else
                        return D.Err(O.InvalidObservation)

export define gaussian_iid(rows : D.List[GaussianRow], sd : Real) : D.Result[O.Problem, Real] !{} =
    gaussian_ar1(rows, sd, 0.0)
```

## The series noise interface

`SeriesNoise` separates the model's parameters from the observed residuals and the segment layout. `first[i]` starts a new stationary realization and `observed[i]` determines whether sample $i$ contributes a density. Callers use `valid` before scoring, and `Iid` can ignore segment starts because the residuals are independent.

```qvr
export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{}

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let present = select(observed, residual, 0.0)
        let z = present / p
        return sum(select(observed, -0.9189385332046727 - log(p) - 0.5 * z * z, 0.0))

record Ar1State {position : Int, mean : Real, variance : Real, score : Real}

define ar1_step(state : Ar1State, residual : Real, observed : Bool, first : Bool, innovation : Real, rho : Real, stationary : Real) : Ar1State !{} =
    let mean = select(first, 0.0, state.mean)
    let variance = select(first, stationary, state.variance)
    if observed then
        let term <- normal(residual, mean, sqrt(variance))
        return {position = state.position + 1, mean = rho * residual, variance = innovation, score = state.score + term}
    else
        return {position = state.position + 1, mean = rho * mean, variance = innovation + rho * rho * variance, score = state.score}

export module Ar1
    export family Parameters : Type = {innovation_sd : Real, rho : Real}

    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- positive_sd(p.innovation_sd)
        let variance = p.innovation_sd * p.innovation_sd
        let stationary <- positive_sd(variance / (1.0 - p.rho * p.rho))
        return scale_ok && variance > 0.0 && abs(p.rho) < 1.0 && stationary

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let innovation = p.innovation_sd * p.innovation_sd
        let stationary = innovation / (1.0 - p.rho * p.rho)
        let initial : Ar1State = {position = 0, mean = 0.0, variance = stationary, score = 0.0}
        let final <- fold(residual, initial, s -> r -> ar1_step(s, r, observed[s.position], first[s.position], innovation, p.rho, stationary))
        return final.score
```

## Tests

For $\rho=1/2$ and $\sigma=1$, residuals $2$ and $1/2$ separated by a missing row have conditional means $0$ and $1/2$, and variances $4/3$ and $5/4$. The score is the sum of the two corresponding log densities.

```qvr
define ar_mask() : Bool !{} =
    let first : GaussianRow = {mean = 0.0, value = D.Some(2.0)}
    let missing : GaussianRow = {mean = 0.0, value = D.None}
    let last : GaussianRow = {mean = 0.0, value = D.Some(0.5)}
    let values = D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil)))
    let result <- gaussian_ar1(values, 1.0, 0.5)
    let a <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let b <- normal(0.5, 0.5, sqrt(1.25))
    case result
        D.Ok(value) =>
            return abs(value - a - b) < 1e-12
        D.Err(_) =>
            return false

define vector_ar_example() : Bool !{} =
    let values <- gaussian_ar1_log_scores[3]([0.0, 1.0, 1.0], [0.0, 0.0, 0.0], [0.0, 0.0, 2.0], [true, false, true], 1.0, 0.5)
    return abs(values[0] + 1.062779569430563) < 1e-12 && abs(values[1] + 1.4189385332046727) < 1e-12 && abs(values[2] + 1.437779569430563) < 1e-12

test "vector AR scores reset their stationary term at each segment" [numbers=float64] =
    expect vector_ar_example()

test "a missing sample is marginalized during AR propagation" [numbers=float64] =
    expect ar_mask()


define independent_rows() : Bool !{} =
    let first : GaussianRow = {mean = 0.0, value = D.Some(1.0)}
    let missing : GaussianRow = {mean = 5.0, value = D.None}
    let last : GaussianRow = {mean = 1.0, value = D.Some(1.0)}
    let result <- gaussian_iid(D.Cons(first, D.Cons(missing, D.Cons(last, D.Nil))), 2.0)
    case result
        D.Ok(value) =>
            return abs(value + 3.349171427529236) < 1e-12
        D.Err(_) =>
            return false

test "independent residuals sum their normal scores and skip a missing sample" [numbers=float64] =
    expect independent_rows()

define score[n : Nat](module E : SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    E.log_density[n](p, residual, observed, first)

define noise_instances() : Bool !{} =
    let iid <- score[3](Iid, 2.0, [1.0, 5.0, 0.0], [true, false, true], [true, false, false])
    let p : Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let ar <- score[3](Ar1, p, [0.0, 1.0, 1.0], [true, true, true], [true, false, true])
    let masked <- score[3](Ar1, p, [2.0, 5.0, 0.5], [true, false, true], [true, false, false])
    let before <- normal(2.0, 0.0, sqrt(4.0 / 3.0))
    let after <- normal(0.5, 0.5, sqrt(1.25))
    return abs(iid + 3.349171427529236) < 1e-12 && abs(ar + 3.919497672065799) < 1e-12 && abs(masked - before - after) < 1e-12

test "the series noise interface preserves stationary starts and missing samples" [numbers=float64] =
    expect noise_instances()
```
