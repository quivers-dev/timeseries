---
title: "Regression on recorded volumes"
description: "Regression means and masked likelihoods for recorded volumes, with conditional prediction under noise models that provide it."
---

A regression on fMRI data is judged by how well a predicted time course accounts for the volumes that were recorded and for volumes that were held out. In the general linear model for fMRI, the signal at a voxel is a weighted sum of predicted responses plus noise that is correlated over time. This module computes regression means and scores recorded volumes under a [series noise model](../../../observation/src/observation/series.qvr.md).

## Means

Let $X$ be a design with a row for each volume $t$ and a column for each condition $i$. `linear` gives the mean

$$\mu_t = \sum_i X_{ti}\, \beta_i.$$

When each condition is convolved with several basis functions, the design has a third axis $j$. A separate coefficient for every pair $(i, j)$ allows the shape of the response to differ between conditions. `separable` instead assumes one shape, with a different amplitude for each condition,

$$\mu_t = \sum_{i,j} X_{tij}\, \beta_i\, a_j.$$

Multiplying $\beta$ by a constant and dividing $a$ by it leaves $\mu$ unchanged, so a model must fix the scale of one of them.

A multi-echo acquisition measures each volume at several echo times. `echoes` gives each echo $e$ a gain and an offset on a shared signal, $\mu_{te} = g_e s_t + b_e$. The noise in different echoes is usually correlated, which the likelihood below, for a single series, does not represent.

The three functions are total, and the type checker establishes that the design, the coefficients, and the basis agree in their dimensions.

```qvr
import observation as O
import observation.series as S
import std.data as D
import std.math as Math
import std.weights as weights

export define linear[n : Nat, k : Nat](
    design : Real[Fin n, Fin k], coefficients : Real[Fin k],
) : Real[Fin n] !{} =
    return matmul(design, coefficients)

export define separable[n : Nat, k : Nat, b : Nat](
    design : Real[Fin n, Fin k, Fin b], coefficients : Real[Fin k], basis : Real[Fin b],
) : Real[Fin n] !{} =
    let effects = matmul(design, basis)
    linear[n, k](effects, coefficients)

export define echoes[n : Nat, e : Nat](
    signal : Real[Fin n], gain : Real[Fin e], offset : Real[Fin e],
) : Real[Fin n, Fin e] !{} =
    return for t : Fin n, j : Fin e. gain[j] * signal[t] + offset[j]
```

## Scoring recorded and held-out volumes

`Series(Noise)` combines a mean with a noise model that has the [`SeriesNoise`](../../../observation/src/observation/series/interface.qvr.md) interface. Its program `response_law` states the model: the response is the mean plus noise, and the program observes the residuals under the law of the noise model. `observed` marks the volumes that are scored, and `first` marks the volumes that begin a run, where the noise starts anew. Residuals at unmarked volumes are set to zero before the noise model receives them, and so a missing value there does not affect the score.

`log_density` checks the noise parameters and the residuals at the marked volumes. It then runs `response_law` under the `weigh` handler of `std.weights` and returns the log weight that the handler accumulates.

Held-out volumes can be scored conditional on measurements at nearby volumes, which are informative when the noise is correlated. Let $C$ be the conditioning set and $H$ the held-out set. `ConditionalSeries` takes a module with the `GaussianSeriesNoise` interface, which adds one-step predictions to `SeriesNoise`, and its `held_out_score` returns $\log p(y_H \mid y_C, \mu)/|H|$. It computes this score with `conditional_log_density` of that interface, as the difference of two masked log densities,

$$
\frac{\log p(y_{C\cup H}\mid\mu)-\log p(y_C\mid\mu)}{|H|}.
$$

The difference is the conditional score when the masked likelihoods are marginals of one joint law, which [`observation.series.interface`](../../../observation/src/observation/series/interface.qvr.md) states as a condition on every `GaussianSeriesNoise`. With $C$ empty, the held-out volumes are scored jointly from the mean alone. For a prediction of future volumes, choose $C$ to precede $H$.

Both functions return a `Result`. The error is `InvalidParameters` when the noise parameters are not valid, and `InvalidObservation` when a residual at a marked volume is not finite. `held_out_score` also returns `InvalidObservation` when $H$ is empty, when $C$ and $H$ share a volume, or when the score is not a number.

```qvr
define observed_residuals[n : Nat](residual : Real[Fin n], observed : Bool[Fin n]) : D.Result[O.Problem, Real[Fin n]] !{} =
    let present = select(observed, residual, 0.0)
    let bound <- Math.inf()
    let invalid = sum over i : Fin n. select(abs(present[i]) < bound, 0.0, 1.0)
    if invalid == 0.0 then
        return D.Ok(present)
    else
        return D.Err(O.InvalidObservation)

export module Series(Noise : S.SeriesNoise)
    # The response is the mean plus noise of the series law: the program
    # observes the residuals around the mean under the noise model's program.
    export program response_law[Row : Nat](p : Noise.Parameters, response : Real[Fin Row], mean : Real[Fin Row], observed : Bool[Fin Row], first : Bool[Fin Row]) : Row -> Real 1
        let residual = select(observed, response - mean, 0.0)
        let noise <- Noise.law(p, residual, observed, first)
        return response

    define weighed[n : Nat](p : Noise.Parameters, response : Real[Fin n], mean : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] * LogWeight !{} =
        handle score with weights.weigh in
            response_law[n](p, response, mean, observed, first)

    export define log_density[n : Nat](
        p : Noise.Parameters, response : Real[Fin n], mean : Real[Fin n],
        observed : Bool[Fin n], first : Bool[Fin n],
    ) : D.Result[O.Problem, Real] !{} =
        let valid <- Noise.valid(p)
        if valid then
            let residual <- observed_residuals[n](response - mean, observed)
            case residual
                D.Ok(_) =>
                    let run <- weighed[n](p, response, mean, observed, first)
                    return D.Ok(weight_value(run[1]))
                D.Err(problem) =>
                    return D.Err(problem)
        else
            return D.Err(O.InvalidParameters)

export module ConditionalSeries(Noise : S.GaussianSeriesNoise)
    export define held_out_score[n : Nat](
        p : Noise.Parameters, response : Real[Fin n], mean : Real[Fin n],
        conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n],
    ) : D.Result[O.Problem, Real] !{} =
        let count = sum(select(held_out, 1.0, 0.0))
        let overlap = sum over i : Fin n. select(conditioning[i] && held_out[i], 1.0, 0.0)
        let valid <- Noise.valid(p)
        if not valid then
            return D.Err(O.InvalidParameters)
        else
            if count == 0.0 || overlap > 0.0 then
                return D.Err(O.InvalidObservation)
            else
                let together = for i : Fin n. conditioning[i] || held_out[i]
                let residual <- observed_residuals[n](response - mean, together)
                case residual
                    D.Ok(present) =>
                        let conditional <- S.conditional_log_density[n](Noise, p, present, conditioning, held_out, first)
                        case conditional
                            D.Ok(joint) =>
                                let score = joint / count
                                if score == score then
                                    return D.Ok(score)
                                else
                                    return D.Err(O.InvalidObservation)
                            D.Err(problem) =>
                                return D.Err(problem)
                    D.Err(problem) =>
                        return D.Err(problem)
```

## Examples

The first test applies the three mean functions to a small design. With a single basis function of weight one, `separable` agrees with `linear`. With the basis weights $(1/2, 2)$, the two conditions of the first volume have effects $1/2 + 4 = 9/2$ and $2$, and those of the second $3/2$ and $5/2$, and so the coefficients $(2, 3)$ give the means $15$ and $21/2$. The second echo, with gain 2 and offset 1, maps the means $(2, 3)$ to $(5, 7)$.

In the second test, the noise is first-order autoregressive (AR(1)) with coefficient $1/2$ and unit innovation variance, and the middle of three volumes is neither used nor scored. Given a first residual of $2$, the third has mean $2/4 = 1/2$ and variance $1 + 1/4$, and the test compares the conditional score of a third residual of $1$ with the normal log density at those values. Under independent noise with unit variance, the same volume is scored from the mean alone. The test also checks that identical conditioning and held-out sets are rejected, and that two volumes held out under independent noise score the mean of their two normal log densities.

The third test places Student noise with one degree of freedom over an AR(1) model with coefficient $0.8$ and scores only the second of two volumes, with a residual of zero. The stationary scale is $1/\sqrt{1 - 0.64} = 5/3$, so the density is that of a Cauchy distribution at its center, $3/(5\pi)$. All comparisons are to within $10^{-12}$.

```qvr
module Independent = ConditionalSeries(S.Iid)
module Correlated = ConditionalSeries(S.Ar1)
module StudentAr = S.Student(S.Ar1)
module StudentRegression = Series(StudentAr)

define mean_example() : Bool !{} =
    let design : Real[Fin 2, Fin 2] = [[1.0, 0.0], [0.0, 1.0]]
    let separated : Real[Fin 2, Fin 2, Fin 1] = [[[1.0], [0.0]], [[0.0], [1.0]]]
    let fitted <- linear[2, 2](design, [2.0, 3.0])
    let constrained <- separable[2, 2, 1](separated, [2.0, 3.0], [1.0])
    let shaped : Real[Fin 2, Fin 2, Fin 2] = [[[1.0, 2.0], [0.0, 1.0]], [[3.0, 0.0], [1.0, 1.0]]]
    let weighted <- separable[2, 2, 2](shaped, [2.0, 3.0], [0.5, 2.0])
    let recorded <- echoes[2, 2](fitted, [1.0, 2.0], [0.0, 1.0])
    let second : Real[Fin 2] = [recorded[0, 1], recorded[1, 1]]
    return sum(abs(fitted - constrained)) < 1e-12 && sum(abs(weighted - [15.0, 10.5])) < 1e-12 && sum(abs(second - [5.0, 7.0])) < 1e-12

define conditional_example() : Bool !{} =
    let p : S.Ar1.Parameters = {innovation_sd = 1.0, rho = 0.5}
    let y : Real[Fin 3] = [2.0, 0.0, 1.0]
    let mean : Real[Fin 3] = [0.0, 0.0, 0.0]
    let first : Bool[Fin 3] = [true, false, false]
    let training : Bool[Fin 3] = [true, false, false]
    let test_set : Bool[Fin 3] = [false, false, true]
    let conditional <- Correlated.held_out_score[3](p, y, mean, training, test_set, first)
    let independent <- Independent.held_out_score[3](1.0, y, mean, training, test_set, first)
    let overlap <- Correlated.held_out_score[3](p, y, mean, training, training, first)
    let both_later : Bool[Fin 3] = [false, true, true]
    let averaged <- Independent.held_out_score[3](1.0, y, mean, training, both_later, first)
    let expected = -0.9189385332046727 - 0.5 * (log(1.25) + 0.25 / 1.25)
    case (conditional, independent, overlap, averaged)
        (D.Ok(a), D.Ok(b), D.Err(O.InvalidObservation), D.Ok(c)) =>
            return abs(a - expected) < 1e-12 && abs(b + 1.4189385332046727) < 1e-12 && abs(c + 1.1689385332046727) < 1e-12
        _ =>
            return false

test "a single unit basis weight reduces the separable mean to the linear mean, and echoes apply gain and offset" [numbers=float64] =
    expect mean_example()

test "the conditional volume score accounts for an unrecorded intermediate volume" [numbers=float64] =
    expect conditional_example()

define student_mask() : Bool !{} =
    let p : StudentAr.Parameters = {base = {innovation_sd = 1.0, rho = 0.8}, df = 1.0}
    let score <- StudentRegression.log_density[2](p, [2.0, 0.0], [0.0, 0.0], [false, true], [true, false])
    case score
        D.Ok(value) =>
            return abs(exp(value) - 3.0 / (5.0 * 3.141592653589793)) < 1e-12
        D.Err(_) =>
            return false

test "Student regression retains its likelihood for a fixed observation mask" [numbers=float64] =
    expect student_mask()
```

## The regression as a program

With independent Gaussian noise of standard deviation $\sigma$, the model that `response_law` of `Series(S.Iid)` states is the plate $y_t \sim \mathcal{N}(\mu_t, \sigma^2)$ over the recorded volumes, with $\mu = X\beta$. The property below checks, on 30 cases with generated responses, designs and coefficients, that the score `Series(S.Iid).log_density` returns for the mean that `linear` gives is the sum of the normal log densities of the recorded volumes. The property writes the sum out and does not run the program to obtain it, and it requires the two to agree to within $10^{-10}$ relative to the size of the sum.

```qvr
module IndependentRegression = Series(S.Iid)

# The program's weight under independent noise against the sum of the normal
# log densities of the recorded volumes.
define regression_agrees(response : Real[Fin 4], design : Real[Fin 4, Fin 2], coefficients : Real[Fin 2], observed : Bool[Fin 4], sd : Real) : Bool !{} =
    let first = [true, false, false, false]
    let mean <- linear[4, 2](design, coefficients)
    let series <- IndependentRegression.log_density[4](sd, response, mean, observed, first)
    let z = (response - mean) / sd
    let independent = sum(select(observed, -0.9189385332046727 - log(sd) - 0.5 * z * z, 0.0))
    case series
        D.Ok(value) =>
            return abs(value - independent) <= 1e-10 * (1.0 + abs(independent))
        D.Err(_) =>
            return false

property "the regression program under independent noise has the plate score" [numbers=float64, cases=30, seed=53] forall (response : Real[Fin 4], design : Real[Fin 4, Fin 2], coefficients : Real[Fin 2], observed : Bool[Fin 4] in [[true, true, true, true], [true, false, true, false]], sd : Real in [1/2, 1, 3]) =
    expect regression_agrees(response, design, coefficients, observed, sd)
```
