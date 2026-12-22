---
title: "The series noise interface"
description: "Signatures for masked, conditional, and innovation scoring of residual series, the positive scale check, and the independent Gaussian model."
---

A regression on a recorded series can be fit under several models of its residual noise, among them independent Gaussian samples, an autoregression and a Student law on the prediction errors. A model that names one of them must be rewritten to try another. This module states what the noise models have in common as three signatures, so that a regression can take the noise model as a module argument. A `SeriesNoise` module has a type of parameters, a check that the parameters are valid, and a log density for residuals given two masks. The mask `observed[i]` says whether sample $i$ was recorded, and `first[i]` says whether it starts a segment. `log_density` returns a real and performs no check of its own, so a caller should confirm `valid` before computing a density.

A density for each mask could describe an unrelated law for each pattern of missing values. Conditional prediction requires a stronger contract. `ConditionalSeriesNoise` extends `SeriesNoise` with the joint conditional log density of the held-out residuals given the conditioning residuals, for disjoint masks and valid parameters. If the masked densities are marginals of one joint law, then the log density under the union of the two masks minus the log density under the conditioning mask is that conditional score. `conditional_from_marginals` computes this difference for models with the property, and it is the caller of that function who asserts the property.

`Iid` takes the standard deviation as its parameter and ignores `first`, and its conditional density is the density of the held-out samples alone. `Ar1`, which [`observation.series`](../series.qvr.md#the-series-noise-interface) defines, takes `innovation_sd` and `rho` and scores through the fold of that module. Both also implement `Innovations`, as do the companion filters of [`observation.series.arma`](arma.qvr.md). This interface passes each prediction error $r_i - m_i$ and its standard deviation $\sqrt{V_i}$ to a density that the caller provides. The Student model uses this operation to replace the Gaussian innovations.

```qvr
import std.math as Math
import std.weights as weights

export define positive_sd(sd : Real) : Bool !{} =
    let valid <- Math.finite(sd)
    return valid && sd > 0.0

# The law of a residual series, stated as the run of a program that scores the
# residuals at the recorded samples, starting afresh at each segment start.
export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score}

# A Gaussian series law with its one-step predictions: column 0 is the mean and
# column 1 the standard deviation of each sample given the recorded samples
# before it in its segment. A Gaussian law is the product of these predictive
# densities, and its masked densities are marginals of one joint law.
export signature GaussianSeriesNoise
    include SeriesNoise
    define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{}

define weighed[n : Nat](module E : SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] * LogWeight !{} =
    handle score with weights.weigh in
        E.law[n](p, residual, observed, first)

# The log density of the recorded residuals: the weight of the law's program.
export define log_density[n : Nat](module E : SeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    let run <- weighed[n](E, p, residual, observed, first)
    return weight_value(run[1])

# The joint log density of the held-out residuals given the conditioning
# ones: the difference of two masked densities of one joint law.
export define conditional_log_density[n : Nat](module E : GaussianSeriesNoise, p : E.Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
    let together = for i : Fin n. conditioning[i] || held_out[i]
    let joint <- log_density[n](E, p, select(together, residual, 0.0), together, first)
    let given <- log_density[n](E, p, select(conditioning, residual, 0.0), conditioning, first)
    return joint - given

# The one-step predictions of a Gaussian state space series whose first state
# coordinate is the noise: position t moves the state by transitions[t] and
# adds noise of covariance noises[t], and the residual is that coordinate plus
# measurement noise of variance `measurement`. A restart is a position whose
# transition is zero and whose noise is the stationary covariance.
export define kalman_predictions[p : Nat, n : Nat](transitions : Real[Fin n, Fin p, Fin p], noises : Real[Fin n, Fin p, Fin p], measurement : Real, residual : Real[Fin n], observed : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
    let start = {covariance = for i : Fin p. for j : Fin p. 0.0, mean = for i : Fin p. 0.0, position = 0, predicted_mean = 0.0, predicted_variance = 0.0}
    let steps <- scan(residual, start, s -> r -> advance(s, r))
    return for i : Fin n, j : Fin 2. select(j == 0, steps[i].predicted_mean, sqrt(steps[i].predicted_variance))
where
    define advance(s : {covariance : Real[Fin p, Fin p], mean : Real[Fin p], position : Int, predicted_mean : Real, predicted_variance : Real}, r : Real) : {covariance : Real[Fin p, Fin p], mean : Real[Fin p], position : Int, predicted_mean : Real, predicted_variance : Real} !{} =
        let zero = for i : Fin p. 0.0
        let loading = for i : Fin 1. for j : Fin p. select(j == 0, 1.0, 0.0)
        let predicted = kalman_predict(s.mean, s.covariance, transitions[s.position], zero, noises[s.position])
        let weight = select(observed[s.position], 1.0, 0.0)
        let updated = kalman_update(predicted.mean, predicted.covariance, [r], loading, [0.0], [[measurement]], weight)
        return {covariance = updated.covariance, mean = updated.mean, position = s.position + 1, predicted_mean = predicted.mean[0], predicted_variance = predicted.covariance[0, 0] + measurement}

program iid_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], sd : Real) : Row -> Row
    observe residual : Row <- Normal(loc=0.0, scale=sd) [weights=weight]
    return residual

export iid_law

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        iid_law[n](select(observed, residual, 0.0), select(observed, 1.0, 0.0), p)

    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        return for i : Fin n, j : Fin 2. select(j == 0, 0.0, p)
```
