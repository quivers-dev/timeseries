---
title: "The series noise interface"
description: "Signatures for masked, conditional, and innovation scoring of residual series, the positive scale check, and the independent Gaussian model."
---

A regression on a recorded series can be fit under several models of its residual noise, among them independent Gaussian samples, an autoregression and a Student law on the prediction errors. A model that names one of them must be rewritten to try another. This module states what the noise models have in common as three signatures, so that a regression can take the noise model as a module argument. A `SeriesNoise` module has a type of parameters, a check that the parameters are valid, and a log density for residuals given two masks. The mask `observed[i]` says whether sample $i$ was recorded, and `first[i]` says whether it starts a segment. Each law scores $-\infty$ at parameters that `valid` refuses, so `log_density` is $-\infty$ there and a law never runs its model on parameters it does not define; `refused_law` is that program. A caller that needs to tell an impossible value from invalid parameters checks `valid` first.

A density for each mask could describe an unrelated law for each pattern of missing values. Conditional prediction requires a stronger contract. `GaussianSeriesNoise` extends `SeriesNoise` with the one-step predictions of a Gaussian law, and `conditional_log_density` gives the joint conditional log density of the held-out residuals given the conditioning residuals, for disjoint masks and valid parameters. If the masked densities are marginals of one joint law, then the log density under the union of the two masks minus the log density under the conditioning mask is that conditional score. For a `GaussianSeriesNoise` the law is checkable: `marginal_consistent` builds the joint covariance from the predictions under the full mask, which are linear in the residuals, and requires the masked log density to equal the log density of its Gaussian marginal on the masked samples. The modules that implement the signature run it as a property.

`Iid` takes the standard deviation as its parameter and ignores `first`, and its conditional density is the density of the held-out samples alone. `Ar1`, which [`observation.series`](../series.qvr.md#the-series-noise-interface) defines, takes `innovation_sd` and `rho` and scores through the fold of that module. Both also implement `Innovations`, as do the companion filters of [`observation.series.arma`](arma.qvr.md). This interface passes each prediction error $r_i - m_i$ and its standard deviation $\sqrt{V_i}$ to a density that the caller provides. The Student model uses this operation to replace the Gaussian innovations.

```qvr
import std.math as Math
import std.statespace as SS
import std.weights as weights

export define positive_sd(sd : Real) : Bool !{} =
    let valid <- Math.finite(sd)
    return valid && sd > 0.0

# The law of parameters that `valid` refuses: a weight of negative infinity.
export program refused_law[Row : Nat](residual : Real[Fin Row]) : Row -> Row
    let infinity <- Math.inf()
    score refused = 0.0 - infinity
    return residual

export refused_law

# The law of a residual series, stated as the run of a program that scores the
# residuals at the recorded samples, starting afresh at each segment start. At
# parameters that `valid` refuses the law is `refused_law`.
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
    let valid <- E.valid(p)
    let joint <- log_density[n](E, p, select(together, residual, 0.0), together, first)
    let given <- log_density[n](E, p, select(conditioning, residual, 0.0), conditioning, first)
    return select(valid, joint - given, joint)

# The Kalman filter of a linear Gaussian state space model whose matrices
# change with the position: the arguments and the start are those of
# std.statespace.log_likelihood_varying. Entry t holds the prediction of the
# state before observation t, the filtered state after it, and the log
# evidence of that observation, so the log evidences sum to the log
# likelihood of the library.
export define kalman_filter_varying[n : Nat, k : Nat, m : Nat](transitions : Real[Fin m, Fin n, Fin n], offsets : Real[Fin m, Fin n], noises : Real[Fin m, Fin n, Fin n], loadings : Real[Fin m, Fin k, Fin n], observation_offsets : Real[Fin m, Fin k], observation_noises : Real[Fin m, Fin k, Fin k], mean : Real[Fin n], covariance : Real[Fin n, Fin n], ys : Real[Fin m, Fin k], observed : Real[Fin m]) : ({covariance : Real[Fin n, Fin n], log_evidence : Real, mean : Real[Fin n], predicted_covariance : Real[Fin n, Fin n], predicted_mean : Real[Fin n]})[Fin m] !{} =
    let positions = for t : Fin m. t
    let start = {covariance = covariance, log_evidence = 0.0, mean = mean, predicted_covariance = covariance, predicted_mean = mean}
    scan(positions, start, s -> t -> step(s, t))
where
    define step(s : {covariance : Real[Fin n, Fin n], log_evidence : Real, mean : Real[Fin n], predicted_covariance : Real[Fin n, Fin n], predicted_mean : Real[Fin n]}, t : Int) : {covariance : Real[Fin n, Fin n], log_evidence : Real, mean : Real[Fin n], predicted_covariance : Real[Fin n, Fin n], predicted_mean : Real[Fin n]} !{} =
        let predicted = kalman_predict(s.mean, s.covariance, transitions[t], offsets[t], noises[t])
        let updated = kalman_update(predicted.mean, predicted.covariance, ys[t], loadings[t], observation_offsets[t], observation_noises[t], observed[t])
        return {covariance = updated.covariance, log_evidence = updated.log_evidence, mean = updated.mean, predicted_covariance = predicted.covariance, predicted_mean = predicted.mean}

# The one-step predictions of a Gaussian state space series whose first state
# coordinate is the noise: position t moves the state by transitions[t] and
# adds noise of covariance noises[t], and the residual is that coordinate plus
# measurement noise of variance `measurement`. A restart is a position whose
# transition is zero and whose noise is the stationary covariance.
export define kalman_predictions[p : Nat, n : Nat](transitions : Real[Fin n, Fin p, Fin p], noises : Real[Fin n, Fin p, Fin p], measurement : Real, residual : Real[Fin n], observed : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
    let offsets = for t : Fin n, i : Fin p. 0.0
    let loadings = for t : Fin n, i : Fin 1, j : Fin p. select(j == 0, 1.0, 0.0)
    let observation_offsets = for t : Fin n, i : Fin 1. 0.0
    let observation_noises = for t : Fin n, i : Fin 1, j : Fin 1. measurement
    let ys = for t : Fin n, i : Fin 1. residual[t]
    let mean = for i : Fin p. 0.0
    let covariance = for i : Fin p, j : Fin p. 0.0
    let steps <- kalman_filter_varying[p, 1, n](transitions, offsets, noises, loadings, observation_offsets, observation_noises, mean, covariance, ys, select(observed, 1.0, 0.0))
    let means = for i : Fin n. steps[i].predicted_mean
    let covariances = for i : Fin n. steps[i].predicted_covariance
    return for i : Fin n, j : Fin 2. select(j == 0, means[i, 0], sqrt(covariances[i, 0, 0] + measurement))

# A Gaussian law is the product of its one-step predictive densities, so the
# weight of its program equals the sum of the normal log densities of the
# recorded residuals under its predictions. Every GaussianSeriesNoise owes it.
export define factorizes[n : Nat](module E : GaussianSeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Bool !{} =
    let present = select(observed, residual, 0.0)
    let weight <- log_density[n](E, p, present, observed, first)
    let moments <- E.predictions[n](p, present, observed, first)
    let z = for i : Fin n. (present[i] - moments[i, 0]) / moments[i, 1]
    let terms = for i : Fin n. select(observed[i], -0.9189385332046727 - log(moments[i, 1]) - 0.5 * z[i] * z[i], 0.0)
    let product = sum(terms)
    return abs(weight - product) <= 1e-10 * (1.0 + abs(product))

# The law of marginal consistency at one mask: the masked log density equals
# the log density of the Gaussian marginal, on the masked samples, of the
# joint law that the predictions of the full mask define. Those predictions
# are linear in the residuals, so the prediction of sample i from the unit
# residual at sample j is the coefficient of sample j in the mean of sample i;
# with these coefficients B and the variances D, the joint covariance is
# (I - B)^-1 D (I - B)^-T.
export define marginal_consistent[n : Nat](module E : GaussianSeriesNoise, p : E.Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Bool !{} =
    let indices = for j : Fin n. j
    let responses <- traverse(indices, j -> respond(j))
    let identity = for i : Fin n, j : Fin n. select(i == j, 1.0, 0.0)
    let removed = for i : Fin n, j : Fin n. identity[i, j] - responses[j, i, 0]
    let mixing = solve(removed, identity)
    let variances = for k : Fin n. responses[0, k, 1] * responses[0, k, 1]
    let covariance = for i : Fin n, j : Fin n. sum(for k : Fin n. mixing[i, k] * variances[k] * mixing[j, k])
    let masked = for i : Fin n, j : Fin n. select(observed[i] && observed[j], covariance[i, j], identity[i, j])
    let present = select(observed, residual, 0.0)
    let lower = cholesky(masked)
    let quadratic = sum(present * cholesky_solve(lower, present))
    let count = sum(select(observed, 1.0, 0.0))
    let expected = -0.9189385332046727 * count - 0.5 * logdet_pd(masked) - 0.5 * quadratic
    let weight <- log_density[n](E, p, present, observed, first)
    return abs(weight - expected) <= 1e-9 * (1.0 + abs(expected))
where
    # The traverse calls `respond`, which reads the predictions of the full
    # mask from the unit residual at sample j: inside a traverse function
    # value, a call with static arguments is refused.
    define respond(j : Int) : Real[Fin n, Fin 2] !{} =
        let full = for i : Fin n. true
        let pulse = for i : Fin n. select(int(i) == j, 1.0, 0.0)
        E.predictions[n](p, pulse, full, first)

program iid_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], sd : Real) : Row -> Row
    observe residual : Row <- Normal(loc=0.0, scale=sd) [weights=weight]
    return residual

export iid_law

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        let ok <- positive_sd(p)
        if ok then
            iid_law[n](select(observed, residual, 0.0), select(observed, 1.0, 0.0), p)
        else
            refused_law[n](residual)

    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        return for i : Fin n, j : Fin 2. select(j == 0, 0.0, p)
```

## Tests

The first test runs `kalman_filter_varying` on a two-state model whose transition changes at the third of four positions and whose second observation is missing. The log evidences must sum to `std.statespace.log_likelihood_varying` of the same model, and with the matrices held fixed the predicted means must equal those of `std.statespace.kalman_filter`, each to within $10^{-12}$. The second test checks that `factorizes` and `marginal_consistent` hold for `Iid` and fail for a model that scores like `Iid` but predicts with half its standard deviation.

```qvr
define filter_agrees() : Bool !{} =
    let slow = [[0.6, 0.2], [0.0, 0.9]]
    let fast = [[0.3, -0.4], [0.5, 0.1]]
    let transitions = for t : Fin 4, i : Fin 2, j : Fin 2. select(int(t) == 2, fast[i, j], slow[i, j])
    let fixed = for t : Fin 4, i : Fin 2, j : Fin 2. slow[i, j]
    let offsets = for t : Fin 4, i : Fin 2. 0.1 * real(i)
    let noises = for t : Fin 4, i : Fin 2, j : Fin 2. select(i == j, 0.5 + 0.25 * real(i), 0.1)
    let loadings = for t : Fin 4, i : Fin 1, j : Fin 2. select(j == 0, 1.0, -0.5)
    let observation_offsets = for t : Fin 4, i : Fin 1. 0.2
    let observation_noises = for t : Fin 4, i : Fin 1, j : Fin 1. 0.3
    let ys = [[0.4], [9.0], [-1.1], [0.7]]
    let observed = [1.0, 0.0, 1.0, 1.0]
    let mean = [0.1, -0.2]
    let covariance = [[1.0, 0.2], [0.2, 2.0]]
    let steps <- kalman_filter_varying[2, 1, 4](transitions, offsets, noises, loadings, observation_offsets, observation_noises, mean, covariance, ys, observed)
    let total <- SS.log_likelihood_varying(transitions, offsets, noises, loadings, observation_offsets, observation_noises, mean, covariance, ys, observed)
    let evidence = sum(for t : Fin 4. steps[t].log_evidence)
    let constant <- kalman_filter_varying[2, 1, 4](fixed, offsets, noises, loadings, observation_offsets, observation_noises, mean, covariance, ys, observed)
    let library <- SS.kalman_filter(slow, offsets[0], noises[0], loadings[0], observation_offsets[0], observation_noises[0], mean, covariance, ys, observed)
    let ours = for t : Fin 4. constant[t].predicted_mean
    let theirs = for t : Fin 4. library[t].predicted_mean
    let gap = sum(sum(abs(ours - theirs)))
    return abs(evidence - total) <= 1e-12 * (1.0 + abs(total)) && gap <= 1e-12

test "the varying filter sums to the library likelihood and predicts as the library filter" [numbers=float64] =
    expect filter_agrees()

module Overconfident : GaussianSeriesNoise
    export family Parameters : Type = Real
    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)
    export define law[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n] !{score} =
        Iid.law[n](p, residual, observed, first)
    export define predictions[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real[Fin n, Fin 2] !{} =
        return for i : Fin n, j : Fin 2. select(j == 0, 0.0, 0.5 * p)

define factorization_refused() : Bool !{} =
    let residual = [0.3, -1.2, 0.8, 2.0]
    let observed = [true, false, true, true]
    let first = [true, false, false, false]
    let sound <- factorizes[4](Iid, 1.5, residual, observed, first)
    let wrong <- factorizes[4](Overconfident, 1.5, residual, observed, first)
    let marginal <- marginal_consistent[4](Iid, 1.5, residual, observed, first)
    let unmarginal <- marginal_consistent[4](Overconfident, 1.5, residual, observed, first)
    return sound && not wrong && marginal && not unmarginal

test "the product and marginal laws hold for independent noise and fail for predictions that disagree with the law" [numbers=float64] =
    expect factorization_refused()
```
