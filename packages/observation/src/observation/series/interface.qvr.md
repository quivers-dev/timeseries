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

export signature SeriesNoise
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{}

export signature ConditionalSeriesNoise
    include SeriesNoise
    define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{}

#! The log-density ratio for two masks that select marginals of one joint law.
export define conditional_from_marginals[n : Nat](
    residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n],
    marginal_log_density : Real[Fin n] * Bool[Fin n] -> Real !{},
) : Real !{} =
    let together = for i : Fin n. conditioning[i] || held_out[i]
    let joint <- marginal_log_density(select(together, residual, 0.0), together)
    let given <- marginal_log_density(select(conditioning, residual, 0.0), conditioning)
    return joint - given

export signature Innovations
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{}

program iid_law[Row : Nat](residual : Real[Fin Row], weight : Real[Fin Row], sd : Real) : Row -> Row
    observe residual : Row <- Normal(loc=0.0, scale=sd) [weights=weight]
    return residual

export iid_law

define iid_run[n : Nat](residual : Real[Fin n], weight : Real[Fin n], sd : Real) : Real[Fin n] * LogWeight !{} =
    handle score with weights.weigh in
        iid_law[n](residual, weight, 2.0 * sd)

export module Iid
    export family Parameters : Type = Real

    export define valid(p : Parameters) : Bool !{} =
        positive_sd(p)

    export define log_density[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        let present = select(observed, residual, 0.0)
        let weight = select(observed, 1.0, 0.0)
        let run <- iid_run[n](present, weight, p)
        return weight_value(run[1])

    export define conditional_log_density[n : Nat](p : Parameters, residual : Real[Fin n], conditioning : Bool[Fin n], held_out : Bool[Fin n], first : Bool[Fin n]) : Real !{} =
        log_density[n](p, residual, held_out, first)

    export define score_innovations[n : Nat](p : Parameters, residual : Real[Fin n], observed : Bool[Fin n], first : Bool[Fin n], density : Real * Real -> Real !{}) : Real !{} =
        let present = select(observed, residual, 0.0)
        let values <- traverse(present, r -> density(r, p))
        return sum(select(observed, values, 0.0))
```
