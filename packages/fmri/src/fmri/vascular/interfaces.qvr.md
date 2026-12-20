---
title: "The vascular interfaces"
description: "Signatures for interchangeable coupling, balloon, and readout parts, the shared baseline constants, and the composed vascular model."
---

This module states what each part of a [vascular model](../vascular.qvr.md) must provide, so that one part can be replaced without changing the others.

Every `Coupling`, `Balloon`, and `Readout` has a type of parameters and a check that they are valid. Couplings and balloons also have a set of state components, a resting state, the rates at which the state changes, and the derivatives of the rates at rest. The parts exchange only a few quantities: a coupling gives blood flow, and a balloon gives a `VenousState` of volume, deoxyhemoglobin, flow, and oxygen metabolism, all relative to rest, from which a readout computes the signal.

Two physiological constants are shared. A `Baseline` holds the fraction $E_0$ of oxygen extracted at rest and the fraction $V_0$ of a voxel that venous blood occupies at rest, both between zero and one.

`VascularModel` is the interface of the composed model. Its `linearization` assumes valid parameters, while `linearize` checks them first.

```qvr
import std.data as D

export record Baseline {extraction : Real, resting_volume : Real}

export record VenousState {volume : Real, deoxy : Real, inflow : Real, metabolism : Real}

export family CouplingJacobian[A : Type] : Type = {dynamics : Real[A, A], drive : Real[A], inflow : Real[A]}

export family BalloonJacobian[A : Type] : Type = {dynamics : Real[A, A], inflow : Real[A], volume : Real[A], deoxy : Real[A], metabolism : Real}

export record ReadoutGradient {volume : Real, deoxy : Real, inflow : Real, metabolism : Real}

export family Linearization[A : Type] : Type = {dynamics : Real[A, A], drive : Real[A], readout : Real[A]}

export family VascularProblem : Type deriving (Eq)
    constructor InvalidParameters : VascularProblem
    constructor InvalidState : VascularProblem

export define valid_baseline(b : Baseline) : Bool !{} =
    return b.extraction > 0.0 && b.extraction < 1.0 && b.resting_volume > 0.0 && b.resting_volume < 1.0

export signature Coupling
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define physical(x : Real[Component]) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{}
    define inflow(p : Parameters, x : Real[Component]) : Real !{}
    define jacobian(p : Parameters) : CouplingJacobian[Component] !{}

export signature Balloon
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters, b : Baseline) : Bool !{}
    define physical(x : Real[Component]) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : Real[Component] !{}
    define observables(p : Parameters, b : Baseline, x : Real[Component], inflow : Real) : VenousState !{}
    define jacobian(p : Parameters, b : Baseline) : BalloonJacobian[Component] !{}

export signature Readout
    family Parameters : Type
    define valid(p : Parameters, b : Baseline) : Bool !{}
    define value(p : Parameters, b : Baseline, state : VenousState) : Real !{}
    define gradient(p : Parameters, b : Baseline) : ReadoutGradient !{}

export signature VascularModel
    alphabet Component
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define rest(p : Parameters) : Real[Component] !{}
    define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[VascularProblem, Real[Component]] !{}
    define readout(p : Parameters, x : Real[Component]) : D.Result[VascularProblem, Real] !{}
    define linearization(p : Parameters) : Linearization[Component] !{}
    define linearize(p : Parameters) : D.Result[VascularProblem, Linearization[Component]] !{}
```


## Tests

A baseline needs an extraction fraction and a resting blood volume strictly between zero and one.

```qvr
define baselines() : Bool !{} =
    let typical : Baseline = {extraction = 0.4, resting_volume = 0.04}
    let saturated : Baseline = {extraction = 1.0, resting_volume = 0.04}
    let bloodless : Baseline = {extraction = 0.4, resting_volume = 0.0}
    let ok <- valid_baseline(typical)
    let full <- valid_baseline(saturated)
    let empty <- valid_baseline(bloodless)
    return ok && not full && not empty

test "a baseline needs fractions strictly between zero and one" =
    expect baselines()
```
