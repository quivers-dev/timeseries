---
title: "The vascular interfaces"
description: "Signatures for interchangeable coupling, balloon, and readout parts, the shared baseline constants, and the composed vascular model."
---

Each part of a [vascular model](../vascular.qvr.md) should be replaceable without changing the other two. This module gives three signatures, `Coupling`, `Balloon` and `Readout`, the records that the parts exchange, and a fourth signature, `VascularModel`, for the composed model.

## Shared quantities

Two physiological constants are shared by the balloon and the readout. A `Baseline` holds the fraction $E_0$ of oxygen extracted from the blood at rest (`extraction`) and the fraction $V_0$ of a voxel that venous blood occupies at rest (`resting_volume`). `valid_baseline` accepts a baseline exactly when both fractions lie strictly between zero and one.

The parts exchange only a few quantities. A coupling gives blood flow, and a balloon gives a `VenousState` of volume, deoxyhemoglobin, flow and oxygen metabolism, each relative to its value at rest, from which a readout computes the signal.

## What each part provides

Every part has a type of `Parameters` and a `valid` check on them, which for a balloon and a readout also receives the baseline. A coupling and a balloon each have, in addition, a finite set of state components (`Component`), a `physical` check on a state, a resting state (`rest`), the `rates` at which the state changes, and a `jacobian` of those rates at rest. A coupling's `inflow` reads flow from its state, and a balloon's `observables` returns the `VenousState` for a state and a flow. A readout has a `value` and its `gradient` at rest.

The three records of derivatives have one field for each quantity through which a part is connected to the others. A `CouplingJacobian` holds the derivatives of the rates with respect to the state (`dynamics`) and the drive (`drive`), and the gradient of flow in the state (`inflow`). A `BalloonJacobian` holds the derivatives of the rates with respect to the state and flow, the gradients of volume and deoxyhemoglobin in the state, and the derivative of oxygen metabolism with respect to flow. A `ReadoutGradient` holds the derivative of the signal with respect to each field of a `VenousState`.

The signatures fix types only. That `rest` is a stationary point at zero drive, and that `jacobian` and `gradient` are the derivatives of `rates` and `value` there, are obligations on each implementation. The modules that define the parts test them at chosen parameter settings.

## The composed model

`VascularModel` is the interface of the composed model, and a `Linearization` holds the matrices of its linear approximation at rest. `rates` and `readout` return a `VascularProblem` in place of a value when the parameters are invalid (`InvalidParameters`) or the state is not physical (`InvalidState`). `linearization` assumes valid parameters, while `linearize` checks them first.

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

The test evaluates `valid_baseline` on three baselines: one with $E_0 = 0.4$ and $V_0 = 0.04$, which it accepts, one with $E_0 = 1$ and one with $V_0 = 0$, which it rejects. It thus checks the upper bound on extraction and the lower bound on volume. A second test rejects $E_0 = 0$ and $V_0 = 1$, the other two bounds.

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

define remaining_bounds() : Bool !{} =
    let unextracted : Baseline = {extraction = 0.0, resting_volume = 0.04}
    let venous : Baseline = {extraction = 0.4, resting_volume = 1.0}
    let zero_extraction <- valid_baseline(unextracted)
    let unit_volume <- valid_baseline(venous)
    return not zero_extraction && not unit_volume

test "a baseline refuses zero extraction and a voxel filled with venous blood" =
    expect remaining_bounds()
```
