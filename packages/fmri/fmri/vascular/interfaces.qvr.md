# The vascular interfaces

A coupling model converts a neural drive to normalized blood inflow. A
balloon model converts inflow to venous volume and deoxyhemoglobin. A
readout maps those quantities to a measured contrast. The models share
the extraction fraction $E_0$ and resting venous fraction $V_0$.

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
