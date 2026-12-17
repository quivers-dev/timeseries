---
title: "Linear-system responses"
description: "Impulse responses and their integrals for linear dynamics over a set of named state components, without inverting the dynamics matrix."
---

Models of physiology tend to have states with names, such as blood flow and
volume, and a program is easier to check when its arrays are indexed by those
names. This module computes the [response of a linear
system](../convolution.qvr.md#responses-of-linear-systems) over any such set
of components.

For dynamics $\dot x = A x + b\,u(t)$ and readout $c$, `impulse` returns

$$h(\ell) = c^{\mathsf T} e^{A\ell}\,b, \qquad \ell \geq 0,$$

and `antiderivative` returns $H(\ell) = \int_0^\ell h(u)\,\mathrm{d}u$. The
integral is read from the exponential of $A$ extended by one coordinate for
the input,

$$\exp\!\left(\ell \begin{pmatrix} A & b\\ 0 & 0 \end{pmatrix}\right)
= \begin{pmatrix} e^{A\ell} & \int_0^\ell e^{Au} b\,\mathrm{d}u\\ 0 & 1 \end{pmatrix},$$

and so does not require $A$ to be invertible. The module is parameterized by
the set of components. A model supplies its own, as
[`fmri.response`](https://github.com/quivers-dev/timeseries/blob/main/packages/fmri/fmri/response.qvr.md) does.

```qvr
export signature StateAxis
    alphabet Component

export module LinearResponse(Axis : StateAxis)
    family Augmented : Type = <state : Axis.Component, impulse : Unit>

    export define impulse(
        dynamics : Real[Axis.Component, Axis.Component], drive : Real[Axis.Component], readout : Real[Axis.Component], lag : Real,
    ) : Real !{} =
        if lag >= 0.0 then
            let state = matmul(expm(lag * dynamics), drive)
            return sum(readout * state)
        else
            return 0.0

    define embedding() : Real[Augmented, Axis.Component] !{} =
        let identity = diag(for i : Axis.Component. 1.0)
        let zero = for i : Axis.Component. 0.0
        let embed_row = case { state(i) => identity[i], impulse(_) => zero }
        return for i : Augmented. embed_row(i)

    define impulse_axis() : Real[Augmented] !{} =
        let is_impulse = case { state(_) => 0.0, impulse(_) => 1.0 }
        return for i : Augmented. is_impulse(i)

    export define antiderivative(
        dynamics : Real[Axis.Component, Axis.Component], drive : Real[Axis.Component], readout : Real[Axis.Component], lag : Real,
    ) : Real !{} =
        if lag > 0.0 then
            let embed <- embedding()
            let impulse_column <- impulse_axis()
            let state = matmul(matmul(embed, dynamics), transpose(embed))
            let input = matmul(embed, drive)
            let injection = outer(input, impulse_column)
            let propagated = expm(lag * (state + injection))
            let integrated = matmul(propagated, impulse_column)
            let projected_readout = matmul(embed, readout)
            return sum(integrated * projected_readout)
        else
            return 0.0
```

## Tests

With one component that decays at rate 2, and with $b = c = 1$, we have
$h(1) = e^{-2}$ and $H(1) = (1 - e^{-2})/2$. A system with two named
components has the same response when both decay at that rate and
$c^{\mathsf T} b = 1$.

```qvr
module Named : StateAxis
    export object Component : {signal, flow}

module Singleton : StateAxis
    export object Component : {only}

module NamedResponse = LinearResponse(Named)
module SingletonResponse = LinearResponse(Singleton)

define shapes_agree() : Bool !{} =
    let a : Real[Named.Component, Named.Component] = [[-2.0, 0.0], [0.0, -2.0]]
    let b : Real[Named.Component] = [1.0, 2.0]
    let c : Real[Named.Component] = [0.5, 0.25]
    let sampled <- NamedResponse.impulse(a, b, c, 1.0)
    let integrated <- NamedResponse.antiderivative(a, b, c, 1.0)
    let scalar <- SingletonResponse.antiderivative([[-2.0]], [1.0], [1.0], 1.0)
    return abs(sampled - exp(-2.0)) < 1e-12 && abs(integrated - 0.5 * (1.0 - exp(-2.0))) < 1e-12 && abs(scalar - integrated) < 1e-12

test "named axes give the same one- and two-state integral" [numbers=float64] =
    expect shapes_agree()
```
