---
title: "Linear-system responses"
description: "Impulse responses and their integrals for linear dynamics over named state components, without inverting the dynamics matrix."
---

A model of the process that produces a response implies a response kernel. When that model is a linear dynamical system, the kernel is the system's impulse response, and this module returns it together with its integral. It does so for a state over any finite set of named components, and it states the response as a kernel family, from which the [root module](../convolution.qvr.md) builds a lag basis with one component.

## The impulse response and its integral

Let a state $x \in \mathbb{R}^d$ evolve as $\dot x = A x + b\,u(t)$ for a scalar input $u$, and let the signal be $c^{\mathsf T} x$. The response of the signal to a unit impulse in $u$ at lag zero is

$$h(\ell) = c^{\mathsf T} e^{A\ell}\, b, \qquad \ell \geq 0,$$

and $h(\ell) = 0$ for $\ell < 0$. Its integral from zero is $c^{\mathsf T} A^{-1}(e^{A\ell} - I)\,b$ when $A$ is invertible, but $A$ need not be: a system with a conserved or integrating component has a zero eigenvalue. We follow [Van Loan (1978)](https://doi.org/10.1109/TAC.1978.1101743) in reading the integral from the exponential of one larger matrix, which requires no inverse:

$$\exp\!\left(\ell \begin{pmatrix} A & b\\ 0 & 0 \end{pmatrix}\right) = \begin{pmatrix} e^{A\ell} & \int_0^\ell e^{Au} b\,\mathrm{d}u\\ 0 & 1 \end{pmatrix}.$$

The integral of the response is thus $c^{\mathsf T}$ applied to the upper right block of this exponential. [`convolution.transfer`](transfer.qvr.md) gives the response of the same system at each frequency.

## Named states

Models of physiology tend to have states with names, such as blood flow and volume, and a program is easier to check when its arrays are indexed by those names. `LinearResponse` computes the response over any finite set of components, which a model supplies as a module that satisfies `StateAxis`, as [`fmri.response`](https://github.com/quivers-dev/timeseries/blob/main/packages/fmri/src/fmri/response.qvr.md) does.

For dynamics $\dot x = A x + b\,u(t)$ and readout $c$, `impulse` returns $h(\ell)$, and `antiderivative` returns $H(\ell) = \int_0^\ell h(u)\,\mathrm{d}u$ from the exponential of $A$ extended by one coordinate for the input, as in the display above. Both return zero at negative lags, and `antiderivative` also returns zero at lag zero. The type checker establishes that the dynamics, drive, and readout are indexed by the same components. Neither function checks that their entries are finite.

```qvr
import convolution as Cv
import std.data as D
import std.math as Math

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

`LinearKernel(Axis)` is the impulse response of a linear system over the components of `Axis` as an instance of the [kernel family](../convolution.qvr.md#the-kernel-family) of the root module. Its parameters are the dynamics, the drive and the readout, its value and integral are `impulse` and `antiderivative`, and its bounds are $0$ and $+\infty$. `valid` holds when every entry of the three arrays is finite. `Cv.single(LinearKernel(Axis), p)` is thus the basis with one component that the system implies, and it is `InvalidParameters` when an entry of $A$, $b$, or $c$ is infinite or undefined. `valid` does not test whether $A$ is stable, so the kernel of an unstable system grows without bound in the lag.

```qvr
export module LinearKernel(Axis : StateAxis) : Cv.KernelFamily
    module Response = LinearResponse(Axis)
    export family Parameters : Type = {dynamics : Real[Axis.Component, Axis.Component], drive : Real[Axis.Component], readout : Real[Axis.Component]}
    export define valid(p : Parameters) : Bool !{} =
        let total = sum(sum(abs(p.dynamics))) + sum(abs(p.drive)) + sum(abs(p.readout))
        Math.finite(total)
    export define value(p : Parameters, lag : Real) : Real !{} =
        Response.impulse(p.dynamics, p.drive, p.readout, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        Response.antiderivative(p.dynamics, p.drive, p.readout, lag)
    export define low(p : Parameters) : Real !{} =
        return 0.0
    export define high(p : Parameters) : Real !{} =
        Math.inf()
```

## Tests

The tests compare each response with a closed form at one lag, so they support the implementation at those systems and lags only. A system with one component that decays at rate 2, with $b = c = 1$, has $h(1) = e^{-2}$ and $H(1) = (1 - e^{-2})/2$. A system with two components has the same response when both decay at that rate and $c^{\mathsf T} b = 1$. The first test requires these two values of the two-component system with $b = (1, 2)$ and $c = (0.5, 0.25)$, and the agreement of its integral with that of the one-component system, each to within $10^{-12}$.

The second test builds a basis with `Cv.single` from the one-component system with $A = -1$ and $b = c = 1$, which has $h(1) = e^{-1}$ and $H(1) = 1 - e^{-1}$. It requires both values to within $10^{-12}$ and a lower bound of zero.

The matrices of these two tests are invertible. The third test thus takes the singular matrix $A = \begin{pmatrix} 0 & 0 \\ 1 & -1 \end{pmatrix}$ with $b = (1, 0)$, in which the first state integrates the input. Reading out the first state gives $h(2) = 1$ and $H(2) = 2$, and reading out the second gives $h(1) = 1 - e^{-1}$ and $H(1) = e^{-1}$. The test checks these values to within $10^{-12}$, once through `Cv.single` and once through `impulse` and `antiderivative` directly, and it requires `InvalidParameters` for dynamics with an undefined entry.

The property runs the root module's `kernel_laws` at a one-state system, a coupled two-state system, and a singular two-state system, at six lags and three rates (18 assignments).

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
module SingletonKernel = LinearKernel(Singleton)
module NamedKernel = LinearKernel(Named)

define numbered_example() : Bool !{} =
    let p : SingletonKernel.Parameters = {dynamics = [[-1.0]], drive = [1.0], readout = [1.0]}
    let system <- Cv.single(SingletonKernel, p)
    case system
        D.Ok(s) =>
            let decay <- s.values(1.0)
            let integrated <- s.integrals(1.0)
            return abs(decay[0] - exp(-1.0)) < 1e-12 && abs(integrated[0] - (1.0 - exp(-1.0))) < 1e-12 && s.low == 0.0
        D.Err(_) =>
            return false

test "the one-state system matches its closed form and differentiates to its kernel" [numbers=float64] =
    expect numbered_example()

define singular_numbered() : Bool !{} =
    let a : Real[Named.Component, Named.Component] = [[0.0, 0.0], [1.0, -1.0]]
    let integrator : NamedKernel.Parameters = {dynamics = a, drive = [1.0, 0.0], readout = [1.0, 0.0]}
    let chain : NamedKernel.Parameters = {dynamics = a, drive = [1.0, 0.0], readout = [0.0, 1.0]}
    let infinity <- Math.inf()
    let undefined = infinity - infinity
    let broken : NamedKernel.Parameters = {dynamics = [[0.0, undefined], [1.0, -1.0]], drive = [1.0, 0.0], readout = [0.0, 1.0]}
    let made <- Cv.single(NamedKernel, integrator)
    let chained <- Cv.single(NamedKernel, chain)
    let refused <- Cv.single(NamedKernel, broken)
    case (made, chained, refused)
        (D.Ok(s), D.Ok(r), D.Err(Cv.InvalidParameters)) =>
            let held <- s.values(2.0)
            let ramp <- s.integrals(2.0)
            let rise <- r.values(1.0)
            let lagged <- r.integrals(1.0)
            return abs(held[0] - 1.0) < 1e-12 && abs(ramp[0] - 2.0) < 1e-12 && abs(rise[0] - (1.0 - exp(-1.0))) < 1e-12 && abs(lagged[0] - exp(-1.0)) < 1e-12
        _ =>
            return false

define singular_named() : Bool !{} =
    let a : Real[Named.Component, Named.Component] = [[0.0, 0.0], [1.0, -1.0]]
    let b : Real[Named.Component] = [1.0, 0.0]
    let signal : Real[Named.Component] = [1.0, 0.0]
    let flow : Real[Named.Component] = [0.0, 1.0]
    let held <- NamedResponse.impulse(a, b, signal, 2.0)
    let ramp <- NamedResponse.antiderivative(a, b, signal, 2.0)
    let rise <- NamedResponse.impulse(a, b, flow, 1.0)
    let lagged <- NamedResponse.antiderivative(a, b, flow, 1.0)
    return abs(held - 1.0) < 1e-12 && abs(ramp - 2.0) < 1e-12 && abs(rise - (1.0 - exp(-1.0))) < 1e-12 && abs(lagged - exp(-1.0)) < 1e-12

test "a singular system with an integrator has the closed-form response and integral" [numbers=float64] =
    expect singular_numbered()
    expect singular_named()

define linear_laws(lag : Real, rate : Real) : Bool !{} =
    let decaying : SingletonKernel.Parameters = {dynamics = [[-rate]], drive = [1.0], readout = [1.0]}
    let coupled : NamedKernel.Parameters = {dynamics = [[-rate, 0.5], [1.0, -1.0]], drive = [1.0, 0.0], readout = [0.25, 1.0]}
    let integrating : NamedKernel.Parameters = {dynamics = [[0.0, 0.0], [rate, -1.0]], drive = [1.0, 0.0], readout = [1.0, 0.5]}
    let one <- Cv.kernel_laws(SingletonKernel, decaying, lag)
    let two <- Cv.kernel_laws(NamedKernel, coupled, lag)
    let singular <- Cv.kernel_laws(NamedKernel, integrating, lag)
    return one && two && singular

property "linear-system kernels obey the laws of a lag basis" [numbers=float64] forall (lag : Real in [-1, 1/10, 23/100, 61/100, 2, 7], rate : Real in [1/2, 2, 5]) =
    expect linear_laws(lag, rate)
```

## References

- Van Loan, C. F. (1978). Computing integrals involving the matrix exponential. *IEEE Transactions on Automatic Control*, 23(3), 395–404. [doi:10.1109/TAC.1978.1101743](https://doi.org/10.1109/TAC.1978.1101743)
