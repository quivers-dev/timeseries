---
title: "Linear-system responses"
description: "Impulse responses and their integrals for linear dynamics over numbered or named state components, without inverting the dynamics matrix."
---

A model of the process that produces a response implies a response kernel. When that model is a linear dynamical system, the kernel is the system's impulse response, and this module returns it together with its integral as a [lag basis](../convolution.qvr.md) with one component. It does so for a state whose components are numbered and for one whose components have names.

## Numbered states

Let a state $x \in \mathbb{R}^d$ evolve as $\dot x = A x + b\,u(t)$ for a scalar input $u$, and let the signal be $c^{\mathsf T} x$. The response of the signal to a unit impulse in $u$ at lag zero is

$$h(\ell) = c^{\mathsf T} e^{A\ell}\, b, \qquad \ell \geq 0,$$

and $h(\ell) = 0$ for $\ell < 0$. Its integral from zero is $c^{\mathsf T} A^{-1}(e^{A\ell} - I)\,b$ when $A$ is invertible, but $A$ need not be: a system with a conserved or integrating component has a zero eigenvalue. We follow [Van Loan (1978)](https://doi.org/10.1109/TAC.1978.1101743) in reading the integral from the exponential of one larger matrix, which requires no inverse:

$$\exp\!\left(\ell \begin{pmatrix} A & b\\ 0 & 0 \end{pmatrix}\right) = \begin{pmatrix} e^{A\ell} & \int_0^\ell e^{Au} b\,\mathrm{d}u\\ 0 & 1 \end{pmatrix}.$$

`linear_system_value` evaluates $h$ at one lag. `linear_system` returns a basis whose `values` is $h$, whose `integrals` is $c^{\mathsf T}$ applied to the upper right block of this exponential, and whose bounds are $0$ and $+\infty$. It returns `InvalidParameters` when $d = 0$ or when any entry of $A$, $b$ or $c$ is infinite or undefined. It does not test whether $A$ is stable, so the kernel of an unstable system grows without bound in the lag.

The following block defines both functions, with the helpers that assemble the augmented matrix row by row. [`convolution.transfer`](transfer.qvr.md) gives the response of the same system at each frequency.

```qvr
import convolution as Cv
import std.data as D
import std.math as Math

export define linear_system_value[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], c : Real[Fin d], lag : Real) : Real !{} =
    if lag >= 0.0 then
        let propagated = matmul(expm(lag * a), b)
        return sum(c * propagated)
    else
        return 0.0

define augmented_entry[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], i : Int, j : Int) : Real !{} =
    let extent = length(b)
    if i == extent then
        return 0.0
    else
        if j == extent then
            return b[i]
        else
            return a[i, j]

define augmented_row[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], i : Int) : Real[Fin nat_add(d, 1)] !{} =
    let indices = for j : Fin nat_add(d, 1). j
    traverse(indices, j -> augmented_entry(a, b, i, j))

define finite_row[d : Nat](valid : Bool, row : Real[Fin d]) : Bool !{} =
    let finite <- Cv.finite_array[d](row)
    return valid && finite

export define linear_system[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], c : Real[Fin d]) : D.Result[Cv.Problem, Cv.Basis[1]] !{} =
    let a_ok <- fold(a, true, valid -> row -> finite_row(valid, row))
    let b_ok <- Cv.finite_array[d](b)
    let c_ok <- Cv.finite_array[d](c)
    if a_ok && b_ok && c_ok && length(b) > 0 then
        let high <- Math.inf()
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = high})
    else
        return D.Err(Cv.InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- linear_system_value[d](a, b, c, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        if lag > 0.0 then
            let indices = for i : Fin nat_add(d, 1). i
            let augmented <- traverse(indices, i -> augmented_row(a, b, i))
            let integral = expm(lag * augmented)
            let extent = length(b)
            let column = for i : Fin d. integral[i, extent]
            return [sum(c * column)]
        else
            return [0.0]
```

## Named states

Models of physiology tend to have states with names, such as blood flow and volume, and a program is easier to check when its arrays are indexed by those names. `LinearResponse` computes the same response over any such set of components, which a model supplies as a module that satisfies `StateAxis`, as [`fmri.response`](https://github.com/quivers-dev/timeseries/blob/main/packages/fmri/src/fmri/response.qvr.md) does.

For dynamics $\dot x = A x + b\,u(t)$ and readout $c$, `impulse` returns $h(\ell)$, and `antiderivative` returns $H(\ell) = \int_0^\ell h(u)\,\mathrm{d}u$ from the exponential of $A$ extended by one coordinate for the input, as in the numbered case. Both return zero at negative lags, and `antiderivative` also returns zero at lag zero. The type checker establishes that the dynamics, drive and readout are indexed by the same components; neither function checks that their entries are finite.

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

The tests compare each response with a closed form at one lag, so they support the implementation at those systems and lags only. The numbered system with $A = -1$ and $b = c = 1$ has $h(1) = e^{-1}$ and $H(1) = 1 - e^{-1}$, which the test requires to within $10^{-12}$. It also passes the system through `basis` in the [root module](../convolution.qvr.md), which requires that a centered difference of the integral agree with the kernel to within $10^{-6}$ at five lags between 0.11 and 0.83.

A system with one named component that decays at rate 2, with $b = c = 1$, has $h(1) = e^{-2}$ and $H(1) = (1 - e^{-2})/2$. A system with two named components has the same response when both decay at that rate and $c^{\mathsf T} b = 1$, and the test checks this agreement to within $10^{-12}$ for $b = (1, 2)$ and $c = (0.5, 0.25)$. Both of those matrices are invertible. The last test thus takes the singular matrix $A = \begin{pmatrix} 0 & 0 \\ 1 & -1 \end{pmatrix}$ with $b = (1, 0)$, in which the first state integrates the input. Reading out the first state gives $h(2) = 1$ and $H(2) = 2$, and reading out the second gives $h(1) = 1 - e^{-1}$ and $H(1) = e^{-1}$. The test checks these values to within $10^{-12}$ in the numbered and the named form, and it passes the second system through `basis` at five lags.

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
define numbered_example() : Bool !{} =
    let system <- linear_system[1]([[-1.0]], [1.0], [1.0])
    case system
        D.Ok(s) =>
            let decay <- s.values(1.0)
            let integrated <- s.integrals(1.0)
            let checked <- Cv.basis[1, 5](s.values, s.integrals, s.low, s.high, [0.11, 0.23, 0.36, 0.61, 0.83], 1e-6)
            case checked
                D.Ok(_) =>
                    return abs(decay[0] - exp(-1.0)) < 1e-12 && abs(integrated[0] - (1.0 - exp(-1.0))) < 1e-12
                D.Err(_) =>
                    return false
        D.Err(_) =>
            return false

test "the numbered system matches its closed form and differentiates to its kernel" [numbers=float64] =
    expect numbered_example()

define singular_numbered() : Bool !{} =
    let a = [[0.0, 0.0], [1.0, -1.0]]
    let integrator <- linear_system[2](a, [1.0, 0.0], [1.0, 0.0])
    let chained <- linear_system[2](a, [1.0, 0.0], [0.0, 1.0])
    case (integrator, chained)
        (D.Ok(s), D.Ok(r)) =>
            let held <- s.values(2.0)
            let ramp <- s.integrals(2.0)
            let rise <- r.values(1.0)
            let lagged <- r.integrals(1.0)
            let checked <- Cv.basis[1, 5](r.values, r.integrals, r.low, r.high, [0.11, 0.23, 0.36, 0.61, 0.83], 1e-6)
            case checked
                D.Ok(_) =>
                    return abs(held[0] - 1.0) < 1e-12 && abs(ramp[0] - 2.0) < 1e-12 && abs(rise[0] - (1.0 - exp(-1.0))) < 1e-12 && abs(lagged[0] - exp(-1.0)) < 1e-12
                D.Err(_) =>
                    return false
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
```

## References

- Van Loan, C. F. (1978). Computing integrals involving the matrix exponential. *IEEE Transactions on Automatic Control*, 23(3), 395–404. [doi:10.1109/TAC.1978.1101743](https://doi.org/10.1109/TAC.1978.1101743)
