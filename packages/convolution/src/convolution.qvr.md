---
title: "Lag bases"
description: "Response kernels with their integrals for linear event models: the basis type and its check, piecewise linear and FIR kernels, Erlang densities, and composition."
---

The response to an event usually lasts longer than the event and overlaps the responses to its neighbors. Linear models of such responses describe the signal at time $t$ as a sum over events, each of which contributes according to the time that has passed since it occurred. The function from that *lag* to the contribution is a response kernel, and when its shape is unknown, it is estimated as a weighted sum of fixed kernels. This module defines such sets of kernels, which we refer to as *lag bases*.

A lag basis with $K$ components consists of kernels $h_1, \ldots, h_K$, their integrals

$$H_c(\ell) = \int_{-\infty}^{\ell} h_c(u)\,\mathrm{d}u,$$

and bounds $[\ell_{\min}, \ell_{\max}]$ outside which every kernel is zero. The integrals are stored along with the kernels because the two describe different inputs. An event with amplitude $v$ at time $u$ contributes $v\,h_c(t - u)$ at time $t$, while an input held at $v$ over $[a, b)$ contributes

$$\int_a^b v\,h_c(t - u)\,\mathrm{d}u = v\,\big[H_c(t - a) - H_c(t - b)\big].$$

[`convolution.encode`](convolution/encode.qvr.md) computes both contributions. All lags are in seconds, and a kernel may have support at negative lags, in which case it responds before the event.

This module defines the basis type, piecewise linear and constant kernels, Erlang densities, and the operations that scale, delay, and stack bases. Smooth bases have modules of their own: [`convolution.fourier`](convolution/fourier.qvr.md) for harmonics with and without a taper, [`convolution.splines`](convolution/splines.qvr.md) for tabulated kernels and B-splines, and [`convolution.linear`](convolution/linear.qvr.md) for the responses of linear dynamical systems.

## Constructing a basis

A `Basis[K]` is a record of two functions from a lag to $K$ values, `values` for the kernels and `integrals` for the $H_c$, together with the bounds `low` and `high`. The type checker establishes only that the two functions return $K$ components. It cannot establish that one is the integral of the other, or that the kernels vanish outside the bounds.

`basis` builds a lag basis from a pair of functions and tests both conditions numerically, each at finitely many lags. For the first, it requires $|H_c(\ell_{\min})| \leq \tau$ for the caller's tolerance $\tau$, and at each of a list of checkpoints $\ell$ it requires the centered difference $[H_c(\ell + \epsilon) - H_c(\ell - \epsilon)]/2\epsilon$ to lie within $\tau$ of $h_c(\ell)$. The step $\epsilon$ is $10^{-5}$ s, or a quarter of the distance from the checkpoint to the nearer bound when that is smaller.

`basis` returns `InvalidParameters` in each of the following cases: (i) the lower bound is not finite, the upper bound does not exceed it, or the tolerance is negative or not finite; (ii) a checkpoint does not lie strictly between the bounds; (iii) the anchor or a centered difference misses the tolerance; and (iv) a kernel differs from zero by more than the tolerance at a lag $10^{-5}$ below the lower bound or, when the upper bound is finite, $10^{-5}$ above it. The upper bound may be infinite, as for a kernel with an exponential tail.

A basis that passes has been compared with its integrals at the checkpoints only. A kernel defined in pieces should thus have a checkpoint inside each piece, away from any jump or kink, since the centered difference straddles a jump when the checkpoint is within $\epsilon$ of it.

For the second condition, `basis` tests that the kernels vanish at one lag just outside each finite bound, and at no lag farther out. The encoders skip every lag outside $[\ell_{\min}, \ell_{\max}]$, so a kernel that is zero at those two lags and nonzero beyond them is truncated without an error.

The block below also defines the type `Problem` of failures that the package's functions return. `TimeProblem` wraps a problem that `timecourse` reports, `InvalidParameters` marks a refused argument, `NonFinite` marks an amplitude or a predictor value that is not finite, and `Unreproducible` marks a recorded step that [`convolution.filters`](convolution/filters.qvr.md) cannot repeat. The block also defines the type `Kernel` of a single kernel and `finite_array`, which is true when every entry of an array is finite and is true of the empty array.

```qvr
import std.data as D
import std.math as Math
import timecourse as T

export family Problem : Type deriving (Eq)
    constructor TimeProblem : T.Problem -> Problem
    constructor InvalidParameters : Problem
    constructor NonFinite : Problem
    constructor Unreproducible : Problem

export family Kernel : Type = Real -> Real !{}

export family Basis[K : Nat] : Type = {values : Real -> Real[Fin K] !{}, integrals : Real -> Real[Fin K] !{}, low : Real, high : Real}

define within_error[K : Nat](residual : Real[Fin K], tolerance : Real) : Bool !{} =
    fold(residual, true, valid -> error -> valid && abs(error) <= tolerance)

# The centered difference of the integrals minus the kernels at a lag strictly
# inside the bounds, with a step of 1e-5 or a quarter of the distance to the
# nearer bound.
define slope_error[K : Nat](candidate : Basis[K], lag : Real) : Real[Fin K] !{} =
    let step = min(0.00001, 0.25 * min(lag - candidate.low, candidate.high - lag))
    let before <- candidate.integrals(lag - step)
    let after <- candidate.integrals(lag + step)
    let value <- candidate.values(lag)
    return (after - before) / (2.0 * step) - value

define check_derivative[K : Nat](candidate : Basis[K], lag : Real, tolerance : Real) : Bool !{} =
    if lag > candidate.low && lag < candidate.high then
        let error <- slope_error[K](candidate, lag)
        within_error[K](error, tolerance)
    else
        return false

# Whether every entry is a finite number.
export define finite_array[m : Nat](values : Real[Fin m]) : Bool !{} =
    return sum(values - values) == 0.0

define vanishes_outside[K : Nat](candidate : Basis[K], tolerance : Real) : Bool !{} =
    let step = 0.00001
    let below <- candidate.values(candidate.low - step)
    let below_ok <- within_error[K](below, tolerance)
    let bounded <- Math.finite(candidate.high)
    if bounded then
        let above <- candidate.values(candidate.high + step)
        let above_ok <- within_error[K](above, tolerance)
        return below_ok && above_ok
    else
        return below_ok

export define basis[K : Nat, m : Nat](
    values : Real -> Real[Fin K] !{}, integrals : Real -> Real[Fin K] !{}, low : Real, high : Real,
    checkpoints : Real[Fin m], tolerance : Real,
) : D.Result[Problem, Basis[K]] !{} =
    let low_ok <- Math.finite(low)
    let tolerance_ok <- Math.finite(tolerance)
    if low_ok && high > low && tolerance_ok && tolerance >= 0.0 then
        let candidate : Basis[K] = {values = values, integrals = integrals, low = low, high = high}
        let at_low <- integrals(low)
        let anchored <- within_error[K](at_low, tolerance)
        let outside <- vanishes_outside[K](candidate, tolerance)
        let checked <- traverse(checkpoints, lag -> check_derivative(candidate, lag, tolerance))
        let good <- fold(checked, anchored && outside, valid -> one -> valid && one)
        if good then
            return D.Ok(candidate)
        else
            return D.Err(InvalidParameters)
    else
        return D.Err(InvalidParameters)
```

## Triangles, boxes, and evenly spaced bases

The simplest kernels are piecewise linear or constant. A triangle that begins at lag zero, peaks at $p$, and ends at $e$ is

$$h(\ell) = \max\!\left(0,\ \min\!\left(\frac{\ell}{p},\ \frac{e - \ell}{e - p}\right)\right),$$

whose peak value is one and whose integral reaches $e/2$. `triangle` requires $0 < p < e$ with $e$ finite. A box on $[a, b)$ is one inside the interval and zero outside it, and its integral is $\min(b, \max(a, \ell)) - a$. `box` requires finite $a < b$, and it accepts a negative $a$.

Two bases are built from copies of these at even spacing. `tents[K]` places $K$ triangles of half-width $w$ with peaks at $\ell_0, \ell_0 + w, \ldots, \ell_0 + (K-1)w$, so that a weighted sum of them interpolates linearly between the weights at adjacent peaks. Its bounds are $\ell_0 - w$ and $\ell_0 + Kw$, and before the first peak and after the last the sum falls linearly to zero.

`fir[K]` places $K$ adjacent boxes of width $w$ from a starting lag $s$, the $k$th on $[s + kw, s + (k+1)w)$ counting from zero, so that each weight is the response within one bin of lags. This is the finite impulse response (FIR) basis, which makes no assumption about the shape of the response beyond the width of the bins. Both constructors require a positive spacing, at least one component, and finite bounds, and each of the four constructors in this section returns `InvalidParameters` otherwise.

The functions `triangle_value`, `box_value`, `tents_value`, and `fir_value` evaluate the kernels directly at a lag. They do not validate their parameters. Each of the four constructors in the block below is a call of `single` or `components` at one of the families that [The kernel family](#the-kernel-family) defines.

```qvr
export define triangle_value(peak : Real, end : Real, lag : Real) : Real !{} =
    return max(0.0, min(lag / peak, (end - lag) / (end - peak)))

define triangle_integral(peak : Real, end : Real, lag : Real) : Real !{} =
    let t = min(end, max(0.0, lag))
    let rise = min(t, peak)
    let fall = max(0.0, t - peak)
    return 0.5 * rise * rise / peak + fall * (1.0 - 0.5 * fall / (end - peak))

export define triangle(peak : Real, end : Real) : D.Result[Problem, Basis[1]] !{} =
    let p : Triangle.Parameters = {peak = peak, end = end}
    single(Triangle, p)

export define box_value(low : Real, high : Real, lag : Real) : Real !{} =
    return select(lag >= low && lag < high, 1.0, 0.0)

define box_integral(low : Real, high : Real, lag : Real) : Real !{} =
    return min(high, max(low, lag)) - low

export define box(low : Real, high : Real) : D.Result[Problem, Basis[1]] !{} =
    let p : Box.Parameters = {low = low, high = high}
    single(Box, p)

export define tents_value[K : Nat](first : Real, spacing : Real, lag : Real) : Real[Fin K] !{} =
    return for k : Fin K. max(0.0, 1.0 - abs(lag - (first + real(int(k)) * spacing)) / spacing)

export define tents[K : Nat](first : Real, spacing : Real) : D.Result[Problem, Basis[K]] !{} =
    let p : SpacedTriangles.Parameters = {kernel = {peak = spacing, end = 2.0 * spacing}, start = first - spacing, spacing = spacing}
    components[K](SpacedTriangles, p)

export define fir_value[K : Nat](start : Real, width : Real, lag : Real) : Real[Fin K] !{} =
    let indices = for k : Fin K. int(k)
    traverse(indices, k -> box_value(start + real(k) * width, start + real(k + 1) * width, lag))

export define fir[K : Nat](start : Real, width : Real) : D.Result[Problem, Basis[K]] !{} =
    let p : SpacedBoxes.Parameters = {kernel = {low = 0.0, high = width}, start = start, spacing = width}
    components[K](SpacedBoxes, p)
```

## Causal densities and composition

A gamma density rises from zero and decays with an exponential tail, which is a common shape for a response that is delayed and spread out. `erlang` gives the density with positive integer shape $k$ and scale $\theta > 0$ in seconds,

$$h(\ell) = \frac{\ell^{k-1} e^{-\ell/\theta}}{\theta^k\,(k-1)!}, \qquad H(\ell) = P(k, \ell/\theta), \qquad \ell \geq 0,$$

where $P$ is the [regularized lower incomplete gamma function](https://en.wikipedia.org/wiki/Incomplete_gamma_function). This is the density of the sum of $k$ independent exponential delays with mean $\theta$, and so $H$ tends to one. Both functions are zero at negative lags, the lower bound is zero, and the upper bound is infinite. At $\ell = 0$ the density is $1/\theta$ when $k = 1$ and zero otherwise. `erlang` returns `InvalidParameters` unless $k \geq 1$ and $\theta$ is positive and finite, and `erlang_value` evaluates the density without that check.

Three operations build new bases from old ones. `scaled` multiplies the kernels and integrals by a finite constant, which may be zero or negative. `delayed` shifts them along the lag axis by a finite number of seconds, so that a positive shift makes the response later, and it shifts the bounds with them. `stack` combines a basis with $A$ components and one with $B$ into one with $A + B$, in that order, whose bounds are the smaller of the two lower bounds and the larger of the two upper bounds. `scaled` and `delayed` return `InvalidParameters` for a constant or shift that is not finite, `delayed` also when the shifted lower bound is not finite, and `stack` cannot fail.

```qvr
export define erlang_value(shape : Int, scale : Real, lag : Real) : Real !{} =
    if lag > 0.0 then
        let x = lag / scale
        return exp(real(shape - 1) * log(x) - x - lgamma(real(shape))) / scale
    else
        return select(lag == 0.0 && shape == 1, 1.0 / scale, 0.0)

export define erlang(shape : Int, scale : Real) : D.Result[Problem, Basis[1]] !{} =
    let p : Erlang.Parameters = {shape = shape, scale = scale}
    single(Erlang, p)

define stacked_component[A : Nat, B : Nat](left : Real[Fin A], right : Real[Fin B], component : Int) : Real !{} =
    let boundary = length(left)
    if component < boundary then
        return left[component]
    else
        return right[component - boundary]

define stacked_row[A : Nat, B : Nat](left : Real[Fin A], right : Real[Fin B]) : Real[Fin nat_add(A, B)] !{} =
    let indices = for k : Fin nat_add(A, B). int(k)
    traverse(indices, k -> stacked_component(left, right, k))

export define stack[A : Nat, B : Nat](left : Basis[A], right : Basis[B]) : Basis[nat_add(A, B)] !{} =
    return {values = values, integrals = integrals, low = min(left.low, right.low), high = max(left.high, right.high)}
where
    define values(lag : Real) : Real[Fin nat_add(A, B)] !{} =
        let a <- left.values(lag)
        let b <- right.values(lag)
        stacked_row[A, B](a, b)
    define integrals(lag : Real) : Real[Fin nat_add(A, B)] !{} =
        let a <- left.integrals(lag)
        let b <- right.integrals(lag)
        stacked_row[A, B](a, b)

export define scaled[K : Nat](source : Basis[K], scale : Real) : D.Result[Problem, Basis[K]] !{} =
    let valid <- Math.finite(scale)
    if valid then
        return D.Ok({values = values, integrals = integrals, low = source.low, high = source.high})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        let at <- source.values(lag)
        return scale * at
    define integrals(lag : Real) : Real[Fin K] !{} =
        let at <- source.integrals(lag)
        return scale * at

export define delayed[K : Nat](source : Basis[K], shift : Real) : D.Result[Problem, Basis[K]] !{} =
    let valid <- Math.finite(shift)
    let lower = source.low + shift
    let low_ok <- Math.finite(lower)
    let upper = source.high + shift
    if valid && low_ok && upper > lower then
        return D.Ok({values = values, integrals = integrals, low = lower, high = upper})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        source.values(lag - shift)
    define integrals(lag : Real) : Real[Fin K] !{} =
        source.integrals(lag - shift)
```


## The kernel family

Each of `triangle`, `box`, and `erlang` is one kernel with a type of parameters, a validity condition, a value and an integral at a lag, and two bounds. `KernelFamily` is the signature of such a family, and `Triangle`, `Box`, and `Erlang` are its instances. `single` turns any instance and valid parameters into a basis with one component.

A basis with several components is described by `ComponentFamily`, whose value and integral also take the index of a component, and whose validity check and bounds also take the number of components. `components[K]` turns any of its instances into a basis of $K$ components.

`Spaced(F)` is the component family of evenly spaced copies of a kernel `F`. Its $k$th component is delayed by `start` plus $k$ times `spacing`, so that its bounds are the first copy's lower bound and the last copy's upper bound. Its parameters are valid when those of `F` are, the spacing is positive and finite, and the last copy's upper bound is finite whenever the kernel's own upper bound is. `tents` and `fir` are `components` of `Spaced(Triangle)` and `Spaced(Box)`, the first with a triangle of peak $w$ and end $2w$ that starts at $\ell_0 - w$, and the second with a box of width $w$ that starts at $s$.

Both constructors return `InvalidParameters` for invalid parameters and for a lower bound that is not finite or an upper bound that is not above it, and `components` also for no components.

```qvr
export signature KernelFamily
    family Parameters : Type
    define valid(p : Parameters) : Bool !{}
    define value(p : Parameters, lag : Real) : Real !{}
    define integral(p : Parameters, lag : Real) : Real !{}
    define low(p : Parameters) : Real !{}
    define high(p : Parameters) : Real !{}

export module Triangle : KernelFamily
    export family Parameters : Type = {peak : Real, end : Real}
    export define valid(p : Parameters) : Bool !{} =
        let end_ok <- Math.finite(p.end)
        return end_ok && p.peak > 0.0 && p.peak < p.end
    export define value(p : Parameters, lag : Real) : Real !{} =
        triangle_value(p.peak, p.end, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        triangle_integral(p.peak, p.end, lag)
    export define low(p : Parameters) : Real !{} =
        return 0.0
    export define high(p : Parameters) : Real !{} =
        return p.end

export module Box : KernelFamily
    export family Parameters : Type = {low : Real, high : Real}
    export define valid(p : Parameters) : Bool !{} =
        let low_ok <- Math.finite(p.low)
        let high_ok <- Math.finite(p.high)
        return low_ok && high_ok && p.high > p.low
    export define value(p : Parameters, lag : Real) : Real !{} =
        box_value(p.low, p.high, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        box_integral(p.low, p.high, lag)
    export define low(p : Parameters) : Real !{} =
        return p.low
    export define high(p : Parameters) : Real !{} =
        return p.high

export module Erlang : KernelFamily
    export family Parameters : Type = {shape : Int, scale : Real}
    export define valid(p : Parameters) : Bool !{} =
        let scale_ok <- Math.finite(p.scale)
        return scale_ok && p.scale > 0.0 && p.shape > 0
    export define value(p : Parameters, lag : Real) : Real !{} =
        erlang_value(p.shape, p.scale, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        return gammainc(real(p.shape), max(0.0, lag / p.scale))
    export define low(p : Parameters) : Real !{} =
        return 0.0
    export define high(p : Parameters) : Real !{} =
        Math.inf()

export define single(module F : KernelFamily, p : F.Parameters) : D.Result[Problem, Basis[1]] !{} =
    let valid <- F.valid(p)
    if valid then
        let lower <- F.low(p)
        let upper <- F.high(p)
        let lower_ok <- Math.finite(lower)
        if lower_ok && upper > lower then
            return D.Ok({values = values, integrals = integrals, low = lower, high = upper})
        else
            return D.Err(InvalidParameters)
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- F.value(p, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        let at <- F.integral(p, lag)
        return [at]

export signature ComponentFamily
    family Parameters : Type
    # Whether the parameters define a basis of `count` components.
    define valid(p : Parameters, count : Int) : Bool !{}
    define value(p : Parameters, component : Int, lag : Real) : Real !{}
    define integral(p : Parameters, component : Int, lag : Real) : Real !{}
    define low(p : Parameters, count : Int) : Real !{}
    define high(p : Parameters, count : Int) : Real !{}

export module Spaced(F : KernelFamily) : ComponentFamily
    export family Parameters : Type = {kernel : F.Parameters, start : Real, spacing : Real}
    export define valid(p : Parameters, count : Int) : Bool !{} =
        let kernel_ok <- F.valid(p.kernel)
        let spacing_ok <- Math.finite(p.spacing)
        if kernel_ok && spacing_ok && p.spacing > 0.0 then
            let last <- F.high(p.kernel)
            let bounded <- Math.finite(last)
            let upper_ok <- Math.finite(p.start + real(count - 1) * p.spacing + last)
            return not bounded || upper_ok
        else
            return false
    export define value(p : Parameters, component : Int, lag : Real) : Real !{} =
        F.value(p.kernel, lag - p.start - real(component) * p.spacing)
    export define integral(p : Parameters, component : Int, lag : Real) : Real !{} =
        F.integral(p.kernel, lag - p.start - real(component) * p.spacing)
    export define low(p : Parameters, count : Int) : Real !{} =
        let first <- F.low(p.kernel)
        return p.start + first
    export define high(p : Parameters, count : Int) : Real !{} =
        let last <- F.high(p.kernel)
        return p.start + real(count - 1) * p.spacing + last

export define components[K : Nat](module F : ComponentFamily, p : F.Parameters) : D.Result[Problem, Basis[K]] !{} =
    let indices = for k : Fin K. int(k)
    let count = length(indices)
    let valid <- F.valid(p, count)
    if valid && count > 0 then
        let lower <- F.low(p, count)
        let upper <- F.high(p, count)
        let lower_ok <- Math.finite(lower)
        if lower_ok && upper > lower then
            return D.Ok({values = values, integrals = integrals, low = lower, high = upper})
        else
            return D.Err(InvalidParameters)
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. int(k)
        traverse(indices, k -> F.value(p, k, lag))
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. int(k)
        traverse(indices, k -> F.integral(p, k, lag))

module SpacedTriangles = Spaced(Triangle)
module SpacedBoxes = Spaced(Box)
module SpacedErlangs = Spaced(Erlang)
```

Every instance of the two signatures should satisfy three laws: its integral is zero at its lower bound, its value vanishes outside its bounds, and its integral is an antiderivative of its value. `lag_laws` states them once for a basis at one lag. The integrals are zero at the lower bound, and the kernels are zero at a lag $10^{-5}$ outside each finite bound. Below the lower bound the kernels and the integrals are zero, and above a finite upper bound the kernels are zero and the integrals keep their value at that bound.

Strictly inside the bounds, `lag_laws` requires a centered difference of the integrals to lie within $10^{-6}$ of the kernels, relative to one plus their absolute value, and its other comparisons use a tolerance of $10^{-12}$. `kernel_laws` and `component_laws` build a basis from an instance with `single` and `components` and apply `lag_laws` to it, and they are false when the constructor refuses the parameters.

The first property below checks the laws for the three kernel instances at five lags and three widths (15 assignments), and the second for spaced triangles, boxes, and Erlang densities at six lags and three spacings (18 assignments). The pages that define the other instances run the same laws there.

The first test checks that the laws can fail. `lag_laws` accepts a unit box at three lags and refuses six variants of it that each break one law. `kernel_laws` and `component_laws` refuse a box with reversed bounds and spaced boxes with a negative or a zero spacing, which `single` and `components` also refuse. They accept the instance `RaisedBox` when its offset is zero, and they refuse it when its integral is raised to $0.5$ at its lower bound.

The second test requires `InvalidParameters` from `components` for spaced Erlang densities of shape zero and for an infinite spacing, and from `single` for a support that is empty, inverted, or unbounded below. The supports belong to the instance `Window`, whose parameters are always valid, so that `single` alone decides whether each is a basis. The third property ties `tents` and `fir`, which are spaced triangles and boxes, to the closed forms `tents_value` and `fir_value`, to closed forms of their integrals, and to the bounds stated above, at five lags, two first lags, and two spacings (20 assignments).

```qvr
# The laws of a lag basis, at one lag: the integrals are zero at the lower
# bound; the kernels are zero just outside each finite bound; below the lower
# bound the kernels and integrals are zero; above a finite upper bound the
# kernels are zero and the integrals keep their value at that bound; and
# strictly inside the bounds a centered difference of the integrals is within
# 1e-6 of the kernels, relative to their size.
export define lag_laws[K : Nat](candidate : Basis[K], lag : Real) : Bool !{} =
    let step = 0.00001
    let bounded <- Math.finite(candidate.high)
    let upper = select(bounded, candidate.high, candidate.low + 1.0)
    let at_low <- candidate.integrals(candidate.low)
    let below <- candidate.values(candidate.low - step)
    let above <- candidate.values(upper + step)
    let at_high <- candidate.integrals(upper)
    let at <- candidate.values(lag)
    let area <- candidate.integrals(lag)
    let anchored = max(abs(at_low)) <= 1e-12
    let edges = max(abs(below)) <= 1e-12 && (not bounded || max(abs(above)) <= 1e-12)
    let before = lag >= candidate.low || (max(abs(at)) <= 1e-12 && max(abs(area)) <= 1e-12)
    let after = not bounded || lag <= candidate.high || (max(abs(at)) <= 1e-12 && max(abs(area - at_high)) <= 1e-12 * (1.0 + max(abs(at_high))))
    if lag > candidate.low && lag < candidate.high then
        let error <- slope_error[K](candidate, lag)
        let scale = 1.0 + abs(at)
        let slope = max(abs(error) / scale) <= 1e-6
        return anchored && edges && before && after && slope
    else
        return anchored && edges && before && after

# The laws of a lag basis, at every instance of `KernelFamily` through `single`.
export define kernel_laws(module F : KernelFamily, p : F.Parameters, lag : Real) : Bool !{} =
    let made <- single(F, p)
    case made
        D.Ok(b) =>
            lag_laws[1](b, lag)
        D.Err(_) =>
            return false

# The laws of a lag basis, at every instance of `ComponentFamily` through
# `components`, for K components.
export define component_laws[K : Nat](module F : ComponentFamily, p : F.Parameters, lag : Real) : Bool !{} =
    let made <- components[K](F, p)
    case made
        D.Ok(b) =>
            lag_laws[K](b, lag)
        D.Err(_) =>
            return false

define every_kernel(lag : Real, width : Real) : Bool !{} =
    let pulse : Triangle.Parameters = {peak = 0.5 * width, end = 1.25 * width}
    let window : Box.Parameters = {low = -0.5, high = width}
    let gamma : Erlang.Parameters = {shape = 3, scale = width}
    let triangular <- kernel_laws(Triangle, pulse, lag)
    let rectangular <- kernel_laws(Box, window, lag)
    let delayed_density <- kernel_laws(Erlang, gamma, lag)
    return triangular && rectangular && delayed_density

property "every kernel starts at zero area, vanishes outside its bounds, and integrates to its values" [numbers=float64] forall (lag : Real in [-1, 1/10, 7/20, 6/5, 4], width : Real in [1/2, 1, 3]) =
    expect every_kernel(lag, width)

define every_spacing(lag : Real, spacing : Real) : Bool !{} =
    let tent : SpacedTriangles.Parameters = {kernel = {peak = spacing, end = 2.0 * spacing}, start = -spacing, spacing = spacing}
    let bins : SpacedBoxes.Parameters = {kernel = {low = 0.0, high = spacing}, start = 0.25, spacing = spacing}
    let triangles <- component_laws[4](SpacedTriangles, tent, lag)
    let delays : SpacedErlangs.Parameters = {kernel = {shape = 2, scale = spacing}, start = 0.0, spacing = spacing}
    let boxes <- component_laws[3](SpacedBoxes, bins, lag)
    let densities <- component_laws[3](SpacedErlangs, delays, lag)
    return triangles && boxes && densities

property "evenly spaced kernels obey the laws of a lag basis" [numbers=float64] forall (lag : Real in [-1, 3/20, 11/20, 9/10, 7/4, 4], spacing : Real in [1/4, 1/2, 1]) =
    expect every_spacing(lag, spacing)

# A box on [0, 1] when kind is 0, and otherwise a basis that breaks one law:
# 1 an integral that is not zero at the lower bound, 2 a kernel that is not
# zero below it, 3 an integral that rises twice as fast as the kernel, 4 an
# integral that keeps rising above the upper bound, 5 a kernel that is not
# zero above it, and 6 an integral that is not zero below the lower bound.
define flawed(kind : Int) : Basis[1] !{} =
    return {values = values, integrals = integrals, low = 0.0, high = 1.0}
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let inside = select(lag >= 0.0 && lag < 1.0, 1.0, 0.0)
        let early = select(kind == 2 && lag < 0.0, 1.0, 0.0)
        let late = select(kind == 5 && lag > 1.0, 1.0, 0.0)
        return [inside + early + late]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        let clamped = select(lag < 0.0, 0.0, select(lag > 1.0, 1.0, lag))
        let rate = select(kind == 3, 2.0, 1.0)
        let drift = select(kind == 4 && lag > 1.0, lag - 1.0, 0.0)
        let offset = select(kind == 1, 0.5, 0.0)
        let before = select(kind == 6 && lag < 0.0, -1.0, 0.0)
        return [rate * clamped + drift + offset + before]

# A box on [0, 1] whose integral is raised by `offset`, so that it breaks the
# first law unless the offset is zero.
module RaisedBox : KernelFamily
    export family Parameters : Type = {offset : Real}
    export define valid(p : Parameters) : Bool !{} =
        return true
    export define value(p : Parameters, lag : Real) : Real !{} =
        box_value(0.0, 1.0, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        let area <- box_integral(0.0, 1.0, lag)
        return area + p.offset
    export define low(p : Parameters) : Real !{} =
        return 0.0
    export define high(p : Parameters) : Real !{} =
        return 1.0

module SpacedRaisedBoxes = Spaced(RaisedBox)

define refuses_flaws() : Bool !{} =
    let sound <- flawed(0)
    let inside <- lag_laws[1](sound, 0.5)
    let early <- lag_laws[1](sound, -1.0)
    let late <- lag_laws[1](sound, 2.0)
    let unanchored <- flawed(1)
    let leaking <- flawed(2)
    let steep <- flawed(3)
    let drifting <- flawed(4)
    let lingering <- flawed(5)
    let negative <- flawed(6)
    let a <- lag_laws[1](unanchored, 0.5)
    let b <- lag_laws[1](leaking, 0.5)
    let c <- lag_laws[1](steep, 0.5)
    let d <- lag_laws[1](drifting, 2.0)
    let e <- lag_laws[1](lingering, 0.5)
    let f <- lag_laws[1](negative, -1.0)
    let reversed : Box.Parameters = {low = 1.0, high = 0.0}
    let backward : SpacedBoxes.Parameters = {kernel = {low = 0.0, high = 1.0}, start = 0.0, spacing = -1.0}
    let g <- kernel_laws(Box, reversed, 0.5)
    let h <- component_laws[3](SpacedBoxes, backward, 0.5)
    let still : SpacedBoxes.Parameters = {kernel = {low = 0.0, high = 1.0}, start = 0.0, spacing = 0.0}
    let i <- component_laws[3](SpacedBoxes, still, 0.5)
    let level : RaisedBox.Parameters = {offset = 0.0}
    let raised : RaisedBox.Parameters = {offset = 0.5}
    let level_kernel <- kernel_laws(RaisedBox, level, 0.5)
    let raised_kernel <- kernel_laws(RaisedBox, raised, 0.5)
    let level_spaced <- component_laws[2](SpacedRaisedBoxes, {kernel = level, start = 0.0, spacing = 1.0}, 0.5)
    let raised_spaced <- component_laws[2](SpacedRaisedBoxes, {kernel = raised, start = 0.0, spacing = 1.0}, 0.5)
    let sound_drivers = level_kernel && level_spaced
    return inside && early && late && sound_drivers && not (a || b || c || d || e || f || g || h || i || raised_kernel || raised_spaced)

test "the laws of a lag basis refuse a basis that breaks any one of them, and refused parameters" [numbers=float64] =
    expect refuses_flaws()

# A kernel whose parameters are always valid and whose support is the interval
# from `low` to `high`, so that `single` alone decides whether it is a basis.
module Window : KernelFamily
    export family Parameters : Type = {low : Real, high : Real}
    export define valid(p : Parameters) : Bool !{} =
        return true
    export define value(p : Parameters, lag : Real) : Real !{} =
        box_value(p.low, p.high, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        box_integral(p.low, p.high, lag)
    export define low(p : Parameters) : Real !{} =
        return p.low
    export define high(p : Parameters) : Real !{} =
        return p.high

define invalid(made : D.Result[Problem, Basis[2]]) : Bool !{} =
    case made
        D.Err(InvalidParameters) =>
            return true
        _ =>
            return false

define invalid_single(made : D.Result[Problem, Basis[1]]) : Bool !{} =
    case made
        D.Err(InvalidParameters) =>
            return true
        _ =>
            return false

define parameter_refusals() : Bool !{} =
    let infinity <- Math.inf()
    let shapeless : SpacedErlangs.Parameters = {kernel = {shape = 0, scale = 1.0}, start = 0.0, spacing = 1.0}
    let unbounded : SpacedErlangs.Parameters = {kernel = {shape = 2, scale = 1.0}, start = 0.0, spacing = infinity}
    let sound : SpacedErlangs.Parameters = {kernel = {shape = 2, scale = 1.0}, start = 0.0, spacing = 1.0}
    let refused_shape <- components[2](SpacedErlangs, shapeless)
    let refused_spacing <- components[2](SpacedErlangs, unbounded)
    let accepted <- components[2](SpacedErlangs, sound)
    let empty <- single(Window, {low = 1.0, high = 1.0})
    let inverted <- single(Window, {low = 1.0, high = 0.0})
    let endless <- single(Window, {low = 0.0 - infinity, high = 1.0})
    let window <- single(Window, {low = 0.0, high = 1.0})
    let a <- invalid(refused_shape)
    let b <- invalid(refused_spacing)
    let c <- invalid_single(empty)
    let d <- invalid_single(inverted)
    let e <- invalid_single(endless)
    case (accepted, window)
        (D.Ok(_), D.Ok(_)) =>
            return a && b && c && d && e
        _ =>
            return false

test "invalid kernel parameters, an infinite spacing and an empty or unbounded-below support are refused" [numbers=float64] =
    expect parameter_refusals()

define spaced_agrees(lag : Real, first : Real, spacing : Real) : Bool !{} =
    let made_tents <- tents[4](first, spacing)
    let made_bins <- fir[4](first, spacing)
    let closed_tents <- tents_value[4](first, spacing, lag)
    let closed_bins <- fir_value[4](first, spacing, lag)
    let indices = for k : Fin 4. int(k)
    let tent_areas <- traverse(indices, k -> triangle_integral(spacing, 2.0 * spacing, lag - first + (1.0 - real(k)) * spacing))
    let bin_areas <- traverse(indices, k -> box_integral(first + real(k) * spacing, first + real(k + 1) * spacing, lag))
    case (made_tents, made_bins)
        (D.Ok(t), D.Ok(b)) =>
            let tent_values <- t.values(lag)
            let bin_values <- b.values(lag)
            let tent_integrals <- t.integrals(lag)
            let bin_integrals <- b.integrals(lag)
            let bounds_ok = abs(t.low - (first - spacing)) <= 1e-12 && abs(t.high - (first + 4.0 * spacing)) <= 1e-12 && b.low == first && abs(b.high - (first + 4.0 * spacing)) <= 1e-12
            return bounds_ok && sum(abs(tent_values - closed_tents)) <= 1e-12 && sum(abs(bin_values - closed_bins)) == 0.0 && sum(abs(tent_integrals - tent_areas)) <= 1e-12 && sum(abs(bin_integrals - bin_areas)) <= 1e-12
        _ =>
            return false

property "spaced triangles and boxes are the tent and FIR bases" [numbers=float64] forall (lag : Real in [-1/2, 1/8, 9/20, 1, 13/5], first : Real in [0, 1/4], spacing : Real in [1/4, 1/2]) =
    expect spaced_agrees(lag, first, spacing)
```

## Tests

The tests compare the bases with values that can be worked out by hand. The triangle with $p = 0.5$ and $e = 1$ has a unit peak, is zero on either side of its support, and has integral $e/2 = 0.5$ at its end. Two adjacent tents sum to one between their peaks, and the Erlang integral with shape 2 at one scale is $1 - 2/e$. The triangle and the composition tests compare exactly, and the tent and Erlang tests use an absolute tolerance of $10^{-12}$.

The composition test scales a triangle by three, delays a two-bin FIR basis by 0.5 s, and stacks them. It checks the bounds of the result, the order of its components, and their values and integrals at one lag each. The next test checks `finite_array` on an empty array, on large finite values, and on arrays that contain an infinity or a NaN. The last test checks the refusal of a kernel that does not vanish outside its bounds: a constant kernel on $[0, 1]$, whose integral is the lag, is refused, and a box on $[0, 1)$ is accepted.

```qvr
define triangle_example() : Bool !{} =
    let made <- triangle(0.5, 1.0)
    case made
        D.Err(_) =>
            return false
        D.Ok(b) =>
            let peak <- b.values(0.5)
            let before <- b.values(-0.1)
            let after <- b.values(1.1)
            let area <- b.integrals(1.0)
            return peak[0] == 1.0 && before[0] == 0.0 && after[0] == 0.0 && area[0] == 0.5

define tent_example() : Bool !{} =
    let made <- tents[7](0.1, 0.1)
    case made
        D.Err(_) =>
            return false
        D.Ok(b) =>
            let values <- b.values(0.35)
            return abs(values[2] + values[3] - 1.0) < 1e-12 && abs(sum(values) - 1.0) < 1e-12

define erlang_example() : Bool !{} =
    let gamma <- erlang(2, 1.0)
    case gamma
        D.Ok(g) =>
            let cumulative <- g.integrals(1.0)
            return abs(cumulative[0] - 0.26424111765711533) < 1e-12
        D.Err(_) =>
            return false

define composed_example() : Bool !{} =
    let pulse <- triangle(0.5, 1.0)
    let taps <- fir[2](0.0, 1.0)
    case (pulse, taps)
        (D.Ok(p), D.Ok(t)) =>
            let shifted <- delayed[2](t, 0.5)
            let enlarged <- scaled[1](p, 3.0)
            case (shifted, enlarged)
                (D.Ok(d), D.Ok(s)) =>
                    let combined <- stack[1, 2](s, d)
                    let values <- combined.values(0.5)
                    let areas <- combined.integrals(1.75)
                    return combined.low == 0.0 && combined.high == 2.5 && values[0] == 3.0 && values[1] == 1.0 && values[2] == 0.0 && areas[0] == 1.5 && areas[1] == 1.0 && areas[2] == 0.25
                _ =>
                    return false
        _ =>
            return false

define refuses_support_beyond_bounds() : Bool !{} =
    let constant <- basis[1, 2](constant_value, constant_integral, 0.0, 1.0, [0.25, 0.75], 1e-6)
    let truncated <- basis[1, 2](box_values, box_integrals, 0.0, 1.0, [0.25, 0.75], 1e-6)
    case (constant, truncated)
        (D.Err(InvalidParameters), D.Ok(_)) =>
            return true
        _ =>
            return false
where
    define constant_value(lag : Real) : Real[Fin 1] !{} =
        return [1.0]
    define constant_integral(lag : Real) : Real[Fin 1] !{} =
        return [lag]
    define box_values(lag : Real) : Real[Fin 1] !{} =
        let at <- box_value(0.0, 1.0, lag)
        return [at]
    define box_integrals(lag : Real) : Real[Fin 1] !{} =
        return [min(1.0, max(0.0, lag))]

define finite_arrays() : Bool !{} =
    let infinity <- Math.inf()
    let nan <- Math.nan()
    let empty = for j : Fin 0. 0.0
    let empty_ok <- finite_array[0](empty)
    let large_ok <- finite_array[3]([1e308, -1e308, -0.0])
    let infinite <- finite_array[2]([0.0, infinity])
    let undefined <- finite_array[2]([nan, 0.0])
    return empty_ok && large_ok && not infinite && not undefined

test "the triangle has a unit peak and the integral of its support" [numbers=float64] =
    expect triangle_example()

test "neighboring tents sum to one between their peaks" [numbers=float64] =
    expect tent_example()

test "the Erlang integral matches the incomplete gamma function" [numbers=float64] =
    expect erlang_example()

test "stacking retains scaled and delayed kernel components in order" [numbers=float64] =
    expect composed_example()

test "finite arrays exclude infinite and undefined entries" [numbers=float64] =
    expect finite_arrays()

test "a kernel that is nonzero beyond its bounds is refused" [numbers=float64] =
    expect refuses_support_beyond_bounds()
```


## Laws of the basis operations

`scaled` and `delayed` are actions on bases: scalings compose by multiplying their constants, delays compose by adding their shifts, and a scaling commutes with a delay. The property below checks the three laws on the values and integrals of an Erlang basis with shape 2 and scale 1.5. It ranges over four first constants, two second constants, three first shifts, two second shifts, and four lags (192 assignments), and it compares within $10^{-12}$ relative to the size of the values. It also checks that two delays in turn give the same lower bound as one delay by their sum.

```qvr
define evaluated(made : D.Result[Problem, Basis[1]], lag : Real) : Real[Fin 2] !{} =
    case made
        D.Ok(b) =>
            let at <- b.values(lag)
            let area <- b.integrals(lag)
            return [at[0], area[0]]
        D.Err(_) =>
            let undefined <- Math.nan()
            return [undefined, undefined]

define scaled_then(made : D.Result[Problem, Basis[1]], scale : Real) : D.Result[Problem, Basis[1]] !{} =
    case made
        D.Ok(b) =>
            scaled[1](b, scale)
        D.Err(problem) =>
            return D.Err(problem)

define delayed_then(made : D.Result[Problem, Basis[1]], shift : Real) : D.Result[Problem, Basis[1]] !{} =
    case made
        D.Ok(b) =>
            delayed[1](b, shift)
        D.Err(problem) =>
            return D.Err(problem)

define low_of(made : D.Result[Problem, Basis[1]]) : Real !{} =
    case made
        D.Ok(b) =>
            return b.low
        D.Err(_) =>
            let undefined <- Math.nan()
            return undefined

define action_laws(first : Real, second : Real, shift : Real, later : Real, lag : Real) : Bool !{} =
    let base <- erlang(2, 1.5)
    let twice_scaled <- scaled_then(base, first)
    let scaled_twice <- scaled_then(twice_scaled, second)
    let scaled_once <- scaled_then(base, first * second)
    let delayed_once <- delayed_then(base, shift)
    let delayed_twice <- delayed_then(delayed_once, later)
    let delayed_sum <- delayed_then(base, shift + later)
    let scale_then_delay <- delayed_then(twice_scaled, shift)
    let delay_then_scale <- scaled_then(delayed_once, first)
    let a <- evaluated(scaled_twice, lag)
    let b <- evaluated(scaled_once, lag)
    let c <- evaluated(delayed_twice, lag)
    let d <- evaluated(delayed_sum, lag)
    let e <- evaluated(scale_then_delay, lag)
    let f <- evaluated(delay_then_scale, lag)
    let low_twice <- low_of(delayed_twice)
    let low_sum <- low_of(delayed_sum)
    let size = 1.0 + sum(abs(a)) + sum(abs(c))
    return sum(abs(a - b)) <= 1e-12 * size && sum(abs(c - d)) <= 1e-12 * size && sum(abs(e - f)) <= 1e-12 * size && abs(low_twice - low_sum) <= 1e-12

property "scalings multiply, delays add, and a scaling commutes with a delay" [numbers=float64] forall (first : Real in [-2, 0, 1/3, 3], second : Real in [1/2, 5], shift : Real in [-1, 0, 7/4], later : Real in [1/4, 2], lag : Real in [-1, 1/2, 2, 6]) =
    expect action_laws(first, second, shift, later, lag)
```

## Package references

- de Boor, C. (1972). On calculating with B-splines. *Journal of Approximation Theory*, 6(1), 50–62. [doi:10.1016/0021-9045(72)90080-9](https://doi.org/10.1016/0021-9045(72)90080-9)
  Cited in [`convolution.splines`](convolution/splines.qvr.md).
- Shain, C., & Schuler, W. (2021). Continuous-time deconvolutional regression for psycholinguistic modeling. *Cognition*, 215, 104735. [doi:10.1016/j.cognition.2021.104735](https://doi.org/10.1016/j.cognition.2021.104735)
  Cited in [`convolution.encode`](convolution/encode.qvr.md).
- Van Loan, C. F. (1978). Computing integrals involving the matrix exponential. *IEEE Transactions on Automatic Control*, 23(3), 395–404. [doi:10.1109/TAC.1978.1101743](https://doi.org/10.1109/TAC.1978.1101743)
  Cited in [`convolution.linear`](convolution/linear.qvr.md).
