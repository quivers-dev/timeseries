---
title: "Fourier bases"
description: "Harmonic lag bases on a window, with and without a Hann taper, and their integrals in closed form."
---

A response on a window of fixed duration can be described without an assumption about where it peaks. Harmonic kernels make no such assumption, and this module gives a Fourier [lag basis](../convolution.qvr.md) and a version tapered by the Hann window, whose integrals are again sums of harmonics.

## Fourier bases

On a window of duration $d$ seconds, `fourier` gives the constant function followed by pairs of sines and cosines,

$$1,\ \sin(\omega_1 \ell),\ \cos(\omega_1 \ell),\ \sin(\omega_2 \ell),\ \cos(\omega_2 \ell),\ \ldots, \qquad \omega_j = \frac{2\pi j}{d},$$

for $0 \leq \ell < d$, and zero at every other lag. The basis has the first $K$ of these functions, so an even $K$ ends on a sine without its cosine. The integrals from zero are $\ell$ for the constant, $(1 - \cos \omega_j \ell)/\omega_j$ for a sine and $\sin(\omega_j \ell)/\omega_j$ for a cosine, with $\ell$ clamped to $[0, d]$.

A response that begins and ends at zero is better described with a taper. `hann_fourier` multiplies every component by the [Hann window](https://en.wikipedia.org/wiki/Hann_function) $\tfrac12(1 - \cos \omega_1 \ell)$. By the product formulas, a tapered harmonic is a sum of harmonics, as in

$$\tfrac12(1 - \cos \omega_1 \ell)\,\sin \omega_j \ell = \tfrac12 \sin \omega_j \ell - \tfrac14\big(\sin \omega_{j-1} \ell + \sin \omega_{j+1} \ell\big),$$

and likewise for the cosines, so its integral is a sum of the integrals of the untapered ones. For $j = 1$ the lower neighbor is $\sin \omega_0 \ell = 0$ in the first case and the constant in the second.

Both constructors return a basis with the bounds $0$ and $d$. They return `InvalidParameters` when $d$ is not finite and positive or when $K = 0$. `fourier_value` evaluates the untapered components at one lag without these checks.

```qvr
import convolution as Cv
import std.data as D
import std.math as Math

define frequency(component : Int, duration : Real) : Real !{} =
    return 6.283185307179586 * floor(real(component + 1) / 2.0) / duration

define harmonic(component : Int, duration : Real, lag : Real) : Real !{} =
    if lag < 0.0 || lag >= duration then
        return 0.0
    else
        if component == 0 then
            return 1.0
        else
            let w <- frequency(component, duration)
            return select(component % 2 == 1, sin(w * lag), cos(w * lag))

define harmonic_integral(component : Int, duration : Real, lag : Real) : Real !{} =
    let t = min(duration, max(0.0, lag))
    if component == 0 then
        return t
    else
        let w <- frequency(component, duration)
        let half = sin(0.5 * w * t)
        return select(component % 2 == 1, 2.0 * half * half / w, sin(w * t) / w)

export define fourier_value[K : Nat](duration : Real, lag : Real) : Real[Fin K] !{} =
    let indices = for k : Fin K. k
    traverse(indices, k -> harmonic(k, duration, lag))

define window_valid(duration : Real) : Bool !{} =
    let finite <- Math.finite(duration)
    return finite && duration > 0.0

export module Harmonics : Cv.ComponentFamily
    export family Parameters : Type = {duration : Real}
    export define valid(p : Parameters) : Bool !{} =
        window_valid(p.duration)
    export define value(p : Parameters, component : Int, lag : Real) : Real !{} =
        harmonic(component, p.duration, lag)
    export define integral(p : Parameters, component : Int, lag : Real) : Real !{} =
        harmonic_integral(component, p.duration, lag)
    export define low(p : Parameters, count : Int) : Real !{} =
        return 0.0
    export define high(p : Parameters, count : Int) : Real !{} =
        return p.duration

export define fourier[K : Nat](duration : Real) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    let p : Harmonics.Parameters = {duration = duration}
    Cv.components[K](Harmonics, p)

define hann_integral(component : Int, duration : Real, lag : Real) : Real !{} =
    let base <- harmonic_integral(component, duration, lag)
    if component == 0 then
        let cosine <- harmonic_integral(2, duration, lag)
        return 0.5 * (base - cosine)
    else
        let upper <- harmonic_integral(component + 2, duration, lag)
        if component == 1 then
            return 0.5 * base - 0.25 * upper
        else
            let lower <- harmonic_integral(component - 2, duration, lag)
            return 0.5 * base - 0.25 * (lower + upper)

export module TaperedHarmonics : Cv.ComponentFamily
    export family Parameters : Type = {duration : Real}
    export define valid(p : Parameters) : Bool !{} =
        window_valid(p.duration)
    export define value(p : Parameters, component : Int, lag : Real) : Real !{} =
        let at <- harmonic(component, p.duration, lag)
        return at * (0.5 - 0.5 * cos(6.283185307179586 * lag / p.duration))
    export define integral(p : Parameters, component : Int, lag : Real) : Real !{} =
        hann_integral(component, p.duration, lag)
    export define low(p : Parameters, count : Int) : Real !{} =
        return 0.0
    export define high(p : Parameters, count : Int) : Real !{} =
        return p.duration

export define hann_fourier[K : Nat](duration : Real) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    let p : TaperedHarmonics.Parameters = {duration = duration}
    Cv.components[K](TaperedHarmonics, p)
```

## Tests

The first test uses a tapered basis with five components on a window of $d = 4$. At $\ell = 1$ the taper is $1/2$, so the constant and the first sine take the value $1/2$ and the first cosine is zero. Over the whole window, the Hann taper integrates to $d/2$ and its product with the first cosine to $-d/4$, while its products with the first sine and with the second sine and cosine integrate to zero. The test requires these values to within $10^{-12}$, and an integral of exactly zero before the window.

The second test passes the untapered basis with three components back through `basis`, which requires a centered difference of each integral to agree with its kernel to within $10^{-6}$ at five interior lags. The first test checks the tapered integrals only at the ends of the window, where every untapered integral of a sine or cosine vanishes, and so it constrains the coefficients of their constant terms alone. The third test passes a tapered basis of five components on a window of 4 s through `basis` at five interior lags, which checks the remaining coefficients against the kernels.

```qvr
define derivatives[K : Nat](made : D.Result[Cv.Problem, Cv.Basis[K]], checkpoints : Real[Fin 5]) : Bool !{} =
    case made
        D.Err(_) =>
            return false
        D.Ok(constructed) =>
            let checked <- Cv.basis[K, 5](constructed.values, constructed.integrals, constructed.low, constructed.high, checkpoints, 1e-6)
            case checked
                D.Ok(_) =>
                    return true
                D.Err(_) =>
                    return false

define hann_fixture() : Bool !{} =
    let candidate <- hann_fourier[5](4.0)
    case candidate
        D.Ok(tapered) =>
            let quarter <- tapered.values(1.0)
            let area <- tapered.integrals(5.0)
            let before <- tapered.integrals(-1.0)
            return abs(quarter[0] - 0.5) < 1e-12 && abs(quarter[1] - 0.5) < 1e-12 && abs(quarter[2]) < 1e-12 && sum(abs(area - [2.0, 0.0, -1.0, 0.0, 0.0])) < 1e-12 && sum(abs(before)) == 0.0
        D.Err(_) =>
            return false

define periodic_derivatives() : Bool !{} =
    let periodic_basis <- fourier[3](1.0)
    derivatives[3](periodic_basis, [0.11, 0.23, 0.36, 0.61, 0.83])

test "Hann-tapered harmonics give the integrated first cosine and constant" [numbers=float64] =
    expect hann_fixture()

test "the harmonic integrals differentiate to their kernels at five interior lags" [numbers=float64] =
    expect periodic_derivatives()

define tapered_derivatives() : Bool !{} =
    let tapered_basis <- hann_fourier[5](4.0)
    derivatives[5](tapered_basis, [0.3, 1.1, 1.9, 2.7, 3.6])

test "the tapered integrals differentiate to their kernels at five interior lags" [numbers=float64] =
    expect tapered_derivatives()
```
