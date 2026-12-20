---
title: "Fourier bases"
description: "Harmonic lag bases on a window, with and without a Hann taper, and their integrals in closed form."
---

Harmonic kernels describe a response on a window of fixed duration without assuming where it peaks. This module gives a Fourier basis of a [lag basis](../convolution.qvr.md) type and a version tapered by the Hann window, whose integrals are again sums of harmonics.

## Fourier bases

On a window of duration $d$, `fourier` gives the constant function followed by pairs of sines and cosines,

$$1,\ \sin(\omega_1 \ell),\ \cos(\omega_1 \ell),\ \sin(\omega_2 \ell),\ \cos(\omega_2 \ell),\ \ldots, \qquad \omega_j = \frac{2\pi j}{d}.$$

A response that begins and ends at zero is better described with a taper. `hann_fourier` multiplies every component by the [Hann window](https://en.wikipedia.org/wiki/Hann_function) $\tfrac12(1 - \cos \omega_1 \ell)$. By the product formulas, a tapered harmonic is a sum of harmonics, as in

$$\tfrac12(1 - \cos \omega_1 \ell)\,\sin \omega_j \ell = \tfrac12 \sin \omega_j \ell - \tfrac14\big(\sin \omega_{j-1} \ell + \sin \omega_{j+1} \ell\big),$$

and likewise for the cosines, so its integral is a sum of the integrals of the untapered ones.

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

export define fourier[K : Nat](duration : Real) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    let indices = for k : Fin K. k
    let finite <- Math.finite(duration)
    if finite && duration > 0.0 && length(indices) > 0 then
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = duration})
    else
        return D.Err(Cv.InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        fourier_value[K](duration, lag)
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> harmonic_integral(k, duration, lag))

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

export define hann_fourier[K : Nat](duration : Real) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    let indices = for k : Fin K. k
    let finite <- Math.finite(duration)
    if finite && duration > 0.0 && length(indices) > 0 then
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = duration})
    else
        return D.Err(Cv.InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        if lag >= 0.0 && lag < duration then
            let row <- fourier_value[K](duration, lag)
            return row * (0.5 - 0.5 * cos(6.283185307179586 * lag / duration))
        else
            return for k : Fin K. 0.0
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> hann_integral(k, duration, lag))
```

## Tests

Over the whole window, the Hann taper integrates to $d/2$ and its product with the first cosine to $-d/4$. Its products with the first sine and with the second sine and cosine integrate to zero. The untapered basis is passed back through `basis` at five interior lags.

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
```
