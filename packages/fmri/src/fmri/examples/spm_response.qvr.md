---
title: "The SPM12 response"
description: "Sets the SPM12 double-gamma parameters and checks the response, its integral, and its onset and dispersion columns."
---

This example states the default hemodynamic response of SPM12 with the definitions of this package. SPM12 uses a [double-gamma function](../response.qvr.md#the-double-gamma-response) with delays of 6 and 16 seconds, dispersions of 1 second, a ratio of 6, and an onset of zero ([`spm_hrf.m`](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_hrf.m), revision 7771). With unit dispersions the two shapes are the integers 6 and 16, and the response is

$$h(\ell) = \frac{\ell^5 e^{-\ell}}{5!} - \frac{1}{6} \cdot \frac{\ell^{15} e^{-\ell}}{15!}.$$

This example sets these parameters and compares the general implementation with the formula. SPM12 divides its sampled response by its sum, so its values differ from $h$ by a constant factor that depends on the sampling.

The code below writes $h$ directly, and then gives the same response as parameters of `GammaDifference` and of `GammaPerturbations` with the SPM12 steps of 1 and 0.01 seconds.

```qvr
import fmri.response as Response

# Difference of gamma densities with shapes 6 and 16, unit scale, and an undershoot of 1/6.
# Its lag is in seconds. Fit an amplitude separately or pass a study-specific HRF.
define canonical_density(lag : Real) : Real !{} =
    if lag > 0.0 then
        let ln = log(lag)
        let peak = exp(5.0 * ln - lag - log(120.0))
        let undershoot = exp(15.0 * ln - lag - log(1307674368000.0))
        return peak - undershoot / 6.0
    else
        return 0.0

define spm_canonical() : Response.GammaDifference.Parameters !{} =
    return {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.0}

define spm_continuous_perturbations() : Response.GammaPerturbations.Parameters !{} =
    let reference <- spm_canonical()
    return {reference = reference, onset_step = 1.0, dispersion_step = 0.01}
```

## Values

At five seconds, $h$ is about $0.1754$ and its integral is about $0.3840$. By 32 seconds, the integral is about $0.8334$, close to its limit of $1 - 1/6$. The response crosses zero between 12 and 12.1 seconds.

The test checks that `GammaDifference` agrees with the direct formula at five seconds, and that the formula there and the integrals of `GammaDifference` at 5 and 32 seconds take the three values above, each to within $10^{-12}$. The host check `checks/test_response_values.py` computes the density from its closed form and the two integrals from the finite sums of the Erlang distribution function, without `gammainc`. The test also checks that the direct formula is zero at and before a lag of zero, positive at 12 seconds, and negative at 12.1 seconds.

```qvr
define canonical_values() : Bool !{} =
    let canonical <- spm_canonical()
    let p <- Response.GammaDifference.values(canonical, 5.0)
    let early <- Response.GammaDifference.integrals(canonical, 5.0)
    let late <- Response.GammaDifference.integrals(canonical, 32.0)
    let h <- canonical_density(5.0)
    return abs(h - 0.17544116219546388) < 1e-12 && abs(sum(p) - h) < 1e-12 && abs(sum(early) - 0.3840278437932944) < 1e-12 && abs(sum(late) - 0.8334433170882383) < 1e-12

test "the double-gamma density and integral agree with the gamma basis" [numbers=float64] =
    expect canonical_values()
    expect canonical_density(0.0) == 0.0 within 0.0
    expect canonical_density(-1.0) == 0.0 within 0.0
    expect canonical_density(12.0) > 0.0
    expect canonical_density(12.1) < 0.0
```

## Onset and dispersion columns

With a step of one second, the onset column at a lag of 5 seconds is $h(5) - h(4)$, which the test checks to within $10^{-12}$. It checks the dispersion column at the same lag, to the same tolerance, against the value that `checks/test_response_values.py` computes. The test also compares each of the three columns of values with a central difference of the corresponding column of integrals over $2 \times 10^{-4}$ seconds, requiring the absolute errors to sum to less than $10^{-8}$. This comparison illustrates, at one lag, that `integrals` is the integral of `values`.

```qvr
define perturbation_example() : Bool !{} =
    let p <- spm_continuous_perturbations()
    let valid <- Response.GammaPerturbations.valid(p)
    let value <- Response.GammaPerturbations.values(p, 5.0)
    let before <- Response.GammaPerturbations.integrals(p, 5.0 - 1e-4)
    let after <- Response.GammaPerturbations.integrals(p, 5.0 + 1e-4)
    let h <- canonical_density(5.0)
    let shifted <- canonical_density(4.0)
    let at_onset : Real[Response.GammaPerturbations.Component] = [0.0, 1.0, 0.0]
    let at_dispersion : Real[Response.GammaPerturbations.Component] = [0.0, 0.0, 1.0]
    let onset_column = sum(value * at_onset)
    return valid && abs(onset_column - (h - shifted)) < 1e-12 && abs(sum(value * at_dispersion) - 0.07325651876353145) < 1e-12 && sum(abs((after - before) / 0.0002 - value)) < 1e-8

test "the continuous onset and dispersion columns integrate the lag kernels" [numbers=float64] =
    expect perturbation_example()
```
