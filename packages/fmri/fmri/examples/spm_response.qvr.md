# SPM12 response parameters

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


define canonical_integral(lag : Real) : Real !{} =
    let peak <- Response.erlang_cdf[5](lag)
    let undershoot <- Response.erlang_cdf[15](lag)
    return peak - undershoot / 6.0

define spm_canonical() : Response.GammaDifference.Parameters !{} =
    return {peak_delay = 6.0, undershoot_delay = 16.0, peak_dispersion = 1.0, undershoot_dispersion = 1.0, ratio = 6.0, onset = 0.0}

define spm_continuous_perturbations() : Response.GammaPerturbations.Parameters !{} =
    let reference <- spm_canonical()
    return {reference = reference, onset_step = 1.0, dispersion_step = 0.01}
```

The canonical density at lag five is approximately $0.17544116219546388$.
Its integral is approximately $0.3840278437932944$ at that lag and
$0.8334433170882383$ at lag 32. The parameterized response at the same
shape and scale agrees with both values.

```qvr
define canonical_values() : Bool !{} =
    let canonical <- spm_canonical()
    let p <- Response.GammaDifference.values(canonical, 5.0)
    let integral <- Response.GammaDifference.integrals(canonical, 5.0)
    let h <- canonical_density(5.0)
    let early <- canonical_integral(5.0)
    let late <- canonical_integral(32.0)
    let value <- Response.double_gamma(canonical, 5.0)
    let area <- Response.double_gamma_integral(canonical, 5.0)
    return abs(value - h) < 1e-12 && abs(area - early) < 1e-12 && abs(h - 0.17544116219546388) < 1e-12 && abs(early - 0.3840278437932944) < 1e-12 && abs(late - 0.8334433170882383) < 1e-12 && abs(sum(p) - h) < 1e-12 && abs(sum(integral) - early) < 1e-12

test "the double-gamma density and integral agree with the gamma basis" [numbers=float64] =
    expect canonical_values()
    expect canonical_density(0.0) == 0.0 within 0.0
    expect canonical_density(-1.0) == 0.0 within 0.0
    expect canonical_density(12.0) > 0.0
    expect canonical_density(12.1) < 0.0
```


The onset column at lag five seconds compares the canonical responses at
lags five and four seconds. The three integrals differentiate to their
respective lag kernels on a smooth part of the response.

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
    let onset_column = sum(value * at_onset)
    return valid && abs(onset_column - (h - shifted)) < 1e-12 && sum(abs((after - before) / 0.0002 - value)) < 1e-8

test "the continuous onset and dispersion columns integrate the lag kernels" [numbers=float64] =
    expect perturbation_example()
```
