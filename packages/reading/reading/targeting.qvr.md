# Estimating a landing amplitude

With a normally distributed sensory estimate centered at $x$ and prior
center $\mu$, the Gaussian posterior mean weights them by their
precisions. If the corresponding variances are $\sigma_s^2$ and
$\sigma_p^2$, the mean is
$(x\sigma_p^2+\mu\sigma_s^2)/(\sigma_p^2+\sigma_s^2)$.
A model can pass that mean to a landing distribution or retain the
posterior variance as another source of landing uncertainty.

```qvr
export define bayesian_amplitude(
    sensory : Real, sensory_variance : Real, prior : Real, prior_variance : Real,
) : Real !{} =
    return (sensory * prior_variance + prior * sensory_variance) / (sensory_variance + prior_variance)

export define launch_bias(
    nominal : Real, launch_distance : Real, reference_distance : Real, slope : Real,
) : Real !{} =
    return nominal + slope * (launch_distance - reference_distance)

test "equal precision weights both landing estimates equally" [numbers=float64] =
    expect bayesian_amplitude(2.0, 1.0, 4.0, 1.0) == 3.0 within 1e-12
```
