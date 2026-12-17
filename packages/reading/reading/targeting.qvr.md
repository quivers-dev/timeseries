# Targeting and landing

With a normally distributed sensory estimate centered at $x$ and prior
center $\mu$, the Gaussian posterior mean weights them by their
precisions. If the corresponding variances are $\sigma_s^2$ and
$\sigma_p^2$, the mean is
$(x\sigma_p^2+\mu\sigma_s^2)/(\sigma_p^2+\sigma_s^2)$.
A model can pass that mean to a landing distribution or retain the
posterior variance as another source of landing uncertainty.

```qvr
import std.math as M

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

## Activated targets

At target selection, word $i$ has weight $a_i^\gamma$. The field is
nonnegative. If no word is active, use a uniform distribution on the
offered targets. The uniform distribution also gives the boundary rule at
$\gamma=0$. A target has a Gaussian landing density with its mean and
standard deviation depending on the distance from launch to the word
center. The calibration vectors allow different range-error parameters
for different kinds of saccade. The observed location density sums over
the unobserved target, with the weights fixed at the time of selection.

```qvr
export define target_log_weights[Word : Nat](
    activation : Real[Fin Word], power : Real,
) : Real[Fin Word] !{} =
    let active = activation > 0.0
    let safe = select(active, activation, 1.0)
    let infinity <- M.inf()
    let impossible = -infinity
    if power == 0.0 || sum(real(active)) == 0.0 then
        return log_softmax(0.0 * safe)
    else
        return log_softmax(select(active, power * log(safe), impossible))

export define landing_log_density[Word : Nat](
    activation : Real[Fin Word], power : Real,
    centers : Real[Fin Word], launch : Real, observed : Real,
    shift_intercept : Real[Fin Word], shift_slope : Real[Fin Word],
    spread_intercept : Real[Fin Word], spread_slope : Real[Fin Word],
) : Real !{} =
    let log_weights <- target_log_weights[Word](activation, power)
    let distance = abs(centers - launch)
    let mean = centers + shift_intercept - shift_slope * distance
    let spread = spread_intercept + spread_slope * distance
    let standardized = (observed - mean) / spread
    return logsumexp(log_weights - 0.5 * standardized * standardized - log(spread)) - 0.9189385332046727
```
