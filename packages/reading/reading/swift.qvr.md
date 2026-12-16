# Word activation and saccades in SWIFT

A timed SWIFT history records the activation field when a labile program
becomes non-labile. It also records the launch position and the times at
which the process changes state. This module gives the processing rates,
the location density given the field at selection, and the complete-data
density of a jump between successive latent states. Integrating a scanpath
likelihood requires a law over the unobserved histories. Seelig et al.
combine a pseudo-marginal spatial calculation with a density approximation
for fixation durations. [Seelig et al. (2020, §§2–3)](https://doi.org/10.1016/j.jmp.2019.102313)

## Parallel processing and the saccade timer

The character processing field has an inverted-parabolic profile within
its left and right extents. The integral over the two halves is one. The
word rate sums the processing at its character positions and divides by
the word length raised to the length exponent. Use a mask for unused slots
in a padded character table and give each word at least one character.

Foveal inhibition divides the jump rate of the saccade timer by
$1+h a/\alpha$, with $a$ the current foveal activation. With the other
state variables fixed, the next event is a race of exponential clocks. If
their current rates are $r_j$, the joint log density of event $j$ after
elapsed time $u$ is $\log r_j-u\sum_k r_k$. Inactive clocks have rate zero.
The same conditional factor applies at each step of a complete path when
the rates stay fixed between jumps.

```qvr
import std.math as M

export define character_rate(
    eccentricity : Real, left : Real, right : Real,
) : Real !{} =
    let width = select(eccentricity < 0.0, left, right)
    let relative = eccentricity / width
    return 1.5 * max(0.0, 1.0 - relative * relative) / (left + right)

export define word_rates[Word : Nat, Letter : Nat](
    characters : Real[Fin Word, Fin Letter], present : Bool[Fin Word, Fin Letter],
    gaze : Real, left : Real, right : Real, length_exponent : Real,
) : Real[Fin Word] !{} =
    let eccentricity = characters - gaze
    let width = select(eccentricity < 0.0, left, right)
    let relative = eccentricity / width
    let profile = 1.5 * max(0.0, 1.0 - relative * relative) / (left + right)
    return sum(select(present, profile, 0.0), axis=1) / pow(sum(real(present), axis=1), length_exponent)

export define activation_ceiling[Word : Nat](
    log_frequency : Real[Fin Word], max_log_frequency : Real,
    baseline : Real, slope : Real,
) : Real[Fin Word] !{} =
    return baseline * (1.0 - slope * log_frequency / max_log_frequency)

export define timer_rate(
    steps : Int, mean_uninhibited : Real, activation : Real, baseline : Real, inhibition : Real,
) : Real !{} =
    return real(steps) / mean_uninhibited / (1.0 + inhibition * activation / baseline)

export define jump_score[Event : Nat](
    rates : Real[Fin Event], elapsed : Real, event : Int,
) : Real !{} =
    let infinity <- M.inf()
    let impossible = -infinity
    if event < 0 || event >= length(rates) || elapsed < 0.0 then
        return impossible
    else
        let rate = rates[event]
        if rate <= 0.0 then
            return impossible
        else
            return log(rate) - elapsed * sum(rates)
```

## Target selection and landing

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

With activations $(1,2,0)$ and exponent one, the target masses are
$(1/3,2/3,0)$. A fixation halfway between two equal unit-scale landing
means has the same density under either intended target.

```qvr
define swift_fixture() : Bool !{} =
    let log_targets <- target_log_weights[3]([1.0, 2.0, 0.0], 1.0)
    let landing <- landing_log_density[2]([1.0, 2.0], 1.0, [0.0, 2.0], 0.0, 1.0, [0.0, 0.0], [0.0, 0.0], [1.0, 1.0], [0.0, 0.0])
    let jump <- jump_score[3]([2.0, 3.0, 0.0], 0.7, 1)
    let stopped <- jump_score[3]([2.0, 3.0, 0.0], 0.7, 2)
    return sum(abs(exp(log_targets) - [1.0 / 3.0, 2.0 / 3.0, 0.0])) < 1e-12 && abs(landing + 1.4189385332046727) < 1e-12 && abs(jump - log(3.0) + 3.5) < 1e-12 && exp(stopped) == 0.0

test "a conditional field gives normalized targets and the complete-path jump score" [numbers=float64] =
    expect swift_fixture()

test "a letter outside the processing field contributes no rate" [numbers=float64] =
    expect character_rate(-3.0, 2.0, 4.0) == 0.0 within 1e-15

test "the processing field has its declared foveal rate" [numbers=float64] =
    expect character_rate(0.0, 2.0, 4.0) == 0.25 within 1e-12

define padded_word_fixture() : Bool !{} =
    let positions = [[0.0, 1.0, 3.0], [-2.0, -1.0, 0.0]]
    let present = [[true, true, false], [true, true, true]]
    let rates <- word_rates[2, 3](positions, present, 0.0, 2.0, 4.0, 1.0)
    return sum(abs(rates - [0.2421875, 0.14583333333333334])) < 1e-12

test "padding does not enter the word-length correction" [numbers=float64] =
    expect padded_word_fixture()

test "foveal inhibition slows the timer rate" [numbers=float64] =
    expect timer_rate(15, 250.0, 50.0, 50.0, 0.5) == 0.04 within 1e-12
```
