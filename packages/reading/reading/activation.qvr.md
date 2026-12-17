# Visual processing and activation

The character processing field has an inverted-parabolic profile within
its left and right extents. The integral over the two halves is one. The
word rate sums the processing at its character positions and divides by
the word length raised to the length exponent. Use a mask for unused slots
in a padded character table and give each word at least one character.

A frequency-dependent activation ceiling scales the baseline by the
word’s log frequency relative to the greatest log frequency. Foveal
inhibition divides the timer rate by $1+h a/\alpha$, with $a$ the
current foveal activation, $h$ its inhibition, and $\alpha$ the baseline.

```qvr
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
```
