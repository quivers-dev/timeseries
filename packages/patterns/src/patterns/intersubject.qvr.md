---
title: "Correlations of aligned measurements"
description: "Pearson correlation between two participants' responses to the same stimulus, as used in leave-one-out intersubject correlation analysis."
---

Part of a response is driven by the stimulus even when there is no model of the stimulus from which to predict it. When people watch the same film, [Hasson et al. (2004, p. 1634)](https://doi.org/10.1126/science.1089506) use one person's response to predict another's, an analysis known as intersubject correlation. Activity that follows the stimulus is shared between people, while activity unrelated to it is not.

For two series $x$ and $y$ on the same time axis, the intersubject correlation is the Pearson correlation

$$r = \frac{\sum_t (x_t - \bar x)(y_t - \bar y)}{\sqrt{\sum_t (x_t - \bar x)^2\, \sum_t (y_t - \bar y)^2}}.$$

In the leave-one-out version of the analysis, $y$ is the average of the other participants' series, which the client computes before the call.

`correlation[Time](first, second)` returns `Some(r)` when the denominator is positive and `None` otherwise, which is the case when either series is constant. The function has the empty effect row, and the type checker establishes that the two series have the same length. It assumes that they are already aligned sample by sample.

The function returns only the coefficient. Successive values of a brain recording are not independent, and so the usual test of a correlation, which assumes that they are, does not apply to $r$.

The block below defines the function and a test. The test expects a correlation of exactly one between the series $(1, 2, 3)$ and itself, and `None` when the second series is the constant $(2, 2, 2)$. To within $10^{-12}$, it also expects $1/2$ with $(1, 3, 2)$ and $-1$ with the reversed series $(3, 2, 1)$.

```qvr
import std.data as D

export define correlation[Time : Nat](
    first : Real[Fin Time], second : Real[Fin Time],
) : D.Option[Real] !{} =
    let left = first - mean(first)
    let right = second - mean(second)
    let denominator = sqrt(sum(left * left) * sum(right * right))
    if denominator > 0.0 then
        return D.Some(sum(left * right) / denominator)
    else
        return D.None

define correlation_fixture() : Bool !{} =
    let same <- correlation[3]([1.0, 2.0, 3.0], [1.0, 2.0, 3.0])
    let constant <- correlation[3]([1.0, 2.0, 3.0], [2.0, 2.0, 2.0])
    let half <- correlation[3]([1.0, 2.0, 3.0], [1.0, 3.0, 2.0])
    let reversed <- correlation[3]([1.0, 2.0, 3.0], [3.0, 2.0, 1.0])
    case (same, constant, half, reversed)
        (D.Some(score), D.None, D.Some(partial), D.Some(opposite)) =>
            return score == 1.0 && abs(partial - 0.5) <= 1e-12 && abs(opposite + 1.0) <= 1e-12
        _ =>
            return false

test "a response correlates one with itself, one half with a permutation and minus one with its reversal, and not at all with a constant" [numbers=float64] =
    expect correlation_fixture()
```

A correlation lies between $-1$ and $1$, it does not change when either response is multiplied by a positive number or shifted by a constant, and it changes sign when one response is multiplied by a negative number. The property below checks the three statements in floating point on 80 generated pairs of four-sample responses, with the second response multiplied by a generated factor of at least one, or by its negative, and shifted by a generated constant. It allows $|r|$ to exceed one by $10^{-12}$ and the correlations to differ from $r$ and $-r$ by $10^{-9}$.

The property also requires that the three calls agree on whether a correlation exists. A constant response thus remains without a correlation after the change, since its centered values stay zero.

```qvr
define affine_invariant(first : Real[Fin 4], second : Real[Fin 4], scale : Real, shift : Real) : Bool !{} =
    let positive_scale = abs(scale) + 1.0
    let original <- correlation[4](first, second)
    let moved = positive_scale * second + shift
    let changed <- correlation[4](first, moved)
    let flipped <- correlation[4](first, shift - positive_scale * second)
    case (original, changed, flipped)
        (D.Some(r), D.Some(s), D.Some(f)) =>
            return abs(r) <= 1.0 + 1e-12 && abs(r - s) <= 1e-9 && abs(r + f) <= 1e-9
        (D.None, D.None, D.None) =>
            return true
        _ =>
            return false

property "a correlation is bounded, unchanged by a positive affine change of one response and negated by a negative one" [numbers=float64, cases=80, seed=29] forall (first : Real[Fin 4], second : Real[Fin 4], scale : Real, shift : Real) =
    expect affine_invariant(first, second, scale, shift)
```

## References

- Hasson, U., Nir, Y., Levy, I., Fuhrmann, G., & Malach, R. (2004). Intersubject synchronization of cortical activity during natural vision. *Science*, 303(5664), 1634–1640. [doi:10.1126/science.1089506](https://doi.org/10.1126/science.1089506)
