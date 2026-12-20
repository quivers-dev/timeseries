---
title: "Correlations of aligned measurements"
description: "Pearson correlation between two participants' responses to the same stimulus, as used in leave-one-out intersubject correlation analysis."
---

When people watch the same film or listen to the same story, the experimenter may have no model of the stimulus from which to predict the response. [Hasson et al. (2004)](https://doi.org/10.1126/science.1089506) use one person's response to predict another's. Activity that follows the stimulus is shared, while activity unrelated to it is not.

For two series $x$ and $y$ on the same time axis, the intersubject correlation is

$$r = \frac{\sum_t (x_t - \bar x)(y_t - \bar y)}{\sqrt{\sum_t (x_t - \bar x)^2\, \sum_t (y_t - \bar y)^2}}.$$

In the leave-one-out version, $y$ is the average of the other participants' series. `correlation` returns `None` if either series is constant. Successive values of a brain recording are not independent, so the usual test of a correlation, which assumes that they are, does not apply to $r$.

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
    case (same, constant)
        (D.Some(score), D.None) =>
            return score == 1.0
        _ =>
            return false

test "identical nonconstant responses correlate perfectly" [numbers=float64] =
    expect correlation_fixture()
```

A correlation lies between $-1$ and $1$, and it does not change when either response is multiplied by a positive number or shifted by a constant. The property checks both in floating point on drawn responses of four samples. A constant response remains without a correlation after the change, since its centered values stay zero.

```qvr
define affine_invariant(first : Real[Fin 4], second : Real[Fin 4], scale : Real, shift : Real) : Bool !{} =
    let positive_scale = abs(scale) + 1.0
    let original <- correlation[4](first, second)
    let moved = positive_scale * second + shift
    let changed <- correlation[4](first, moved)
    case (original, changed)
        (D.Some(r), D.Some(s)) =>
            return abs(r) <= 1.0 + 1e-12 && abs(r - s) <= 1e-9
        (D.None, D.None) =>
            return true
        _ =>
            return false

property "a correlation is bounded and unchanged by a positive affine change of one response" [numbers=float64, cases=80, seed=29] forall (first : Real[Fin 4], second : Real[Fin 4], scale : Real, shift : Real) =
    expect affine_invariant(first, second, scale, shift)
```

## References

- Hasson, U., Nir, Y., Levy, I., Fuhrmann, G., & Malach, R. (2004). Intersubject synchronization of cortical activity during natural vision. *Science*, 303(5664), 1634–1640. [doi:10.1126/science.1089506](https://doi.org/10.1126/science.1089506)
