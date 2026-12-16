# Correlations of aligned measurements

For two observations of an aligned time course, Pearson correlation is the
inner product of their centered series divided by the product of their
norms. A constant time course has no defined correlation. For a
leave-one-out correlation, average the other participants on the same
time axis before applying the same calculation.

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
