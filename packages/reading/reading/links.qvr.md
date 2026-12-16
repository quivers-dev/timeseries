# Spillover and reader effects

A predictor at region $i$ can affect that region and later regions within
the same sentence. Give the sentence or trial identifier of each region,
in presentation order. Column $k$ of the design records the predictor
at $i-k$ if that region belongs to the same segment, and zero otherwise.
Column zero retains the current region's predictor.

```qvr
import std.quadrature as Q

export define lagged[Region : Nat, Lag : Nat](
    values : Real[Fin Region], segment : Int[Fin Region],
) : Real[Fin Region, Fin Lag] !{} =
    return for i : Fin Region, k : Fin Lag. select(int(i) >= int(k) && segment[i] == segment[max(0, int(i) - int(k))], values[max(0, int(i) - int(k))], 0.0)
```

A random reader intercept changes the probability assigned by a logistic
link. For a reader with no observations, integrate the probability over
the population intercept distribution. The caller gives the mean logit
and the fitted standard deviation of that intercept. The nine-point
Gauss–Hermite rule is the rule used in the Parser linking reading
benchmarks. It integrates over the probability of a response before
computing any subsequent likelihood.

```qvr
export define reader_probability(mean : Real, deviation : Real) : Real !{} =
    Q.logistic_normal_mean[9](mean, deviation)

export define reader_probabilities[Region : Nat](means : Real[Fin Region], deviation : Real) : Real[Fin Region] !{} =
    traverse(means, mean -> reader_probability(mean, deviation))

define segments_fixture() : Bool !{} =
    let actual <- lagged[4, 3]([2.0, 3.0, 5.0, 7.0], [0, 0, 1, 1])
    let expected = [[2.0, 0.0, 0.0], [3.0, 2.0, 0.0], [5.0, 0.0, 0.0], [7.0, 5.0, 0.0]]
    return sum(sum(abs(actual - expected))) == 0.0

test "a new segment starts with no prior predictors" [numbers=float64] =
    expect segments_fixture()

define reader_fixture() : Bool !{} =
    let centered <- reader_probability(0.0, 1.5)
    let degenerate <- reader_probabilities[2]([0.8, -0.8], 0.0)
    return abs(centered - 0.5) < 1e-12 && abs(degenerate[0] - sigmoid(0.8)) < 1e-12 && abs(degenerate[1] - sigmoid(-0.8)) < 1e-12

test "reader averaging preserves symmetry and recovers the fixed link at zero spread" [numbers=float64] =
    expect reader_fixture()
```
