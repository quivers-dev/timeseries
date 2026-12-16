# Distances between patterns

For a difference vector $d=x-y$ and positive-definite noise covariance
$S$, the squared Mahalanobis distance is $d^\top S^{-1}d$. The Euclidean
distance uses $S=I$. For independent partitions, the crossvalidated
distance uses the difference $d_1$ from one partition and $d_2$ from the
other, giving $d_1^\top S^{-1}d_2$. A single estimate of this quantity can be
negative, and identical noise-free partitions give the squared distance.

```qvr
export define euclidean_squared[Channel : Nat](x : Real[Fin Channel], y : Real[Fin Channel]) : Real !{} =
    let difference = x - y
    return sum(difference * difference)

export define mahalanobis_squared[Channel : Nat](
    x : Real[Fin Channel], y : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    let difference = x - y
    return sum(difference * solve(covariance, difference))

export define crossnobis[Channel : Nat](
    first : Real[Fin Channel], second : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real !{} =
    return sum(first * solve(covariance, second))
```

For $d=(2,3)$ and $S=\operatorname{diag}(2,3)$, the Euclidean squared
distance is 13 and the Mahalanobis squared distance is 5. Identical
partition differences give 5 in the crossvalidated calculation.

```qvr
define distances() : Bool !{} =
    let d = [2.0, 3.0]
    let zero = [0.0, 0.0]
    let covariance = [[2.0, 0.0], [0.0, 3.0]]
    let euclidean <- euclidean_squared[2](d, zero)
    let mahalanobis <- mahalanobis_squared[2](d, zero, covariance)
    let independent <- crossnobis[2](d, d, covariance)
    return euclidean == 13.0 && abs(mahalanobis - 5.0) < 1e-12 && abs(independent - 5.0) < 1e-12

test "noise-free partitions recover a known Mahalanobis distance" [numbers=float64] =
    expect distances()
```
