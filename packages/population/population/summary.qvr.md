# Combining estimates with known variances

Let $b_i$ be a participant estimate with sampling variance $v_i$.
If the population has mean $\mu$ and variance $\tau^2$, the marginal
variance of $b_i$ is $v_i+\tau^2$. The estimate of $\mu$ for fixed
$\tau^2$ weights each $b_i$ by precision $w_i=1/(v_i+\tau^2)$. Its
variance is $1/\sum_i w_i$. At $\tau^2=0$, this recovers the fixed
population estimate from known variances.

```qvr
export record Summary {mean : Real, variance : Real}

export define summary[Subject : Nat](
    estimates : Real[Fin Subject], variance : Real[Fin Subject],
    between_variance : Real,
) : Summary !{} =
    let precision = 1.0 / (variance + between_variance)
    let total = sum(precision)
    return {mean = sum(precision * estimates) / total, variance = 1.0 / total}

export define subject_mean(
    estimate : Real, variance : Real, population_mean : Real, between_variance : Real,
) : Real !{} =
    return population_mean + between_variance / (variance + between_variance) * (estimate - population_mean)
```

Estimates 2 and 4 with variances 1 and 3 give summary mean 2.5 and variance
0.75 when the between-subject variance is zero. An individual estimate of
4 with unit variance and a population mean of 2 with unit variance gives
a conditional mean of 3.

```qvr
define pooling_example() : Bool !{} =
    let combined <- summary[2]([2.0, 4.0], [1.0, 3.0], 0.0)
    let subject <- subject_mean(4.0, 1.0, 2.0, 1.0)
    return abs(combined.mean - 2.5) < 1e-12 && abs(combined.variance - 0.75) < 1e-12 && subject == 3.0

test "known sampling variances determine the partial pooling weights" [numbers=float64] =
    expect pooling_example()
```
