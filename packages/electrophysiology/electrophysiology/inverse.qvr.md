# Gaussian source reconstruction

Let $F$ have a row per source and a column per channel. A source vector
has zero prior mean and covariance $Q$. The measurement covariance is
$V=F^\top QF+R$, with $R$ the noise covariance. The posterior mean of a
source given measurement $y$ is $QFV^{-1}y$, and the posterior covariance
is $Q-QFV^{-1}F^\top Q$. An isotropic $Q$ gives the Gaussian
minimum-norm solution. Structured prior covariances can weight depth,
orientations, or connected parts of the source space.

```qvr
export define posterior_mean[Source : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Channel], source_prior : Real[Fin Source, Fin Source],
    noise : Real[Fin Channel, Fin Channel], observed : Real[Fin Channel],
) : Real[Fin Source] !{} =
    let cross = matmul(source_prior, field)
    let covariance = matmul(transpose(field), cross) + noise
    return matmul(cross, solve(covariance, observed))

export define posterior_covariance[Source : Nat, Channel : Nat](
    field : Real[Fin Source, Fin Channel], source_prior : Real[Fin Source, Fin Source],
    noise : Real[Fin Channel, Fin Channel],
) : Real[Fin Source, Fin Source] !{} =
    let cross = matmul(source_prior, field)
    let covariance = matmul(transpose(field), cross) + noise
    return source_prior - matmul(cross, solve(covariance, transpose(cross)))
```

For one source and one channel, let $F=2$, $Q=R=1$ and $y=3$.
The posterior mean is $6/5$ and the posterior variance is $1/5$.

```qvr
define source_fixture() : Bool !{} =
    let mean <- posterior_mean[1, 1]([[2.0]], [[1.0]], [[1.0]], [3.0])
    let covariance <- posterior_covariance[1, 1]([[2.0]], [[1.0]], [[1.0]])
    return abs(mean[0] - 1.2) < 1e-12 && abs(covariance[0, 0] - 0.2) < 1e-12

test "source reconstruction matches the scalar Gaussian posterior" [numbers=float64] =
    expect source_fixture()
```
