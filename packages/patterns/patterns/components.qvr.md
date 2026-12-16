# Pattern component covariances

Let $u$ be a latent pattern with covariance $G$ and let $Z$ be its design.
With noise covariance $N$, a centered observation has marginal covariance
$V=ZGZ^\top+N$. The log density includes the quadratic form
$y^\top V^{-1}y$ and the volume term $\log\det V$. Passing $G=0$ recovers
the noise-only model.

```qvr
export define marginal_covariance[Observation : Nat, Component : Nat](
    design : Real[Fin Observation, Fin Component],
    components : Real[Fin Component, Fin Component],
    noise : Real[Fin Observation, Fin Observation],
) : Real[Fin Observation, Fin Observation] !{} =
    return matmul(matmul(design, components), transpose(design)) + noise

export define marginal_score[Observation : Nat, Component : Nat](
    centered : Real[Fin Observation],
    design : Real[Fin Observation, Fin Component],
    components : Real[Fin Component, Fin Component],
    noise : Real[Fin Observation, Fin Observation],
) : Real !{} =
    let covariance <- marginal_covariance[Observation, Component](design, components, noise)
    let constants = 0.0 * centered + 0.9189385332046727
    return 0.0 - sum(constants) - 0.5 * (logdet_pd(covariance) + sum(centered * solve(covariance, centered)))
```

Suppose $N=I$, $G=0$, and the observation is 1. The score is
$-\frac12\log(2\pi)-\frac12$, the standard normal density at 1.

```qvr
define noise_fixture() : Real !{} =
    let score <- marginal_score[1, 1]([1.0], [[4.0]], [[0.0]], [[1.0]])
    return score

test "a zero pattern covariance gives the noise only density" [numbers=float64] =
    expect noise_fixture() == -1.4189385332046727 within 1e-12
```
