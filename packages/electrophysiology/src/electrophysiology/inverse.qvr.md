---
title: "Gaussian source reconstruction"
description: "Posterior mean and covariance of source currents under a Gaussian prior, including the regularized minimum-norm estimate."
---

The inverse problem is to estimate source currents from a recording. There are typically many more sources than channels, so infinitely many currents predict the same recording exactly, and an estimate must rest on further assumptions about the sources. This module computes the estimate under a Gaussian prior.

Let a vector of currents $j$ have prior mean zero and covariance $Q$, and let the channels be $y = F^{\mathsf T} j + e$, where the noise $e$ has covariance $R$ and $F$ has a row for each source. The covariance of the recording and the posterior of the currents are

$$
\begin{aligned}
V &= F^{\mathsf T} Q F + R,\\
\mathbb{E}[j \mid y] &= Q F V^{-1} y,\\
\operatorname{Cov}[j \mid y] &= Q - Q F V^{-1} F^{\mathsf T} Q.
\end{aligned}
$$

These expressions require solving a system with as many equations as channels, not sources. When $Q$ is a multiple of the identity, the posterior mean is the regularized minimum-norm estimate ([Hämäläinen & Ilmoniemi, 1994](https://doi.org/10.1007/BF02512476)), the currents that minimize

$$(y - F^{\mathsf T} j)^{\mathsf T} R^{-1} (y - F^{\mathsf T} j) + j^{\mathsf T} Q^{-1} j.$$

Other choices of $Q$ can compensate for the weaker response of the sensors to deep sources or encode the expectation that neighboring sources are active together. The posterior covariance does not depend on $y$, so the precision of the estimate can be computed before any data are collected.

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

## Example

For one source and one channel with $F = 2$ and $Q = R = 1$, we have $V = 5$. The observation $y = 3$ then gives posterior mean $2 \cdot 3/5 = 6/5$ and variance $1 - 4/5 = 1/5$.

```qvr
define source_fixture() : Bool !{} =
    let mean <- posterior_mean[1, 1]([[2.0]], [[1.0]], [[1.0]], [3.0])
    let covariance <- posterior_covariance[1, 1]([[2.0]], [[1.0]], [[1.0]])
    return abs(mean[0] - 1.2) < 1e-12 && abs(covariance[0, 0] - 0.2) < 1e-12

test "source reconstruction matches the scalar Gaussian posterior" [numbers=float64] =
    expect source_fixture()
```

## References

- Hämäläinen, M. S., & Ilmoniemi, R. J. (1994). Interpreting magnetic fields of the brain: Minimum norm estimates. *Medical & Biological Engineering & Computing*, 32(1), 35–42. [doi:10.1007/BF02512476](https://doi.org/10.1007/BF02512476)
