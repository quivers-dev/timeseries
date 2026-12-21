---
title: "Gaussian source reconstruction"
description: "Posterior mean and covariance of source currents under a Gaussian prior, including the regularized minimum-norm estimate."
---

The inverse problem is to estimate source currents from a recording. There are typically many more sources than channels, so infinitely many currents predict the same recording exactly, and an estimate must rest on further assumptions about the sources. This module computes the estimate under a Gaussian prior.

Let a vector of currents $j$ have prior mean zero and covariance $Q$, and let the channels at one time be $y = F^{\mathsf T} j + e$, where $F$ has a row for each source and a column for each channel and the noise $e$ is Gaussian with mean zero and covariance $R$. Here $F$ is the lead field after any map from sensors to channels has been applied, and $R$ denotes the noise covariance, not the sensor map of [`forward`](forward.qvr.md). The covariance of the recording and the posterior of the currents are

$$
\begin{aligned}
V &= F^{\mathsf T} Q F + R,\\
\mathbb{E}[j \mid y] &= Q F V^{-1} y,\\
\operatorname{Cov}[j \mid y] &= Q - Q F V^{-1} F^{\mathsf T} Q.
\end{aligned}
$$

These expressions require solving a system with as many equations as channels, not sources. For positive definite $Q$ and $R$, the posterior mean is the vector of currents that minimizes

$$(y - F^{\mathsf T} j)^{\mathsf T} R^{-1} (y - F^{\mathsf T} j) + j^{\mathsf T} Q^{-1} j.$$

When $Q$ is a multiple of the identity, the penalty is a multiple of the squared Euclidean norm of the currents, and the posterior mean is the regularized minimum-norm estimate ([Hämäläinen & Ilmoniemi, 1994](https://doi.org/10.1007/BF02512476)). Other choices of $Q$ can compensate for the weaker response of the sensors to deep sources or encode the expectation that neighboring sources are active together. The posterior covariance does not depend on $y$, so the precision of the estimate can be computed before any data are collected.

`posterior_mean` takes `field` $F$, `source_prior` $Q$, `noise` $R$ and `observed` $y$, and returns $\mathbb{E}[j \mid y]$. `posterior_covariance` takes the first three and returns $\operatorname{Cov}[j \mid y]$. The type checker establishes that the shapes agree. Neither function checks that $Q$ and $R$ are symmetric, and the code for the covariance relies on the symmetry of $Q$.

Neither function checks that $V$ is invertible either. A singular $V$ can arise when a reference or a projection has made $R$ singular, and the linear solve then fails. In that case, reduce the channels to the retained coordinates with [`preprocess`](preprocess.qvr.md) before estimating.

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

For one source and one channel with $F = 2$ and $Q = R = 1$, the covariance of the recording is $V = 2 \cdot 1 \cdot 2 + 1 = 5$. The observation $y = 3$ then gives posterior mean $2 \cdot 3/5 = 6/5$ and variance $1 - 4/5 = 1/5$. The test compares both returned values with these to within $10^{-12}$. A scalar case cannot distinguish $F$ from $F^{\mathsf T}$, so this test checks the arithmetic of the formulas and not the placement of the transposes. The second test takes two sources and one channel, with $F = (1, 2)^{\mathsf T}$, $R = 1$ and $y = 6$. With $Q = \mathrm{diag}(1, 2)$ the posterior mean is $(0.6, 2.4)$ and the covariance is $\begin{pmatrix} 0.9 & -0.4 \\ -0.4 & 0.4 \end{pmatrix}$, and with $Q = I$ the mean is $(1, 2)$. The property then compares the posterior with its information form on 50 drawn cases: for $Q = AA^{\mathsf T} + I$, $R = BB^{\mathsf T} + I$ and a drawn square $F$ and $y$, the covariance should equal $(Q^{-1} + F R^{-1} F^{\mathsf T})^{-1}$ and the mean should equal that matrix times $F R^{-1} y$.

```qvr
define source_fixture() : Bool !{} =
    let mean <- posterior_mean[1, 1]([[2.0]], [[1.0]], [[1.0]], [3.0])
    let covariance <- posterior_covariance[1, 1]([[2.0]], [[1.0]], [[1.0]])
    return abs(mean[0] - 1.2) < 1e-12 && abs(covariance[0, 0] - 0.2) < 1e-12

test "source reconstruction matches the scalar Gaussian posterior" [numbers=float64] =
    expect source_fixture()

define two_source_fixture() : Bool !{} =
    let field = [[1.0], [2.0]]
    let mean <- posterior_mean[2, 1](field, [[1.0, 0.0], [0.0, 2.0]], [[1.0]], [6.0])
    let covariance <- posterior_covariance[2, 1](field, [[1.0, 0.0], [0.0, 2.0]], [[1.0]])
    let white_mean <- posterior_mean[2, 1](field, [[1.0, 0.0], [0.0, 1.0]], [[1.0]], [6.0])
    let white_covariance <- posterior_covariance[2, 1](field, [[1.0, 0.0], [0.0, 1.0]], [[1.0]])
    let mean_error = sum(abs(mean - [0.6, 2.4])) + sum(abs(white_mean - [1.0, 2.0]))
    let covariance_error = sum(sum(abs(covariance - [[0.9, -0.4], [-0.4, 0.4]])))
    let white_error = sum(sum(abs(white_covariance - [[5.0 / 6.0, -1.0 / 3.0], [-1.0 / 3.0, 1.0 / 3.0]])))
    return mean_error + covariance_error + white_error < 1e-12

test "two sources seen by one channel share the posterior through the lead field" [numbers=float64] =
    expect two_source_fixture()

define information_form(
    a : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 2], field : Real[Fin 2, Fin 2], observed : Real[Fin 2],
) : Bool !{} =
    let identity = [[1.0, 0.0], [0.0, 1.0]]
    let prior = matmul(a, transpose(a)) + identity
    let noise = matmul(b, transpose(b)) + identity
    let mean <- posterior_mean[2, 2](field, prior, noise, observed)
    let covariance <- posterior_covariance[2, 2](field, prior, noise)
    let precision = inverse(prior) + matmul(matmul(field, inverse(noise)), transpose(field))
    let expected = inverse(precision)
    let expected_mean = matmul(expected, matmul(field, solve(noise, observed)))
    let size = (1.0 + sum(sum(abs(prior)))) * (1.0 + sum(sum(abs(noise)))) * (1.0 + sum(sum(abs(field)))) * (1.0 + sum(sum(abs(field))))
    return sum(sum(abs(covariance - expected))) <= 1e-10 * size && sum(abs(mean - expected_mean)) <= 1e-10 * size * (1.0 + sum(abs(observed)))

property "the posterior agrees with the information form" [numbers=float64, cases=50, seed=17, size=5] forall (a : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 2], field : Real[Fin 2, Fin 2], observed : Real[Fin 2]) =
    expect information_form(a, b, field, observed)
```

## References

- Hämäläinen, M. S., & Ilmoniemi, R. J. (1994). Interpreting magnetic fields of the brain: Minimum norm estimates. *Medical & Biological Engineering & Computing*, 32(1), 35–42. [doi:10.1007/BF02512476](https://doi.org/10.1007/BF02512476)
