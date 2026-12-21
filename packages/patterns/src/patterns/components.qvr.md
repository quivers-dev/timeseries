---
title: "Pattern component covariances"
description: "Scores a hypothesis about how similar the condition responses are by the marginal Gaussian likelihood of one channel's data."
---

A hypothesis about the similarity of the condition responses can be tested against the data themselves. A model can state how the responses are distributed and be scored on the observations directly, without an intermediate distance between estimated patterns. This module gives the likelihood of such a model for one channel.

Let the conditions have unknown responses $u \sim \mathcal{N}(0, G)$ at the channel, where the second-moment matrix $G$ describes how similar the conditions are: $G_{ij}$ is large if conditions $i$ and $j$ evoke similar activity across channels. With a design $Z$, which maps conditions to the $n$ observations, and noise $\epsilon$ of covariance $N$ that is independent of $u$,

$$y = Zu + \epsilon \sim \mathcal{N}(0, V), \qquad V = ZGZ^{\mathsf T} + N.$$

`marginal_covariance` returns $V$, and `marginal_score` returns the log density

$$\log p(y) = -\tfrac12\big(n \log 2\pi + \log\det V + y^{\mathsf T} V^{-1} y\big)$$

of $n$ observations that the client has already centered. If channels are independent given $G$ and $N$, their scores add. Two hypotheses about the similarity of the conditions are then two choices of $G$, and $G = 0$ states that the conditions evoke no pattern.

In the block below, `design` is $Z$, `components` is $G$, `noise` is $N$ and `centered` is $y$. The type checker establishes that the shapes conform. Neither function checks that $G$ and $N$ are symmetric or that $V$ is positive definite, which the log determinant and the solve both assume. The constant `0.9189385332046727` is $\tfrac12 \log 2\pi$, added once for each observation.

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

## Example

With one observation, $G = 0$, $N = 1$, and $y = 1$, the covariance is $V = 1$ whatever the design, and the score is $-\tfrac12 \log 2\pi - \tfrac12 \approx -1.4189$, the log density of a standard normal at 1.

The test below checks this value to within $10^{-12}$ with a design entry of 4, which confirms that a zero $G$ removes the design from the covariance. Since $\log\det V = 0$ here, a second test takes a nonzero $G$. With $Z = 2$, $G = 1/2$ and $N = 2$, the covariance is $V = 4$, and $y = 1$ has log density $-\tfrac12(\log 2\pi + \log 4 + 1/4)$. With $Z = (1, 2)^{\mathsf T}$, $G = 1$ and $N = I$, the covariance is $\begin{pmatrix} 2 & 2 \\ 2 & 5 \end{pmatrix}$, which the test compares exactly, and $y = (1, 1)$ has log density $-\tfrac12(2 \log 2\pi + \log 6 + 1/2)$. Both densities are compared to within $10^{-12}$.

```qvr
define noise_fixture() : Real !{} =
    let score <- marginal_score[1, 1]([1.0], [[4.0]], [[0.0]], [[1.0]])
    return score

define scaled_fixture() : Real !{} =
    let score <- marginal_score[1, 1]([1.0], [[2.0]], [[0.5]], [[2.0]])
    return score

define correlated_covariance() : Bool !{} =
    let covariance <- marginal_covariance[2, 1]([[1.0], [2.0]], [[1.0]], [[1.0, 0.0], [0.0, 1.0]])
    let expected : Real[Fin 2, Fin 2] = [[2.0, 2.0], [2.0, 5.0]]
    let error = sum over i : Fin 2. sum over j : Fin 2. abs(covariance[i, j] - expected[i, j])
    return error == 0.0

define correlated_fixture() : Real !{} =
    let score <- marginal_score[2, 1]([1.0, 1.0], [[1.0], [2.0]], [[1.0]], [[1.0, 0.0], [0.0, 1.0]])
    return score

test "a zero pattern covariance gives the noise only density" [numbers=float64] =
    expect noise_fixture() == -1.4189385332046727 within 1e-12

test "a nonzero pattern covariance adds the design term and its log determinant" [numbers=float64] =
    expect scaled_fixture() == -1.737085713764618 within 1e-12
    expect correlated_covariance()
    expect correlated_fixture() == -2.9837568010233726 within 1e-12
```
