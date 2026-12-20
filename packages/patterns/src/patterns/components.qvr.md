---
title: "Pattern component covariances"
description: "Scores a hypothesis about how similar the condition responses are by the marginal Gaussian likelihood of one channel's data."
---

Instead of measuring the distance between estimated patterns, a model can state how the patterns are distributed and be scored on the data directly. This module gives the likelihood of such a model for one channel.

Let the conditions have unknown responses $u \sim \mathcal{N}(0, G)$ at the channel, where $G$ describes how similar the conditions are: $G_{ij}$ is large if conditions $i$ and $j$ evoke similar activity across channels. With a design $Z$, which maps conditions to observations, and noise of covariance $N$,

$$y = Zu + \epsilon \sim \mathcal{N}(0, V), \qquad V = ZGZ^{\mathsf T} + N.$$

`marginal_covariance` gives $V$, and `marginal_score` gives the log density

$$\log p(y) = -\tfrac12\big(n \log 2\pi + \log\det V + y^{\mathsf T} V^{-1} y\big)$$

for $n$ observations that have been centered. If channels are independent given $G$ and $N$, their scores add. Two hypotheses about the similarity of the conditions are then two choices of $G$, and $G = 0$ states that the conditions evoke no pattern.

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

With $G = 0$, $N = 1$, and $y = 1$, the score is $-\tfrac12 \log 2\pi - \tfrac12$, the log density of a standard normal at 1.

```qvr
define noise_fixture() : Real !{} =
    let score <- marginal_score[1, 1]([1.0], [[4.0]], [[0.0]], [[1.0]])
    return score

test "a zero pattern covariance gives the noise only density" [numbers=float64] =
    expect noise_fixture() == -1.4189385332046727 within 1e-12
```
