---
title: "Pattern component covariances"
description: "Scores a hypothesis about how similar the condition responses are by the marginal Gaussian likelihood of one channel's data."
---

A hypothesis about the similarity of the condition responses can be tested against the data themselves. A model can state how the responses are distributed and be scored on the observations directly, without an intermediate distance between estimated patterns. This module gives the likelihood of such a model for one channel. Its generative model is that of the pattern component model of [Diedrichsen et al. (2011, "Model structure", Eqs. 1–3)](https://doi.org/10.1016/j.neuroimage.2011.01.044), with the differences stated below.

Let the conditions have unknown responses $u \sim \mathcal{N}(0, G)$ at the channel, where $G$ is the second-moment matrix of the responses about zero and describes how similar the conditions are: $G_{ij}$ is large if conditions $i$ and $j$ evoke similar activity across channels. Diedrichsen et al. call the corresponding matrix the variance-covariance matrix of the pattern components, about a mean that they subtract before estimation. With a design $Z$, which maps conditions to the $n$ observations, and noise $\epsilon$ of covariance $N$ that is independent of $u$,

$$y = Zu + \epsilon \sim \mathcal{N}(0, V), \qquad V = ZGZ^{\mathsf T} + N.$$

`marginal_covariance` returns $V$, and `marginal_score` returns the log density

$$\log p(y) = -\tfrac12\big(n \log 2\pi + \log\det V + y^{\mathsf T} V^{-1} y\big)$$

of $n$ observations that the client has already centered. If channels are independent given $G$ and $N$, their scores add. Two hypotheses about the similarity of the conditions are then two choices of $G$, and $G = 0$ states that the conditions evoke no pattern.

Diedrichsen et al. take the noise $\epsilon$ to be independent and identically distributed, while this module takes a general noise covariance $N$.

The module also differs from the source in its treatment of $G$. [Diedrichsen et al. (2011, Appendix A, Eq. A3)](https://doi.org/10.1016/j.neuroimage.2011.01.044) parameterize $G = AA^{\mathsf T}$, with the factor $A$ a weighted sum of basis matrices, and estimate the weights. They raise a weighted sum for $G$ itself (Eq. A2) and set it aside because $G$ must stay positive definite.

This module has no parameterization of $G$. It takes the matrix as the argument `components` and estimates nothing, and so a client that fits weights of either kind builds $G$ and maximizes or integrates the score itself.

## The marginal likelihood and its contract

In the block below, `design` is $Z$, `components` is $G$, `noise` is $N$ and `centered` is $y$. The type checker establishes that the shapes conform. `marginal_covariance` has the empty effect row and checks nothing.

`pattern_marginal` states the model as a program, with the responses integrated out. It computes $V$ with `marginal_covariance` and observes $y$ under $\mathcal{N}(0, V)$. It is a program from `Channel`, the one-element object that the block declares, to `Real 1`.

`marginal_score` returns the weight of that program, which the private function `marginal_run` reads with `weigh` of `std.weights`. Neither the program nor the function checks that $G$ and $N$ are symmetric or that $V$ is positive definite, which the multivariate normal density assumes.

```qvr
import std.weights as weights

export define marginal_covariance[Observation : Nat, Component : Nat](
    design : Real[Fin Observation, Fin Component],
    components : Real[Fin Component, Fin Component],
    noise : Real[Fin Observation, Fin Observation],
) : Real[Fin Observation, Fin Observation] !{} =
    return matmul(matmul(design, components), transpose(design)) + noise

object Channel : FinSet 1

program pattern_marginal[Observation : Nat, Component : Nat](centered : Real[Fin Observation], design : Real[Fin Observation, Fin Component], components : Real[Fin Component, Fin Component], noise : Real[Fin Observation, Fin Observation]) : Channel -> Real 1
    let covariance <- marginal_covariance[Observation, Component](design, components, noise)
    let origin = 0.0 * centered
    observe centered <- MultivariateNormal(loc=origin, covariance_matrix=covariance)
    return centered

export pattern_marginal

define marginal_run[Observation : Nat, Component : Nat](centered : Real[Fin Observation], design : Real[Fin Observation, Fin Component], components : Real[Fin Component, Fin Component], noise : Real[Fin Observation, Fin Observation]) : Real[Fin Observation] * LogWeight !{} =
    handle score with weights.weigh in
        pattern_marginal[Observation, Component](centered, design, components, noise)

export define marginal_score[Observation : Nat, Component : Nat](
    centered : Real[Fin Observation],
    design : Real[Fin Observation, Fin Component],
    components : Real[Fin Component, Fin Component],
    noise : Real[Fin Observation, Fin Observation],
) : Real !{} =
    let run <- marginal_run[Observation, Component](centered, design, components, noise)
    return weight_value(run[1])
```

## Example

With one observation, $G = 0$, $N = 1$, and $y = 1$, the covariance is $V = 1$ whatever the design, and the score is $-\tfrac12 \log 2\pi - \tfrac12 \approx -1.4189$, the log density of a standard normal at 1. The first test below checks this value to within $10^{-12}$ with a design entry of 4, and so it would fail if a zero $G$ did not remove the design from the covariance.

Since $\log\det V = 0$ here and the design does not enter, the second test takes a nonzero $G$. With $Z = 2$, $G = 1/2$ and $N = 2$, the covariance is $V = 4$, and $y = 1$ has log density $-\tfrac12(\log 2\pi + \log 4 + 1/4)$. With $Z = (1, 2)^{\mathsf T}$, $G = 1$ and $N = I$, the covariance is $\begin{pmatrix} 2 & 2 \\ 2 & 5 \end{pmatrix}$, which the test compares exactly, and $y = (1, 1)$ has log density $-\tfrac12(2 \log 2\pi + \log 6 + 1/2)$. Both densities are compared to within $10^{-12}$.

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

## The responses as a program

`pattern_joint` states the two lines of the model with the condition responses $u$ given: $u \sim \mathcal{N}(0, G)$, and the observations $y \sim \mathcal{N}(Zu, N)$ around $Zu$. Like `pattern_marginal`, it is a program from `Channel` to `Real 1`, and its weight is the joint log density $\log p(u) + \log p(y \mid u)$. Since the program observes under both laws, it requires $G$ and $N$ each to be positive definite, while `pattern_marginal` requires this only of $V$.

The first property below ties `marginal_score` to this program through Bayes' rule, $\log p(y) = \log p(y, u) - \log p(u \mid y)$ at any $u$, with the Gaussian posterior of $u$ computed independently: mean $GZ^{\mathsf T}V^{-1}y$ and covariance $G - GZ^{\mathsf T}V^{-1}ZG$. The second compares `marginal_score` with the formula for $\log p(y)$ above, computed with an explicit inverse and determinant.

Each property runs on 40 generated cases with three observations and two conditions. It takes $G = AA^{\mathsf T} + I$ and $N = BB^{\mathsf T} + I$ for generated matrices $A$ and $B$, so that both are positive definite, and it compares to within $10^{-8}$ relative to the size of the log densities. The two comparisons thus support the identities for that generator only.

```qvr
program pattern_joint[Observation : Nat, Component : Nat](centered : Real[Fin Observation], response : Real[Fin Component], design : Real[Fin Observation, Fin Component], components : Real[Fin Component, Fin Component], noise : Real[Fin Observation, Fin Observation]) : Channel -> Real 1
    let origin = 0.0 * response
    observe response <- MultivariateNormal(loc=origin, covariance_matrix=components)
    let center = matmul(design, response)
    observe centered <- MultivariateNormal(loc=center, covariance_matrix=noise)
    return response

export pattern_joint

define joint_run[Observation : Nat, Component : Nat](centered : Real[Fin Observation], response : Real[Fin Component], design : Real[Fin Observation, Fin Component], components : Real[Fin Component, Fin Component], noise : Real[Fin Observation, Fin Observation]) : Real[Fin Component] * LogWeight !{} =
    handle score with weights.weigh in
        pattern_joint[Observation, Component](centered, response, design, components, noise)

define bayes_rule(centered : Real[Fin 3], response : Real[Fin 2], design : Real[Fin 3, Fin 2], a : Real[Fin 2, Fin 2], b : Real[Fin 3, Fin 3]) : Bool !{} =
    let components = matmul(a, transpose(a)) + [[1.0, 0.0], [0.0, 1.0]]
    let noise = matmul(b, transpose(b)) + [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let marginal <- marginal_score[3, 2](centered, design, components, noise)
    let joint <- joint_run[3, 2](centered, response, design, components, noise)
    let covariance <- marginal_covariance[3, 2](design, components, noise)
    let gain = matmul(matmul(components, transpose(design)), inverse(covariance))
    let posterior_mean = matmul(gain, centered)
    let posterior_covariance = components - matmul(gain, matmul(design, components))
    let symmetric = 0.5 * (posterior_covariance + transpose(posterior_covariance))
    let posterior = weight_value(log_prob(MultivariateNormal(loc=posterior_mean, covariance_matrix=symmetric), response))
    let size = 1.0 + abs(marginal) + abs(weight_value(joint[1])) + abs(posterior)
    return abs(weight_value(joint[1]) - posterior - marginal) <= 1e-8 * size

property "the marginal score is the joint density over the posterior density of the responses" [numbers=float64, cases=40, seed=31, size=3] forall (centered : Real[Fin 3], response : Real[Fin 2], design : Real[Fin 3, Fin 2], a : Real[Fin 2, Fin 2], b : Real[Fin 3, Fin 3]) =
    expect bayes_rule(centered, response, design, a, b)

define dense_score(centered : Real[Fin 3], design : Real[Fin 3, Fin 2], a : Real[Fin 2, Fin 2], b : Real[Fin 3, Fin 3]) : Bool !{} =
    let components = matmul(a, transpose(a)) + [[1.0, 0.0], [0.0, 1.0]]
    let noise = matmul(b, transpose(b)) + [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let marginal <- marginal_score[3, 2](centered, design, components, noise)
    let covariance = matmul(matmul(design, components), transpose(design)) + noise
    let quadratic = sum(centered * matmul(inverse(covariance), centered))
    let dense = 0.0 - 1.5 * log(2.0 * 3.141592653589793) - 0.5 * (log(det(covariance)) + quadratic)
    return abs(marginal - dense) <= 1e-8 * (1.0 + abs(dense))

property "the marginal score is the dense Gaussian log density" [numbers=float64, cases=40, seed=37, size=3] forall (centered : Real[Fin 3], design : Real[Fin 3, Fin 2], a : Real[Fin 2, Fin 2], b : Real[Fin 3, Fin 3]) =
    expect dense_score(centered, design, a, b)
```

## References

- Diedrichsen, J., Ridgway, G. R., Friston, K. J., & Wiestler, T. (2011). Comparing the similarity and spatial structure of neural representations: A pattern-component model. *NeuroImage*, 55(4), 1665–1678. [doi:10.1016/j.neuroimage.2011.01.044](https://doi.org/10.1016/j.neuroimage.2011.01.044)
