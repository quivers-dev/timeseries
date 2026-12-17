---
title: "Switching states"
description: "Scaled forward algorithm for the log likelihood of a recording under a hidden Markov model of discrete neural states."
---

Some models describe neural activity as a sequence of discrete states, each lasting for some time and producing its own pattern of measurements. Because the states are not observed, the likelihood of a recording sums over every sequence of states. This module computes the sum in a hidden Markov model ([Rabiner, 1989](https://doi.org/10.1109/5.18626)).

Let $\pi$ be the distribution over the first state, $A_{ij}$ the probability of moving from state $i$ to state $j$, and $e_t(j)$ the likelihood of the observation at time $t$ in state $j$. With $S$ states and $T$ times, there are $S^T$ sequences. The forward algorithm avoids enumerating them by carrying the distribution of the current state given the observations so far. Starting from $q_1 = \pi$,

$$c_t = \sum_j q_t(j)\, e_t(j), \qquad q_{t+1}(j) = \sum_i \frac{q_t(i)\, e_t(i)}{c_t}\, A_{ij}.$$

Each $c_t$ is the probability, or density, of observation $t$ given the earlier ones, so the log likelihood of the recording is $\sum_t \log c_t$. Dividing by $c_t$ at each step also keeps the numbers from underflowing in a long recording.

The argument `likelihoods` lists the vectors $e_t$, which can come from any measurement model. If some $c_t$ is zero, then the observations are impossible under the model, and the result is $-\infty$.

```qvr
import std.data as D
import std.math as M

define forward[State : Nat](
    likelihoods : D.List[Real[Fin State]], predicted : Real[Fin State],
    transition : Real[Fin State, Fin State], total : Real,
) : Real !{} =
    case likelihoods
        D.Nil =>
            return total
        D.Cons(likelihood, rest) =>
            let weighted = predicted * likelihood
            let evidence = sum(weighted)
            if evidence > 0.0 then
                let following = matmul(weighted / evidence, transition)
                forward[State](rest, following, transition, total + log(evidence))
            else
                let infinity <- M.inf()
                return -infinity

export define forward_log_likelihood[State : Nat](
    initial : Real[Fin State], transition : Real[Fin State, Fin State],
    likelihoods : D.List[Real[Fin State]],
) : Real !{} =
    forward[State](likelihoods, initial, transition, 0.0)
```

## Example

Let the two states be equally likely at first and persist with probability $0.9$, and let the observations have likelihoods $(0.8, 0.2)$ and then $(0.2, 0.8)$. Summing over the four sequences gives

$$\tfrac12\big(0.8 \cdot 0.9 \cdot 0.2 + 0.8 \cdot 0.1 \cdot 0.8 + 0.2 \cdot 0.1 \cdot 0.2 + 0.2 \cdot 0.9 \cdot 0.8\big) = 0.178.$$

```qvr
define hidden_fixture() : Real !{} =
    let emissions = D.Cons([0.8, 0.2], D.Cons([0.2, 0.8], D.Nil))
    let evidence <- forward_log_likelihood[2]([0.5, 0.5], [[0.9, 0.1], [0.1, 0.9]], emissions)
    return exp(evidence)

test "forward evidence equals summation over two-state paths" [numbers=float64] =
    expect hidden_fixture() == 0.178 within 1e-12
```

## References

- Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE*, 77(2), 257–286. [doi:10.1109/5.18626](https://doi.org/10.1109/5.18626)
