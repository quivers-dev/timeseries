# Switching states

Let $p$ be the initial state probability vector, $A_{ij}$ the probability
of moving from state $i$ to state $j$, and $e_t(j)$ the observation
likelihood in state $j$. The forward recursion multiplies the predicted
state probabilities by $e_t$ and divides by their sum $c_t$. This
normalization gives the next filtered state, and the accumulated evidence
is $\sum_t \log c_t$. A zero total means the model assigns the
observations zero probability.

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

With an initial distribution $(0.5,0.5)$, probability 0.9 of staying in
either state, and emissions $(0.8,0.2)$ then $(0.2,0.8)$, summing all four
paths gives probability 0.178.

```qvr
define hidden_fixture() : Real !{} =
    let emissions = D.Cons([0.8, 0.2], D.Cons([0.2, 0.8], D.Nil))
    let evidence <- forward_log_likelihood[2]([0.5, 0.5], [[0.9, 0.1], [0.1, 0.9]], emissions)
    return exp(evidence)

test "forward evidence equals summation over two-state paths" [numbers=float64] =
    expect hidden_fixture() == 0.178 within 1e-12
```
