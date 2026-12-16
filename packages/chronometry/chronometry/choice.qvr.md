# Choice scores

For a trial with offered logits $\eta_1,\ldots,\eta_K$, selecting $k$
contributes $\eta_k-\log\sum_j\exp\eta_j$. A logit of $-\infty$ has
zero mass. An empty support, a selection outside the offered positions,
or a normalizer that assigns no mass receives a diagnostic.

For a binary outcome let $m=\eta$ when false and $m=-\eta$ when true.
Its score $-\log(1+\exp m)$ is evaluated with exponent $-|m|$ so a
confident prediction cannot overflow.

```qvr
import observation as O
import std.data as D
import std.math as M

export define bernoulli_logit[n : Nat](
    y : Bool[Fin n], center : Real[Fin n],
) : Real[Fin n] !{} =
    let signed = select(y, 0.0 - center, center)
    let positive = select(signed > 0.0, signed, 0.0)
    return 0.0 - positive - log1p(exp(0.0 - abs(signed)))

define log_total(logits : D.List[Real], total : Real, infinity : Real) : D.Result[O.Problem, Real] !{} =
    case logits
        D.Nil =>
            if total > -infinity then
                return D.Ok(total)
            else
                return D.Err(O.NoAlternatives)
        D.Cons(value, rest) =>
            if value < infinity then
                log_total(rest, log_add(total, value), infinity)
            else
                return D.Err(O.InvalidParameters)

export define choice(logits : D.List[Real], selected : Int) : D.Result[O.Problem, Real] !{} =
    let chosen <- D.nth[Real](logits, selected)
    case chosen
        D.None =>
            return D.Err(O.InvalidObservation)
        D.Some(value) =>
            let infinity <- M.inf()
            let normalization <- log_total(logits, -infinity, infinity)
            case normalization
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(total) =>
                    return D.Ok(value - total)
```

With two logits $(0,1.2)$, the second alternative is chosen with probability
$\sigma(1.2)$. At a wrong logit of 800, the binary log score is −800.

```qvr
define odds_example() : Bool !{} =
    let binary <- bernoulli_logit[2]([true, false], [1.2, 800.0])
    let result <- choice(D.Cons(0.0, D.Cons(1.2, D.Nil)), 1)
    case result
        D.Ok(score) =>
            return abs(score - binary[0]) < 1e-12 && binary[1] == -800.0
        D.Err(_) =>
            return false

test "two offered positions agree with binary scoring" [numbers=float64] =
    expect odds_example()
```
