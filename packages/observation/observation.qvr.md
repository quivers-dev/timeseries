# Observation likelihoods

A response can be explained by several alternatives, each of which assigns a likelihood to the complete response. The `observation` module defines (i) the problems these likelihoods report and (ii) the normalized mixture over whole responses. The [series module](observation/series.qvr.md) provides likelihoods for successive residuals.

## Problems and mixtures

Let $\omega_a$ be the log weight of alternative $a$ and $\ell_a$ its log likelihood. The mixture normalizes weights once, yielding

$$\log p(y) = \log \sum_a \exp(\omega_a + \ell_a) - \log \sum_a \exp(\omega_a).$$

An alternative with log weight $-\infty$ carries zero mass. A log likelihood of $-\infty$ contributes zero to the numerator. `InvalidParameters` reports a NaN or positive infinity in either field, `InvalidObservation` identifies a datum outside the scoring model's domain, and `NoAlternatives` identifies zero total weight.

```qvr
import std.data as D
import std.math as Math

export family Problem : Type deriving (Eq)
    constructor InvalidParameters : Problem
    constructor InvalidObservation : Problem
    constructor NoAlternatives : Problem

export record Alternative {log_weight : Real, log_likelihood : Real}

define log_term(value : Real) : Bool !{} =
    let bound <- Math.inf()
    return value < bound

define log_add(a : Real, b : Real) : Real !{} =
    let upper = max(a, b)
    let finite <- Math.finite(upper)
    if finite then
        return upper + log1p(exp(min(a, b) - upper))
    else
        return upper

# Each row contains a coherent alternative's complete response log likelihood.
export define mixture(alternatives : D.List[Alternative]) : D.Result[Problem, Real] !{} =
    let zero <- Math.inf()
    mixture_terms(alternatives, -zero, -zero)

define mixture_terms(
    alternatives : D.List[Alternative], numerator : Real, denominator : Real,
) : D.Result[Problem, Real] !{} =
    case alternatives
        D.Nil =>
            let found <- Math.finite(denominator)
            if found then
                return D.Ok(numerator - denominator)
            else
                return D.Err(NoAlternatives)
        D.Cons(alternative, tail) =>
            let valid_weight <- log_term(alternative.log_weight)
            let valid_likelihood <- log_term(alternative.log_likelihood)
            if valid_weight && valid_likelihood then
                let sum <- log_add(numerator, alternative.log_weight + alternative.log_likelihood)
                let mass <- log_add(denominator, alternative.log_weight)
                mixture_terms(tail, sum, mass)
            else
                return D.Err(InvalidParameters)
```

## Complete responses

For conditionally independent samples, a single alternative explains all samples, giving $p(y)=\sum_a p(a)\prod_t p(y_t\mid a)$. A product of samplewise mixtures describes a different experiment, wherein a fresh alternative is drawn at each sample. For two equally weighted alternatives that give samplewise likelihoods $(0.9,0.1)$ and $(0.1,0.9)$, a single draw has likelihood $0.09$, while separate draws yield $0.25$.

```qvr
define pooled() : Bool !{} =
    let terms : D.List[Alternative] = D.Cons({log_weight = log(3.0), log_likelihood = log(0.2)}, D.Cons({log_weight = 0.0, log_likelihood = log(0.8)}, D.Nil))
    let result <- mixture(terms)
    case result
        D.Ok(value) =>
            return abs(exp(value) - 0.35) < 1e-12
        D.Err(_) =>
            return false

test "mixture normalizes the weights on complete trajectories" [numbers=float64] =
    expect pooled()

define series_mixture(first : Real, second : Real) : D.Result[Problem, Real] !{} =
    let terms : D.List[Alternative] = D.Cons({log_weight = 0.0, log_likelihood = first}, D.Cons({log_weight = 0.0, log_likelihood = second}, D.Nil))
    mixture(terms)

define complete_and_per_sample() : Bool !{} =
    let disagreeing <- series_mixture(log(0.9) + log(0.1), log(0.1) + log(0.9))
    let agreeing <- series_mixture(log(0.9) + log(0.9), log(0.1) + log(0.1))
    let per_sample = (0.5 * 0.9 + 0.5 * 0.1) * (0.5 * 0.1 + 0.5 * 0.9)
    case (disagreeing, agreeing)
        (D.Ok(a), D.Ok(b)) =>
            return abs(exp(a) - 0.09) < 1e-12 && abs(exp(b) - 0.41) < 1e-12 && abs(per_sample - 0.25) < 1e-12
        _ =>
            return false

test "a mixture over complete series differs from a product of per-sample mixtures" [numbers=float64] =
    expect complete_and_per_sample()

define empty_mixture() : Bool !{} =
    let actual <- mixture(D.Nil)
    case actual
        D.Err(NoAlternatives) =>
            return true
        _ =>
            return false

test "an empty mixture has no alternatives" [numbers=float64] =
    expect empty_mixture()
```
