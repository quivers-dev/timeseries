# Model frequencies

Let each participant have a model identity drawn independently from a shared
categorical distribution. For participant $s$, model $m$ has log evidence
$\ell_{sm} = \log p(y_s \mid m)$. Given population frequencies $r_m$, the
participant's marginal likelihood is $\sum_m r_m \exp(\ell_{sm})$. The
joint score multiplies those marginals, so different participants may have
different model identities.

Pass relative log frequencies as `log_frequency`. A value of negative
infinity excludes a model, and all models with positive mass enter the
normalization. The functions inherit the validation and problem types of
the shared observation mixture. The joint score of zero participants is
zero when the model frequencies are valid.

```qvr
import std.data as D
import std.math as Math
import observation as O

define alternatives[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models], index : Int,
) : D.List[O.Alternative] !{} =
    if index >= length(log_frequency) then
        return D.Nil
    else
        let rest <- alternatives[Models](log_frequency, log_evidence, index + 1)
        return D.Cons({log_weight = log_frequency[index], log_likelihood = log_evidence[index]}, rest)

export define marginal[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : Real[Fin Models],
) : D.Result[O.Problem, Real] !{} =
    let terms <- alternatives[Models](log_frequency, log_evidence, 0)
    O.mixture(terms)

export define score[Models : Nat](
    log_frequency : Real[Fin Models], log_evidence : D.List[Real[Fin Models]],
) : D.Result[O.Problem, Real] !{} =
    case log_evidence
        D.Nil =>
            let empty = for m : Fin Models. 0.0
            marginal[Models](log_frequency, empty)
        D.Cons(evidence, rest) =>
            score_participants[Models](log_frequency, rest, evidence, 0.0)

define score_participants[Models : Nat](
    log_frequency : Real[Fin Models], rest : D.List[Real[Fin Models]],
    evidence : Real[Fin Models], total : Real,
) : D.Result[O.Problem, Real] !{} =
    let result <- marginal[Models](log_frequency, evidence)
    case result
        D.Err(problem) =>
            return D.Err(problem)
        D.Ok(value) =>
            let next = total + value
            case rest
                D.Nil =>
                    return D.Ok(next)
                D.Cons(following, tail) =>
                    score_participants[Models](log_frequency, tail, following, next)
```

```qvr
define single_model() : Bool !{} =
    let likelihood <- marginal[1]([log(2.0)], [log(0.25)])
    case likelihood
        D.Ok(value) =>
            return abs(exp(value) - 0.25) < 1e-12
        D.Err(_) =>
            return false

test "one model reduces to its evidence" [numbers=float64] =
    expect single_model()

define independent_models() : Bool !{} =
    let evidence : D.List[Real[Fin 2]] = D.Cons([log(0.8), log(0.2)], D.Cons([log(0.1), log(0.7)], D.Nil))
    let likelihood <- score[2]([log(3.0), 0.0], evidence)
    case likelihood
        D.Ok(value) =>
            return abs(exp(value) - 0.65 * 0.25) < 1e-12
        D.Err(_) =>
            return false

test "model identities vary independently across participants" [numbers=float64] =
    expect independent_models()

define empty_controls() : Bool !{} =
    let infinity <- Math.inf()
    let identity <- score[1]([0.0], D.Nil)
    let invalid <- score[1]([-infinity], D.Nil)
    case (identity, invalid)
        (D.Ok(value), D.Err(O.NoAlternatives)) =>
            return value == 0.0
        _ =>
            return false

test "the empty cohort has unit likelihood only with a valid model population" [numbers=float64] =
    expect empty_controls()
```
