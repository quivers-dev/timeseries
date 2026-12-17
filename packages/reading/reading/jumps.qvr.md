# Exponential clocks and jump paths

With fixed rates $r_j$, the joint log density of event $j$ after an
elapsed time $u$ is $\log r_j-u\sum_k r_k$. A clock with rate zero
cannot win. The total rate sets the exponential holding time, and the
event probabilities are the individual rates divided by that total.
`next_jump` returns an empty result if every clock is inactive.

A path score includes each jump and the survival probability of its
terminal interval. The caller provides the rates at each step and can
use the returned event to update the state before the next step.
`chronometry.races` scores races between general latency laws. The
rate representation here also admits inactive clocks and elapsed time zero.

```qvr
import std.data as D
import std.math as M

instance random : Random

define valid_rates[Event : Nat](rates : Real[Fin Event], total : Real) : Bool !{} =
    let finite <- M.finite(total)
    return finite && sum(real(rates < 0.0)) == 0.0

export define jump_score[Event : Nat](
    rates : Real[Fin Event], elapsed : Real, event : Int,
) : Real !{} =
    let infinity <- M.inf()
    let impossible = -infinity
    let total = sum(rates)
    let valid <- valid_rates[Event](rates, total)
    let timed <- M.finite(elapsed)
    if event < 0 || event >= length(rates) || elapsed < 0.0 || timed == false || valid == false then
        return impossible
    else
        let rate = rates[event]
        if rate <= 0.0 then
            return impossible
        else
            return log(rate) - elapsed * total

export record Jump {elapsed : Real, event : Int}

export family JumpProblem : Type
    constructor InvalidRates : JumpProblem

export family PathStep[Event : Nat] : Type = {rates : Real[Fin Event], jump : Jump}

export define next_jump[Event : Nat](rates : Real[Fin Event]) : D.Result[JumpProblem, D.Option[Jump]] !{random} =
    let total = sum(rates)
    let valid <- valid_rates[Event](rates, total)
    if valid == false then
        return D.Err(InvalidRates)
    else
        if total == 0.0 then
            return D.Ok(D.None)
        else
            let elapsed <- perform random.sample[Real](site("jump.wait"), Exponential(rate=total))
            let event <- perform random.sample[Int](site("jump.event"), Categorical(probs=rates / total))
            let jump : Jump = {elapsed = elapsed, event = event}
            return D.Ok(D.Some(jump))

export define wait_score[Event : Nat](rates : Real[Fin Event], elapsed : Real) : Real !{} =
    let total = sum(rates)
    let valid <- valid_rates[Event](rates, total)
    let timed <- M.finite(elapsed)
    if valid && timed && elapsed >= 0.0 then
        return -elapsed * total
    else
        let infinity <- M.inf()
        return -infinity

export define path_score[Event : Nat](
    steps : D.List[PathStep[Event]], terminal_rates : Real[Fin Event], terminal_elapsed : Real,
) : Real !{} =
    case steps
        D.Nil =>
            wait_score[Event](terminal_rates, terminal_elapsed)
        D.Cons(step, rest) =>
            let first <- jump_score[Event](step.rates, step.jump.elapsed, step.jump.event)
            let tail <- path_score[Event](rest, terminal_rates, terminal_elapsed)
            return first + tail
```
