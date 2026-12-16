# Conditioning predictions

A prediction and the series it explains must undergo the same recorded conditioning. The causal finite impulse response filter at sample $i$ is $\sum_j b_j x_{i-j}$, where terms crossing a segment start contribute zero. The zero-phase version applies the causal filter forward and then backward within each segment.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import std.data as D
import std.math as Math
import timecourse.series as S

define taps_as_list[q : Nat](taps : Real[Fin q], index : Int) : D.List[Real] !{} =
    if index < length(taps) then
        let rest <- taps_as_list[q](taps, index + 1)
        return D.Cons(taps[index], rest)
    else
        return D.Nil

define filter_at[n : Nat](taps : D.List[Real], x : Real[Fin n], first : Bool[Fin n], before : Int, total : Real) : Real !{} =
    case taps
        D.Nil =>
            return total
        D.Cons(tap, rest) =>
            if before >= 0 then
                let updated = total + tap * x[before]
                if first[before] then
                    return updated
                else
                    filter_at[n](rest, x, first, before - 1, updated)
            else
                return total

define causal[n : Nat](taps : D.List[Real], x : Real[Fin n], first : Bool[Fin n]) : Real[Fin n] !{} =
    let indices = for i : Fin n. i
    traverse(indices, i -> filter_at(taps, x, first, i, 0.0))

define filter_list[n : Nat](taps : D.List[Real], phase : S.Phase, x : Real[Fin n], first : Bool[Fin n]) : Real[Fin n] !{} =
    let forward <- causal[n](taps, x, first)
    case phase
        S.Causal =>
            return forward
        S.ZeroPhase =>
            let count = length(x)
            let backwards = for i : Fin n. forward[count - 1 - i]
            let reversed_starts = for i : Fin n. i == 0 || first[min(count - 1, count - i)]
            let backward <- causal[n](taps, backwards, reversed_starts)
            return for i : Fin n. backward[count - 1 - i]

export define filtered[n : Nat, q : Nat](taps : Real[Fin q], phase : S.Phase, x : Real[Fin n], first : Bool[Fin n]) : Real[Fin n] !{} =
    let coefficients <- taps_as_list[q](taps, 0)
    filter_list[n](coefficients, phase, x, first)
```

## Recorded operations

`conditioned` applies recorded filters in their original order. The prediction is already evaluated on the reference grid, so a recorded clock shift requires no modification to its values. A resampling operation requires the original signal and a reproducible method, and `conditioned` reports `Unreproducible` when it encounters one.

```qvr
define valid_taps(taps : D.List[Real]) : Bool !{} =
    case taps
        D.Nil =>
            return true
        D.Cons(tap, tail) =>
            let finite <- Math.finite(tap)
            if finite then
                valid_taps(tail)
            else
                return false

define filter_column[n : Nat, k : Nat](taps : D.List[Real], phase : S.Phase, x : Real[Fin n, Fin k], first : Bool[Fin n], channel : Int) : Real[Fin n] !{} =
    let column = for i : Fin n. x[i, channel]
    filter_list[n](taps, phase, column, first)

define apply_steps[n : Nat, k : Nat](steps : D.List[S.Step], x : Real[Fin n, Fin k], first : Bool[Fin n]) : D.Result[Cv.Problem, Real[Fin n, Fin k]] !{} =
    case steps
        D.Nil =>
            return D.Ok(x)
        D.Cons(S.Shifted(_), rest) =>
            apply_steps[n, k](rest, x, first)
        D.Cons(S.Resampled(_, _, _), _) =>
            return D.Err(Cv.Unreproducible)
        D.Cons(S.Filtered(taps, phase), rest) =>
            let valid <- valid_taps(taps)
            if valid then
                let indices = for channel : Fin k. channel
                let columns <- traverse(indices, channel -> filter_column(taps, phase, x, first, channel))
                let next = for i : Fin n. for channel : Fin k. columns[channel, i]
                apply_steps[n, k](rest, next, first)
            else
                return D.Err(Cv.InvalidParameters)

export define conditioned[C0 : Type, n : Nat, k : Nat](reference : S.Series[C0, n, k], prediction : Real[Fin n, Fin k]) : D.Result[Cv.Problem, Real[Fin n, Fin k]] !{} =
    case reference
        S.Series(_, _, _, first, steps) =>
            apply_steps[n, k](steps, prediction, first)

define causal_examples() : Bool !{} =
    let no_restart <- filtered[3, 2]([0.5, 0.5], S.Causal, [2.0, 4.0, 6.0], [true, false, false])
    let restarted <- filtered[3, 2]([0.5, 0.5], S.Causal, [2.0, 4.0, 6.0], [true, false, true])
    let two_pass <- filtered[3, 2]([0.5, 0.5], S.ZeroPhase, [2.0, 4.0, 6.0], [true, false, true])
    return no_restart[0] == 1.0 && no_restart[1] == 3.0 && no_restart[2] == 5.0 && restarted[2] == 3.0 && two_pass[0] == 2.0 && two_pass[1] == 1.5 && two_pass[2] == 1.5

test "causal and zero-phase filtering restart at each segment" [numbers=float64] =
    expect causal_examples()

family Recording : Type
    constructor Recording : Recording

define unknown_resampling() : Bool !{} =
    let run : C.Run = {session = "s", run = "r"}
    let clock = C.MetricClock(Recording, run, "sampling", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid : G.Grid[Recording, 2] = G.Grid(clock, 0.0, rate)
    let steps : D.List[S.Step] = D.Cons(S.Resampled(rate, rate, "unregistered"), D.Nil)
    let source : S.Series[Recording, 2, 1] = S.Series(grid, [[0.0], [0.0]], [[true], [true]], [true, false], steps)
    let result <- conditioned[Recording, 2, 1](source, [[1.0], [2.0]])
    case result
        D.Err(Cv.Unreproducible) =>
            return true
        _ =>
            return false

test "conditioning refuses an unreproducible resampling step" [numbers=float64] =
    expect unknown_resampling()
```
