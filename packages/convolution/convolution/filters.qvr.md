# Conditioning predictions

A prediction and the series it explains must undergo the same recorded conditioning. The causal finite impulse response filter at sample $i$ is $\sum_j b_j x_{i-j}$, where terms crossing a segment start contribute zero. The zero-phase version applies the causal filter forward and then backward within each segment.
Each tap updates all samples and channels together. A sample stops accumulating taps after it reads its segment start.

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

define filter_taps[n : Nat, k : Nat](taps : D.List[Real], x : Real[Fin n, Fin k], first : Bool[Fin n], positions : Int[Fin n], active : Bool[Fin n], total : Real[Fin n, Fin k]) : Real[Fin n, Fin k] !{} =
    case taps
        D.Nil =>
            return total
        D.Cons(tap, rest) =>
            let included = for i : Fin n. for channel : Fin k. active[i]
            let previous = for i : Fin n. for channel : Fin k. x[positions[i], channel]
            let values = select(included, previous, 0.0)
            let weights = select(included, tap, 0.0)
            let updated = select(included, total + weights * values, total)
            let earlier = select(positions > 0, positions - 1, 0)
            let remaining = for i : Fin n. active[i] && positions[i] > 0 && not first[positions[i]]
            filter_taps[n, k](rest, x, first, earlier, remaining, updated)

define causal[n : Nat, k : Nat](taps : D.List[Real], x : Real[Fin n, Fin k], first : Bool[Fin n]) : Real[Fin n, Fin k] !{} =
    let positions = for i : Fin n. i
    let active = for i : Fin n. true
    let initial = for i : Fin n. for channel : Fin k. 0.0
    filter_taps[n, k](taps, x, first, positions, active, initial)

define filter_list[n : Nat, k : Nat](taps : D.List[Real], phase : S.Phase, x : Real[Fin n, Fin k], first : Bool[Fin n]) : Real[Fin n, Fin k] !{} =
    let forward <- causal[n, k](taps, x, first)
    case phase
        S.Causal =>
            return forward
        S.ZeroPhase =>
            let count = length(first)
            let backwards = for i : Fin n. for channel : Fin k. forward[count - 1 - i, channel]
            let reversed_starts = for i : Fin n. i == 0 || first[min(count - 1, count - i)]
            let backward <- causal[n, k](taps, backwards, reversed_starts)
            return for i : Fin n. for channel : Fin k. backward[count - 1 - i, channel]

export define filtered[n : Nat, q : Nat](taps : Real[Fin q], phase : S.Phase, x : Real[Fin n], first : Bool[Fin n]) : Real[Fin n] !{} =
    let coefficients <- taps_as_list[q](taps, 0)
    let column = for i : Fin n. [x[i]]
    let result <- filter_list[n, 1](coefficients, phase, column, first)
    return for i : Fin n. result[i, 0]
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
                let next <- filter_list[n, k](taps, phase, x, first)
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

test "segmented filtering also supports exact rational inputs" [numbers=exact] =
    expect causal_examples()

family Recording : Type
    constructor Recording : Recording

define segmented_channels() : Bool !{} =
    let run : C.Run = {session = "s", run = "r"}
    let clock = C.MetricClock(Recording, run, "sampling", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid : G.Grid[Recording, 5] = G.Grid(clock, 0.0, rate)
    let taps = D.Cons(0.5, D.Cons(0.5, D.Nil))
    let steps : D.List[S.Step] = D.Cons(S.Filtered(taps, S.Causal), D.Cons(S.Filtered(taps, S.ZeroPhase), D.Nil))
    let x = [[2.0, 10.0], [4.0, 20.0], [6.0, 30.0], [8.0, 40.0], [10.0, 50.0]]
    let reference : S.Series[Recording, 5, 2] = S.Series(grid, x, [[true, true], [true, true], [true, true], [true, true], [true, true]], [true, false, false, true, false], steps)
    let results <- conditioned[Recording, 5, 2](reference, x)
    case results
        D.Ok(value) =>
            return value[0, 0] == 1.25 && value[1, 0] == 3.0 && value[2, 0] == 2.0 && value[3, 0] == 4.25 && value[4, 0] == 3.25 && value[0, 1] == 6.25 && value[3, 1] == 21.25 && value[4, 1] == 16.25
        D.Err(_) =>
            return false

define ignores_inactive_taps() : Bool !{} =
    let infinite <- Math.inf()
    let filtered_values <- filtered[4, 3]([1.0, 2.0, 3.0], S.Causal, [infinite, 1.0, 3.0, 7.0], [true, false, true, false])
    return filtered_values[0] == infinite && filtered_values[1] == infinite && filtered_values[2] == 3.0 && filtered_values[3] == 13.0

test "recorded filters preserve tap order and reset both phases in each channel" [numbers=float64] =
    expect segmented_channels()

test "filtering omits a nonfinite sample across a segment boundary" [numbers=float64] =
    expect ignores_inactive_taps()

define empty_filters() : Bool !{} =
    let no_samples <- filtered[0, 2]([0.5, 0.5], S.ZeroPhase, [], [])
    let no_taps <- filtered[2, 0]([], S.Causal, [1.0, 2.0], [true, false])
    return length(no_samples) == 0 && no_taps[0] == 0.0 && no_taps[1] == 0.0

test "filtering preserves empty time and tap axes" [numbers=float64] =
    expect empty_filters()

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
