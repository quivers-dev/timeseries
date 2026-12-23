---
title: "Conditioning predictions"
description: "Applies the segment-aware FIR filters recorded for a series to a model prediction, so that it matches the filtered data."
---

A model's prediction must be compared with the recording as it was filtered. Recordings are usually filtered before they are analyzed, and the filter changes the response that a model has to explain. If a recording has been high-pass filtered, for instance, then a slow predicted response will not match it unless the prediction is filtered as well. This module applies to a prediction the operations that a [series](https://github.com/quivers-dev/timeseries/blob/main/packages/timecourse/src/timecourse/series.qvr.md) records for its data.

## Filters within segments

A series is divided into segments, and a Boolean for each row says whether a segment starts there. A causal finite impulse response (FIR) filter with taps $b_0, \ldots, b_{q-1}$ gives

$$y_i = \sum_{\substack{0 \leq j < q\\ i - j \geq s(i)}} b_j\, x_{i-j},$$

where $s(i)$ is the first row of the segment that contains row $i$. The restriction keeps a filter from mixing the data on two sides of a break. Terms that would reach before the start of a segment are omitted and the remaining taps are not rescaled, which is equivalent to padding each segment with zeros, so the first $q - 1$ outputs of a segment are attenuated for a filter with unit gain.

If $F$ is the matrix of this operation, then the zero-phase version returns $F^{\mathsf T} F x$. Since $F^{\mathsf T}$ applies the same taps backward in time within each segment, the delays of the two passes cancel. Away from the ends of a segment, the result has the squared magnitude response of the taps.

`filtered` applies either version to one channel with the builtin `segmented_fir`. It does not check its inputs. No taps give an output of zeros, and an omitted term is never multiplied by a tap, so an infinite sample on one side of a break leaves the other side finite.

```qvr
import clocks as C
import clocks.grids as G
import convolution as Cv
import std.data as D
import std.math as Math
import timecourse.series as S

export define filtered[n : Nat, q : Nat](taps : Real[Fin q], phase : S.Phase, x : Real[Fin n], first : Bool[Fin n]) : Real[Fin n] !{} =
    case phase
        S.Causal =>
            return segmented_fir(x, taps, first)
        S.ZeroPhase =>
            let forward = segmented_fir(x, taps, first)
            return segmented_fir(forward, taps, first, transpose=true)

```

## Recorded operations

`conditioned` applies the steps recorded for a series to a prediction at the same times, in their original order, and filters each of the $k$ channels independently. It reads only the segment starts and the steps of the series. A shift of the clock has already been taken into account when the prediction was evaluated at those times, so it leaves the values alone.

Two steps are refused. A filter with a tap that is not finite gives `InvalidParameters`. A resampling step gives `Unreproducible`, whatever its method, since repeating it would require the prediction on the original grid. An analysis can avoid this by predicting the signal at its original rate and reducing the rate of both. Once a step has been refused, the later steps are not applied.

A recorded filter holds its taps as an array of any length $q$, and `conditioned` passes that array to the builtin as it is. A filter may thus have more taps than the series has rows, in which case the taps beyond the first $n$, for a series of $n$ rows, have no effect, since tap $j$ only ever multiplies a sample $j$ rows after the start of a segment.

```qvr
define filter_channels[n : Nat, k : Nat, q : Nat](taps : Real[Fin q], phase : S.Phase, x : Real[Fin n, Fin k], first : Bool[Fin n]) : Real[Fin n, Fin k] !{} =
    case phase
        S.Causal =>
            return segmented_fir(x, taps, first, axis=0)
        S.ZeroPhase =>
            let forward = segmented_fir(x, taps, first, axis=0)
            return segmented_fir(forward, taps, first, axis=0, transpose=true)

define apply_steps[n : Nat, k : Nat](steps : D.List[S.Step], x : Real[Fin n, Fin k], first : Bool[Fin n]) : D.Result[Cv.Problem, Real[Fin n, Fin k]] !{} =
    let start : D.Result[Cv.Problem, Real[Fin n, Fin k]] = D.Ok(x)
    D.fold_left[S.Step, D.Result[Cv.Problem, Real[Fin n, Fin k]]](apply_step, start, steps)
where
    define apply_step(state : D.Result[Cv.Problem, Real[Fin n, Fin k]], step : S.Step) : D.Result[Cv.Problem, Real[Fin n, Fin k]] !{} =
        case state
            D.Err(_) =>
                return state
            D.Ok(current) =>
                case step
                    S.Shifted(_) =>
                        return state
                    S.Resampled(_, _, _) =>
                        return D.Err(Cv.Unreproducible)
                    S.Filtered[q](taps, phase) =>
                        let infinity <- Math.inf()
                        let invalid = sum(select(abs(taps) < infinity, 0, 1))
                        if invalid == 0 then
                            let next <- filter_channels[n, k, q](taps, phase, current, first)
                            return D.Ok(next)
                        else
                            return D.Err(Cv.InvalidParameters)

export define conditioned[C0 : Type, n : Nat, k : Nat](reference : S.Series[C0, n, k], prediction : Real[Fin n, Fin k]) : D.Result[Cv.Problem, Real[Fin n, Fin k]] !{} =
    case reference
        S.Series(_, _, _, first, steps) =>
            apply_steps[n, k](steps, prediction, first)
```

## Examples

The tests compare filtered values with exact values worked out by hand, so each fails on any difference at the rows it checks. The first filters the samples $(2, 4, 6)$ with the taps $(0.5, 0.5)$. Without a restart the causal output is $(1, 3, 5)$, and with a restart at the third sample the last output is 3 and the zero-phase output is $(2, 1.5, 1.5)$. The same example runs in exact rational arithmetic.

The second test applies a causal and then a zero-phase recorded filter, both with the taps $(0.5, 0.5)$, to two channels in two segments, and its expected values distinguish the order of the two steps. Since equal taps cannot distinguish the order of the taps within a filter, the test also runs the same series through one causal and one zero-phase recorded filter with the unequal taps $(0.25, 0.75)$. The causal output of the first channel is $(0.5, 2.5, 4.5, 2, 8.5)$, that of the second channel is five times as large, and the zero-phase output of the first channel is $(2, 4, 1.125, 6.875, 2.125)$.

The third test uses the taps $(1, 2, 3)$ through `filtered` and an infinite first sample, and requires the outputs after the break to be 3 and 13. The fourth checks that empty time and tap axes are preserved. The last requires `Unreproducible` for a resampling step and `InvalidParameters` for a recorded filter with an infinite tap.

```qvr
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
    let taps = [0.5, 0.5]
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

define asymmetric_recorded_taps() : Bool !{} =
    let run : C.Run = {session = "s", run = "r"}
    let clock = C.MetricClock(Recording, run, "sampling", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid : G.Grid[Recording, 5] = G.Grid(clock, 0.0, rate)
    let taps = [0.25, 0.75]
    let causal : D.List[S.Step] = D.Cons(S.Filtered(taps, S.Causal), D.Nil)
    let zero_phase : D.List[S.Step] = D.Cons(S.Filtered(taps, S.ZeroPhase), D.Nil)
    let x = [[2.0, 10.0], [4.0, 20.0], [6.0, 30.0], [8.0, 40.0], [10.0, 50.0]]
    let observed = [[true, true], [true, true], [true, true], [true, true], [true, true]]
    let starts = [true, false, false, true, false]
    let forward : S.Series[Recording, 5, 2] = S.Series(grid, x, observed, starts, causal)
    let both_ways : S.Series[Recording, 5, 2] = S.Series(grid, x, observed, starts, zero_phase)
    let once <- conditioned[Recording, 5, 2](forward, x)
    let twice <- conditioned[Recording, 5, 2](both_ways, x)
    case (once, twice)
        (D.Ok(y), D.Ok(z)) =>
            let expected_y = [[0.5, 2.5], [2.5, 12.5], [4.5, 22.5], [2.0, 10.0], [8.5, 42.5]]
            let expected_z = [2.0, 4.0, 1.125, 6.875, 2.125]
            let y_error = sum over i : Fin 5. sum over j : Fin 2. abs(y[i, j] - expected_y[i, j])
            let z_error = sum over i : Fin 5. abs(z[i, 0] - expected_z[i])
            return y_error == 0.0 && z_error == 0.0
        _ =>
            return false

test "recorded filters preserve tap order and reset both phases in each channel" [numbers=float64] =
    expect segmented_channels()
    expect asymmetric_recorded_taps()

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
    let infinity <- Math.inf()
    let taps : Real[Fin 2] = [0.5, infinity]
    let infinite_steps : D.List[S.Step] = D.Cons(S.Filtered(taps, S.Causal), D.Nil)
    let infinite_source : S.Series[Recording, 2, 1] = S.Series(grid, [[0.0], [0.0]], [[true], [true]], [true, false], infinite_steps)
    let infinite_tap <- conditioned[Recording, 2, 1](infinite_source, [[1.0], [2.0]])
    case (result, infinite_tap)
        (D.Err(Cv.Unreproducible), D.Err(Cv.InvalidParameters)) =>
            return true
        _ =>
            return false

test "conditioning refuses an unreproducible resampling step" [numbers=float64] =
    expect unknown_resampling()
```

## Laws of the recorded steps

Two laws relate the recorded steps to one another. First, filters compose by convolving their taps: within a segment, a causal filter with taps $a$ followed by one with taps $b$ is the causal filter with taps $a * b$, since the omitted terms of both passes reach before the start of the segment. Second, a zero-phase filter is a causal filter followed by the same filter run backward in time: on a single segment, $F^{\mathsf T} = J F J$ for the reversal $J$, because $F$ is constant along its diagonals. The first property checks the composition through `conditioned` on a recorded history of two causal steps, on two channels in two segments. The second checks the zero-phase identity through `filtered` on a single segment of six samples. Each draws 40 cases of taps and samples and compares to within $10^{-12}$ relative to the size of the samples and the taps.

```qvr
define composed(a : Real[Fin 2], b : Real[Fin 2], x : Real[Fin 5, Fin 2]) : Bool !{} =
    let run : C.Run = {session = "s", run = "r"}
    let clock = C.MetricClock(Recording, run, "sampling", 1.0)
    let rate : G.Rate = {numerator = 1, denominator = 1}
    let grid : G.Grid[Recording, 5] = G.Grid(clock, 0.0, rate)
    let observed = [[true, true], [true, true], [true, true], [true, true], [true, true]]
    let starts = [true, false, false, true, false]
    let first_taps = [a[0], a[1]]
    let second_taps = [b[0], b[1]]
    let convolved = [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1]]
    let cascade : D.List[S.Step] = D.Cons(S.Filtered(first_taps, S.Causal), D.Cons(S.Filtered(second_taps, S.Causal), D.Nil))
    let single : D.List[S.Step] = D.Cons(S.Filtered(convolved, S.Causal), D.Nil)
    let twice : S.Series[Recording, 5, 2] = S.Series(grid, x, observed, starts, cascade)
    let once : S.Series[Recording, 5, 2] = S.Series(grid, x, observed, starts, single)
    let left <- conditioned[Recording, 5, 2](twice, x)
    let right <- conditioned[Recording, 5, 2](once, x)
    let size = (1.0 + sum(sum(abs(x)))) * (1.0 + sum(abs(a))) * (1.0 + sum(abs(b)))
    case (left, right)
        (D.Ok(y), D.Ok(z)) =>
            return sum(sum(abs(y - z))) <= 1e-12 * size
        _ =>
            return false

property "two recorded causal filters are one filter with the convolved taps" [numbers=float64, cases=40, seed=79, size=3] forall (a : Real[Fin 2], b : Real[Fin 2], x : Real[Fin 5, Fin 2]) =
    expect composed(a, b, x)

define reversed_pass(taps : Real[Fin 3], x : Real[Fin 6]) : Bool !{} =
    let start = [true, false, false, false, false, false]
    let both <- filtered[6, 3](taps, S.ZeroPhase, x, start)
    let forward <- filtered[6, 3](taps, S.Causal, x, start)
    let flipped = for i : Fin 6. forward[5 - i]
    let backward <- filtered[6, 3](taps, S.Causal, flipped, start)
    let unflipped = for i : Fin 6. backward[5 - i]
    let size = (1.0 + sum(abs(x))) * (1.0 + sum(abs(taps))) * (1.0 + sum(abs(taps)))
    return sum(abs(both - unflipped)) <= 1e-12 * size

property "a zero-phase filter is the causal filter followed by its time reverse" [numbers=float64, cases=40, seed=83, size=3] forall (taps : Real[Fin 3], x : Real[Fin 6]) =
    expect reversed_pass(taps, x)
```
