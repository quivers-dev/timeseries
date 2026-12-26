---
title: "History-dependent amplitude"
description: "Divides each event's amplitude by the weighted drive of earlier events, so that responses can adapt before they are encoded."
---

A response may be smaller when similar stimuli came shortly before it. A linear model with fixed amplitudes cannot represent this, since in such a model the response to an event does not depend on other events. This module reduces each event's amplitude according to the events before it, after which the reduced amplitudes can be [encoded](encode.qvr.md) as usual.

## Divisive adaptation

Let $a_{is}$ be the amplitude of event $i$ at source $s$ and $d_{js}$ the drive that event $j$ delivered to that source. `recovery` returns

$$a'_{is} = \frac{a_{is}}{1 + g \sum_j W_{ij}\,|d_{js}|},$$

where $g \geq 0$ sets the strength of adaptation and $W_{ij} \geq 0$ is the weight of event $j$ in the history of event $i$. With $g = 0$ the amplitudes are unchanged. The drive is separate from the amplitude, so that the quantity that causes adaptation need not be the one that is adapted.

`recovery` does not check its arguments. With a nonnegative gain and nonnegative weights the denominator is at least one, but a negative gain or weight can make it zero or negative, and the caller is responsible for excluding that case.

`causal_history` builds $W$ from the event times and a function $w$ of lag,

$$W_{ij} = \begin{cases} w(t_i - t_j) & t_j < t_i\\ 0 & \text{otherwise,}\end{cases}$$

so that neither an event itself nor one that coincides with it enters its history. With $w(\ell) = e^{-\ell/\tau}$, for instance, adaptation wears off with time constant $\tau$. The same $W$ is used for every source. The differences $t_i - t_j$ are passed to $w$ as they are, so the times must be in the unit in which $w$ measures lag, and they need not be sorted.

The following block defines both functions.

```qvr
import convolution as Cv

export define recovery[Event : Nat, Source : Nat](
    amplitude : Real[Fin Event, Fin Source], drive : Real[Fin Event, Fin Source],
    history : Real[Fin Event, Fin Event], gain : Real,
) : Real[Fin Event, Fin Source] !{} =
    let past = matmul(history, abs(drive))
    return amplitude / (1.0 + gain * past)

export define causal_history[e : Nat](times : Real[Fin e], weight : Cv.Kernel) : Real[Fin e, Fin e] !{} =
    traverse(times, time -> history_row(time))
where
    define history_row(time : Real) : Real[Fin e] !{} =
        traverse(times, prior -> history_weight(time - prior))
    define history_weight(lag : Real) : Real !{} =
        if lag > 0.0 then
            weight(lag)
        else
            return 0.0
```

## Examples

In the first test, the second event follows a drive of magnitude 2 with weight 0.5. At a gain of 0.5, its amplitude of 3 is divided by 1.5, and the test requires the result to be exactly 2 and the first amplitude to remain 1. The drive of the second event itself, which is 3, does not enter either denominator.

The second test builds the history of three events at 0, 1 and 2 with $w(\ell) = e^{-\ell}$. It requires the diagonal entry of the first event and two entries above the diagonal to be exactly zero, and the weight of the first event in the history of the third to be $e^{-2}$ to within $10^{-12}$. The third test places events at 0, 1 and 1. Neither of the two simultaneous events enters the history of the other, and each has the first event in its history with weight $e^{-1}$.

```qvr
define recovery_example() : Bool !{} =
    let scaled <- recovery[2, 1]([[1.0], [3.0]], [[-2.0], [3.0]], [[0.0, 0.0], [0.5, 0.0]], 0.5)
    return scaled[0, 0] == 1.0 && scaled[1, 0] == 2.0

define negative_exponential(lag : Real) : Real !{} =
    return exp(-lag)

define history_example() : Bool !{} =
    let history <- causal_history[3]([0.0, 1.0, 2.0], negative_exponential)
    return history[0, 0] == 0.0 && history[0, 1] == 0.0 && history[1, 2] == 0.0 && abs(history[2, 0] - exp(-2.0)) < 1e-12

test "attenuation is computed separately from the current drive" [numbers=float64] =
    expect recovery_example()

test "history weights only strictly earlier events" [numbers=float64] =
    expect history_example()

define tied_history() : Bool !{} =
    let history <- causal_history[3]([0.0, 1.0, 1.0], negative_exponential)
    return history[1, 2] == 0.0 && history[2, 1] == 0.0 && abs(history[1, 0] - exp(-1.0)) < 1e-12 && abs(history[2, 0] - exp(-1.0)) < 1e-12

test "events at the same time do not enter each other's history" [numbers=float64] =
    expect tied_history()
```
