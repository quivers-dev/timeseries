# History-dependent amplitude

`recovery` modifies an event's amplitude according to past drive. For event $i$, source $s$, history matrix $H$, and gain $g$, the adjusted amplitude equals

$$a'_{is}=\frac{a_{is}}{1+g\sum_j H_{ij}|d_{js}|}.$$

`causal_history` evaluates a lag weight only when $t_j<t_i$, assigning weight zero to coincident and future events. This lets the same attenuation rule apply to multiple channels with a common event history.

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
```
