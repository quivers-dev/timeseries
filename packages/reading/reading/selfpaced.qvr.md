# Self-paced presentation

A region becomes available once the participant advances from every
earlier region. If the previous dwell times are $d_1,\ldots,d_{i-1}$,
the reveal time of $i$ is $\sum_{j<i}d_j$ relative to the start of the
trial. The first region is available at zero. A timeout is a lower bound
on a duration and can be scored with the chronometry event law.

```qvr
import chronometry as C

export define reveal_clock[Region : Nat](intervals : Real[Fin Region]) : Real[Fin Region] !{} =
    return cumsum(intervals) - intervals

export define timeout(deadline : Real) : C.Duration !{} =
    return C.AtLeast(deadline)
```

```qvr
define reveal_fixture() : Bool !{} =
    let reveal <- reveal_clock[2]([0.3, 0.4])
    return reveal[0] == 0.0 && abs(reveal[1] - 0.3) < 1e-12

test "the next region becomes available after the current dwell" [numbers=float64] =
    expect reveal_fixture()
```
