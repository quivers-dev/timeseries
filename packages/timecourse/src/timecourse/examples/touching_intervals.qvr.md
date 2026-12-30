---
title: Intersecting intervals at a boundary
description: Two intervals that share only an endpoint have no intersection, and two that overlap intersect in their common part.
---

Consecutive fixations or words are often recorded so that one ends at the moment the next begins, and an analysis that restricts one of them to the other must not find a shared moment of zero length at the boundary. Under the half-open reading of [`timecourse.intervals`](../intervals.qvr.md), $[0, 1)$ and $[1, 2)$ have no moment in common, and so `intersect` returns `D.None` for them. The test below checks that case, and it checks that $[0, 2)$ and $[1, 3)$ intersect in $[1, 2)$.

```qvr
import timecourse.intervals as I
import std.data as D

define widths() : Bool !{} =
    let touching <- I.intersect((0.0, 1.0), (1.0, 2.0))
    let overlap <- I.intersect((0.0, 2.0), (1.0, 3.0))
    case (touching, overlap)
        (D.None, D.Some((a, b))) =>
            return a == 1.0 && b == 2.0
        _ =>
            return false

test "only positive-width intersections are returned" [numbers=float64] =
    expect widths()
```
