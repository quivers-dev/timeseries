---
title: Intersecting intervals at a boundary
description: The overlap operation returns the common interior of the intervals. Two intervals that only touch have no overlap.
---

The overlap operation returns the common interior of the intervals. Two intervals that only touch have no overlap.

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
