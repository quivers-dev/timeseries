---
title: Intersecting intervals at a boundary
description: The overlap operation returns the common interior of the intervals. Two intervals that only touch have no overlap.
---

The overlap operation returns the common interior of the intervals. Two intervals that only touch have no overlap.

```qvr
import timecourse.intervals as I
import std.data as D

test "only positive-width intersections are returned" =
    expect I.intersect((0.0, 1.0), (1.0, 2.0)) == D.None
    expect I.intersect((0.0, 2.0), (1.0, 3.0)) == D.Some((1.0, 2.0))
```
