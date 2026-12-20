---
title: Correlation with a constant series
description: The centered norm of a constant series is zero. The correlation is undefined in this case.
---

The centered norm of a constant series is zero. The correlation is undefined in this case.

```qvr
import patterns.intersubject as P
import std.data as D

define constant_refused() : Bool !{} =
    let result <- P.correlation[2]([1.0, 1.0], [0.0, 1.0])
    case result
        D.None =>
            return true
        D.Some(_) =>
            return false

test "a constant series gives no correlation" [numbers=float64] =
    expect constant_refused()
```
