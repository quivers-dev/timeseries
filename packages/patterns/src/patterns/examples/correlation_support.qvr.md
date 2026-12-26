---
title: Correlation with a constant series
description: The centered norm of a constant series is zero. The correlation is undefined in this case.
---

This example checks what [`correlation`](../intersubject.qvr.md) returns when one of the two series does not vary. The Pearson correlation divides by the product of the two centered norms, and the centered norm of a constant series is zero, so the correlation is undefined in this case.

The test below passes the constant series $(1, 1)$ and the varying series $(0, 1)$ and expects `None`.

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
