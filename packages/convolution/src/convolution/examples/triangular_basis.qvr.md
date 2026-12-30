---
title: Evaluating a triangular basis function
description: The triangle peaks at lag two and vanishes at lag four.
---

This example evaluates a triangular kernel at its peak and at its end. `triangle_value` in the [root module](../../convolution.qvr.md) takes the lag of the peak, the lag of the end and the lag at which to evaluate. For a peak at two seconds and an end at four, the kernel is $\min(\ell/2,\ (4 - \ell)/2)$ between zero and four, so it is one at lag two and zero at lag four. The test requires both values exactly.

```qvr
import convolution as C

test "the triangle has a unit peak and a zero endpoint" =
    expect C.triangle_value(2.0, 4.0, 2.0) == 1 exactly
    expect C.triangle_value(2.0, 4.0, 4.0) == 0 exactly
```
