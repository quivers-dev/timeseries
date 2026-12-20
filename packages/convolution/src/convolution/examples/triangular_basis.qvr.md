---
title: Evaluating a triangular basis function
description: The triangle peaks at lag two and vanishes at lag four.
---

The triangle peaks at lag two and vanishes at lag four.

```qvr
import convolution as C

test "the triangle has a unit peak and a zero endpoint" =
    expect C.triangle_value(2.0, 4.0, 2.0) == 1 exactly
    expect C.triangle_value(2.0, 4.0, 4.0) == 0 exactly
```
