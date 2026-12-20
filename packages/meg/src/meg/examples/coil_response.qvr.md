---
title: A point coil in a uniform field
description: The coil returns the field component along its normal, multiplied by its gain.
---

The coil returns the field component along its normal, multiplied by its gain.

```qvr
import meg.coils as M

define response() : Real !{} =
    let coil <- M.point([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0)
    M.respond[1](coil, [[3.0, 0.0, 4.0]])

test "only the normal component enters the response" =
    expect response() == 8 exactly
```
