---
title: A point coil in a uniform field
description: The coil returns the field component along its normal, multiplied by its gain.
---

Which part of a magnetic field does a small magnetometer report? [`meg.coils`](../coils.qvr.md) models it as a point coil with a position, a normal, and a gain, whose response is the gain times the component of the field along the normal.

The test below places a coil with normal $z$ and gain 2 in the field $(3, 0, 4)$, which is passed directly as the value at the coil's one point. The $x$ component does not enter, and the response is $2 \times 4 = 8$. The test requires this value exactly, with no tolerance.

```qvr
import meg.coils as M

define response() : Real !{} =
    let coil <- M.point([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0)
    M.respond[1](coil, [[3.0, 0.0, 4.0]])

test "only the normal component enters the response" =
    expect response() == 8 exactly
```
