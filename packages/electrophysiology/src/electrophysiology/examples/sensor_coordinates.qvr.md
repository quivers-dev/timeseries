---
title: Reading one contrast of two sensors
description: The linear contrast subtracts the second channel from the first. The input row contains five and two, so the contrast is three.
---

The linear contrast subtracts the second channel from the first. The input row contains five and two, so the contrast is three.

```qvr
import electrophysiology.noise as N

define contrast() : Real !{} =
    let centered <- N.coordinates[1, 2, 1]([[5.0, 2.0]], [[1.0], [-1.0]])
    return centered[0, 0]

test "the contrast subtracts the second sensor" =
    expect contrast() == 3 exactly
```
