---
title: Reading one contrast of two sensors
description: A one-column matrix with entries 1 and -1 subtracts the second channel from the first, so the row (5, 2) has the coordinate 3.
---

How does [`coordinates`](../noise.qvr.md) read a single linear combination of the channels from a recording? It multiplies the recording on the right by a matrix with a row for each channel and a column for each combination, so a one-column matrix with entries $1$ and $-1$ subtracts the second channel from the first.

The example assumes one time sample with the channel values $5$ and $2$. The calculation is $5 \cdot 1 + 2 \cdot (-1) = 3$, and the test checks that value exactly. The column used here does not have unit length, which `coordinates` permits, though a column passed to `referenced_gaussian` as a basis must be normalized.

```qvr
import electrophysiology.noise as N

define contrast() : Real !{} =
    let centered <- N.coordinates[1, 2, 1]([[5.0, 2.0]], [[1.0], [-1.0]])
    return centered[0, 0]

test "the contrast subtracts the second sensor" =
    expect contrast() == 3 exactly
```
