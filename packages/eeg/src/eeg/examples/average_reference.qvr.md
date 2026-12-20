---
title: An average reference for two electrodes
description: The average reference subtracts half the sum of the two channel values from each channel.
---

The average reference subtracts half the sum of the two channel values from each channel.

```qvr
import eeg.reference as E

define diagonal() : Real !{} =
    let operator <- E.average[2]([1, 1])
    return operator[0, 0]

test "the two-channel average reference has a half on the diagonal" =
    expect diagonal() == 1/2 exactly
```
