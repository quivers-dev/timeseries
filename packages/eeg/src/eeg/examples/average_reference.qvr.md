---
title: An average reference for two electrodes
description: The average reference subtracts half the sum of the two channel values from each channel.
---

This example applies the average reference to a recording with two electrodes. For $C$ electrodes, [`eeg.reference`](../reference.qvr.md) defines it as the matrix $R = I - \mathbf{1}\mathbf{1}^{\mathsf T}/C$, which subtracts the mean of all electrodes from each one. With $C = 2$, the mean is half the sum of the two channel values, so each diagonal entry of $R$ is $1/2$ and each off-diagonal entry is $-1/2$.

The test below builds the matrix for two electrodes, whose integer labels are both 1 here because `average` uses only their number, and checks one diagonal entry to within $10^{-12}$. It thus illustrates the call, and it would not detect an error in the off-diagonal entries.

```qvr
import eeg.reference as E

define diagonal() : Real !{} =
    let operator <- E.average[2]([1, 1])
    return operator[0, 0]

test "the two-channel average reference has a half on the diagonal" [numbers=float64] =
    expect diagonal() == 0.5 within 1e-12

define off_diagonal() : Real !{} =
    let operator <- E.average[2]([1, 1])
    return operator[0, 1]

test "the two-channel average reference has minus a half off the diagonal" [numbers=float64] =
    expect off_diagonal() == -0.5 within 1e-12
```
