---
title: Checking a Gaussian residual scale
description: Gaussian residuals have positive standard deviation. A zero scale cannot define that density.
---

Gaussian residuals have positive standard deviation. A zero scale cannot define that density.

```qvr
import observation.series as O

test "a Gaussian scale is positive" [numbers=float64] =
    expect O.positive_sd(1.0)
    expect not O.positive_sd(0.0)
```
