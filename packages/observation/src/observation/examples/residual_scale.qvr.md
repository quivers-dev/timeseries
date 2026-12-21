---
title: Checking a Gaussian residual scale
description: Gaussian residuals have positive standard deviation. A zero scale cannot define that density.
---

Which scales can define a Gaussian residual density? The density divides by its standard deviation, so the scale must be positive and finite. [`positive_sd`](../series.qvr.md) is the check that the series likelihoods apply to a scale, and the test below confirms that it accepts one and refuses zero.

```qvr
import observation.series as O

test "a Gaussian scale is positive" [numbers=float64] =
    expect O.positive_sd(1.0)
    expect not O.positive_sd(0.0)
```
