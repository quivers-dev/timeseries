---
title: Support for elapsed time
description: A continuous duration likelihood requires a positive duration. The check accepts one second and refuses zero.
---

A continuous duration likelihood can score only some elapsed times. The scorers of this package admit a recorded time only when it is positive and finite. [`positive`](../../chronometry.qvr.md#recorded-durations) is the check that they apply to each recorded time, and the test below checks that it accepts one second and refuses zero.

```qvr
import chronometry as C

test "elapsed time must be positive" =
    expect C.positive(1.0)
    expect not C.positive(0.0)
```
