---
title: Support for elapsed time
description: A continuous duration likelihood requires a positive duration. The check accepts one second and refuses zero.
---

A continuous duration likelihood can score only some elapsed times. The laws of this package are densities on positive times, so a recorded duration must be positive and finite. [`positive`](../../chronometry.qvr.md#recorded-durations) is the check that the scorers apply, and the test below confirms that it accepts one second and refuses zero.

```qvr
import chronometry as C

test "elapsed time must be positive" =
    expect C.positive(1.0)
    expect not C.positive(0.0)
```
