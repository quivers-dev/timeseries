---
title: Support for elapsed time
description: A continuous duration likelihood requires a positive duration. The check accepts one second and refuses zero.
---

A continuous duration likelihood requires a positive duration. The check accepts one second and refuses zero.

```qvr
import chronometry as C

test "elapsed time must be positive" =
    expect C.positive(1.0)
    expect not C.positive(0.0)
```
