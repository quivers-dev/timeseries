---
title: Checking clock coordinates
description: A finite coordinate is an ordinary timestamp. Negative infinity is not a number that a clock can read, so it fails the coordinate check.
---

A reading, a unit, or an offset of a clock must be a finite real number, but a computation that produces one of them, such as a logarithm at zero, can return an infinity that then passes as a timestamp. `finite` from [`clocks`](../../clocks.qvr.md) is the check that the checked constructors of the package apply to such numbers. This example assumes only the float64 number mode and evaluates the check at two values: zero, which is an ordinary timestamp, and negative infinity, which no clock can read.

The test below expects `finite(0.0)` to hold and `finite` of negative infinity to fail. It does not evaluate NaN or positive infinity.

```qvr
import clocks as C
import std.math as Math

define outside_domain() : Bool !{} =
    let infinity <- Math.inf()
    let valid <- C.finite(-infinity)
    return not valid

test "negative infinity is outside the clock domain" [numbers=float64] =
    expect C.finite(0.0)
    expect outside_domain()
```
