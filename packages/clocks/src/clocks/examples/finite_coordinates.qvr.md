---
title: Checking clock coordinates
description: A finite coordinate admits an ordinary timestamp. A logarithm at zero gives negative infinity, so it fails the coordinate check.
---

A finite coordinate admits an ordinary timestamp. A logarithm at zero gives negative infinity, so it fails the coordinate check.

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
