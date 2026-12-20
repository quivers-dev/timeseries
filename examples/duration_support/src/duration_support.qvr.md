# Checking what can be scored

An observed response time must be positive. A timestamp can be zero, as at the origin of a recording clock. The two checks characterize different inputs.

```qvr
import chronometry as R
import clocks as C

test "zero is a clock coordinate and an invalid duration" [numbers=float64] =
    expect C.finite(0.0)
    expect not R.positive(0.0)
```
