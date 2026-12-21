# Checking what can be scored

Is every number that a clock can read also a valid response time? A timestamp can be zero, as at the origin of a recording clock, while an observed response time must be positive. The two packages thus apply different checks: `clocks.finite` accepts any finite coordinate, and `chronometry.positive` accepts only a finite duration greater than zero. The test below imports both packages as an external client would and checks the two predicates at zero.

```qvr
import chronometry as R
import clocks as C

test "zero is a clock coordinate and an invalid duration" [numbers=float64] =
    expect C.finite(0.0)
    expect not R.positive(0.0)
```
