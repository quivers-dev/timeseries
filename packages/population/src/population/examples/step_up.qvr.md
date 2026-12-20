---
title: Selecting hypotheses by a step-up rule
description: At level 0.05, a probability of 0.01 passes the first ranked threshold for two hypotheses. The probability of 0.20 exceeds the second.
---

At level 0.05, a probability of 0.01 passes the first ranked threshold for two hypotheses. The probability of 0.20 exceeds the second.

```qvr
import population.thresholds as T

define selected() : Bool !{} =
    let picked <- T.benjamini_hochberg[2]([0.01, 0.20], 0.05)
    return picked[0] && not picked[1]

test "only the smaller probability is selected" =
    expect selected()
```
