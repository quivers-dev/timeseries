---
title: Selecting hypotheses by a step-up rule
description: At level 0.05, a probability of 0.01 passes the first ranked threshold for two hypotheses. The probability of 0.20 exceeds the second.
---

This example applies [`benjamini_hochberg`](../thresholds.qvr.md) at level 0.05 to two hypotheses whose $p$-values are 0.01 and 0.20. With two tests, the ranked bounds are $0.025$ and $0.05$. The smaller value is at most the first bound and the larger exceeds the second, and so the rule selects the first hypothesis alone.

The test below makes the call and expects a rejection at the first position and none at the second.

```qvr
import population.thresholds as T

define selected() : Bool !{} =
    let picked <- T.benjamini_hochberg[2]([0.01, 0.20], 0.05)
    return picked[0] && not picked[1]

test "only the smaller probability is selected" =
    expect selected()
```
