---
title: Validating a spatial edge
description: The edge validator accepts a positive weight between distinct vertices. It refuses a self-loop.
---

The edge validator accepts a positive weight between distinct vertices. It refuses a self-loop.

```qvr
import spatial.support as S

define edge(second : Int) : Bool !{} =
    let e : S.Edges[1] = {first = [0], second = [second], weight = [1.0]}
    S.valid_edges[2, 1](e)

test "a graph edge has distinct endpoints" [numbers=float64] =
    expect edge(1)
    expect not edge(0)
```
