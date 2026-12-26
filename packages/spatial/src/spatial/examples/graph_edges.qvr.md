---
title: Validating a spatial edge
description: The edge validator accepts a positive weight between distinct vertices. It refuses a self-loop.
---

This example checks which single edges [`valid_edges`](../support.qvr.md) accepts on a support of two locations. The helper `edge` below builds one edge of unit weight from location 0 to the location given as its argument and validates it against two locations.

The test expects the edge from 0 to 1 to be accepted, since its endpoints are distinct and in range and its weight is finite and nonnegative. It expects the edge from 0 to 0 to be refused, since a self-loop has identical endpoints.

```qvr
import spatial.support as S

define edge(second : Int) : Bool !{} =
    let e : S.Edges[1] = {first = [0], second = [second], weight = [1.0]}
    S.valid_edges[2, 1](e)

test "a graph edge has distinct endpoints" [numbers=float64] =
    expect edge(1)
    expect not edge(0)
```
