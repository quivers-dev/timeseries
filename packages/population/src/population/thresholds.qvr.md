---
title: "The false discovery rate"
description: "The Benjamini–Hochberg step-up procedure, returning a rejection decision for each p-value in its original order."
---

An analysis that tests many hypotheses at a fixed level rejects some true ones by chance. [Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) propose to control the false discovery rate, the expected proportion of rejected hypotheses that are true.

Let $p_{(1)} \leq \cdots \leq p_{(m)}$ be the ordered $p$-values of $m$ tests, and let $q$ be the desired rate. The procedure finds

$$k = \max\Big\{ i : p_{(i)} \leq \frac{i}{m}\, q \Big\}$$

and rejects the hypotheses with the $k$ smallest $p$-values, or none if there is no such $i$. A $p$-value may thus exceed its own bound and still be rejected because a larger one meets its bound. If the tests are independent, the false discovery rate is at most $q$. This also holds under some forms of positive dependence ([Benjamini & Yekutieli, 2001](https://doi.org/10.1214/aos/1013699998)).

`benjamini_hochberg` returns a decision for each test in the original order. It expects at least one $p$-value, with all of them between zero and one.

```qvr
export define benjamini_hochberg[Tests : Nat](
    probabilities : Real[Fin Tests], level : Real,
) : Bool[Fin Tests] !{} =
    let ordered = sort(probabilities)
    let ranks = cumsum(1.0 + 0.0 * ordered)
    let boundary = (level / max(ranks)) * ranks
    let cutoff = max(select(ordered <= boundary, ordered, -1.0))
    return probabilities <= cutoff
```

## Example

At $q = 0.05$, the $p$-values $0.01, 0.02, 0.03, 0.5$ have bounds $0.0125, 0.025, 0.0375, 0.05$. The largest index that meets its bound is 3, so all but the last are rejected.

```qvr
define step_up_example() : Bool !{} =
    let rejected <- benjamini_hochberg[4]([0.5, 0.03, 0.01, 0.02], 0.05)
    return not rejected[0] && rejected[1] && rejected[2] && rejected[3]

test "step up returns decisions in the original order" [numbers=float64] =
    expect step_up_example()
```

## References

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 57(1), 289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
