---
title: "The false discovery rate"
description: "The Benjamini–Hochberg step-up procedure, returning a rejection decision for each p-value in its original order."
---

An analysis that tests many hypotheses at a fixed level rejects some true ones by chance. [Benjamini and Hochberg (1995, §2.1, p. 291)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) propose to control the false discovery rate, which is the expected proportion of the rejected hypotheses that are in fact true, with the proportion taken to be zero when nothing is rejected. This module implements their procedure (§3.1, procedure (1), p. 293) for a family of $p$-values.

Let $p_{(1)} \leq \cdots \leq p_{(m)}$ be the ordered $p$-values of $m$ tests, and let $q$ be the desired rate. The procedure finds

$$k = \max\Big\{ i : p_{(i)} \leq \frac{i}{m}\, q \Big\}$$

and rejects the hypotheses with the $k$ smallest $p$-values, or none if no index satisfies the inequality. Since $k$ is the largest such index, a $p$-value may exceed its own bound and still be rejected when a larger one meets its bound, and the procedure is called a step-up rule for this reason.

If the tests are independent, the false discovery rate is at most $q$ ([Benjamini and Hochberg, 1995, Theorem 1, p. 293](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)). The bound also holds under some forms of positive dependence ([Benjamini and Yekutieli, 2001, Theorem 1.2, p. 1168](https://doi.org/10.1214/aos/1013699998)). The package implements the rule and relies on these sources for the guarantee, which no test here checks.

`benjamini_hochberg` takes the $p$-values as `probabilities` and $q$ as `level`, and it returns a decision for each test in the original order. It sorts the values, takes the largest sorted value that meets its bound as a cutoff, and rejects every test whose $p$-value is at most that cutoff. Tied $p$-values thus receive the same decision.

The function has the empty effect row, and the type checker establishes that it returns one decision for each $p$-value. It expects at least one $p$-value, with all of them between zero and one, and it checks neither condition.

The function compares each sorted value with its bound through the non-strict inequality above multiplied through by $m$, that is $m\, p_{(i)} \leq i\, q$. In this form a largest $p$-value that equals $q$ meets its bound, since the two sides are then the same product, while $(q/m)\,m$ may round below $q$.

The comparison is still made in floating point, and each of its two products is rounded. It can thus accept a $p$-value that lies one unit in the last place above its exact bound: with $m = 4$, $i = 3$ and $q = 0.05$, the product $4 \times 0.037500000000000006$ rounds to $0.15000000000000002$, which is also the rounded value of $3 \times 0.05$. No test on this page includes such a value.

```qvr
export define benjamini_hochberg[Tests : Nat](
    probabilities : Real[Fin Tests], level : Real,
) : Bool[Fin Tests] !{} =
    let ordered = sort(probabilities)
    let ranks = cumsum(1.0 + 0.0 * ordered)
    let cutoff = max(select(max(ranks) * ordered <= level * ranks, ordered, -1.0))
    return probabilities <= cutoff
```

## Example

At $q = 0.05$, the $p$-values $0.01, 0.02, 0.03, 0.5$ have bounds $0.0125, 0.025, 0.0375, 0.05$. The largest index that meets its bound is 3, so all but the last are rejected. The first test passes the values in a different order and checks that each decision returns at the position of its $p$-value.

In this input every rejected value also meets its own bound, and so the second test takes inputs on which a step-up rule and a step-down rule differ. For $0.04, 0.03$ both values are rejected, though $0.03$ exceeds its own bound of $0.025$, because $0.04$ meets the bound of $0.05$. For $0.02, 0.9, 0.02$ the two tied values are rejected and $0.9$ is not, for $0.9, 0.8$ nothing is rejected, and for $0.025, 0.9$ the first value, which lies on its bound, is rejected and the second is not.

The third test puts every $p$-value on its bound: $0.025, 0.05$ at $q = 0.05$ and $0.07, 0.14, 0.21$ at $q = 0.21$ are all rejected, though $(q/m)\,i$ rounds below $0.07$, $0.14$ and $0.21$ in binary arithmetic for the second input. Raising the largest value of the second input to $0.2100000000000001$, which is four units in the last place above $0.21$, leaves nothing rejected.

```qvr
define step_up_example() : Bool !{} =
    let rejected <- benjamini_hochberg[4]([0.5, 0.03, 0.01, 0.02], 0.05)
    return not rejected[0] && rejected[1] && rejected[2] && rejected[3]

test "step up returns decisions in the original order" [numbers=float64] =
    expect step_up_example()

define step_up_beyond_own_bound() : Bool !{} =
    let crossing <- benjamini_hochberg[2]([0.04, 0.03], 0.05)
    let tied <- benjamini_hochberg[3]([0.02, 0.9, 0.02], 0.05)
    let none <- benjamini_hochberg[2]([0.9, 0.8], 0.05)
    let at_bound <- benjamini_hochberg[2]([0.025, 0.9], 0.05)
    return crossing[0] && crossing[1] && tied[0] && not tied[1] && tied[2] && not none[0] && not none[1] && at_bound[0] && not at_bound[1]

test "step up rejects a p-value above its own bound when a larger one meets its bound" [numbers=float64] =
    expect step_up_beyond_own_bound()

define step_up_on_bounds() : Bool !{} =
    let pair <- benjamini_hochberg[2]([0.025, 0.05], 0.05)
    let triple <- benjamini_hochberg[3]([0.07, 0.14, 0.21], 0.21)
    let above <- benjamini_hochberg[3]([0.07, 0.14, 0.2100000000000001], 0.21)
    return pair[0] && pair[1] && triple[0] && triple[1] && triple[2] && not above[0] && not above[1] && not above[2]

test "p-values that lie exactly on their bounds are rejected" [numbers=float64] =
    expect step_up_on_bounds()
```

## Laws of the step-up rule

The rule has two consequences that hold for every input. Raising the level never withdraws a rejection, since every bound grows with $q$. And permuting the tests permutes the decisions with them, since the cutoff depends only on the sorted values.

The two properties below check these statements on listed inputs. The first takes four arrays of four $p$-values, three levels and three increments of the level, which gives 36 assignments, and it expects every rejection at the lower level to remain at the higher one. The second takes three of the arrays at three levels, which gives 9 assignments, and it expects the decisions to reverse when the order of the tests is reversed. A reversal is the only reordering that the property tries.

```qvr
define monotone_in_level(probabilities : Real[Fin 4], low : Real, raise : Real) : Bool !{} =
    let strict <- benjamini_hochberg[4](probabilities, low)
    let loose <- benjamini_hochberg[4](probabilities, low + raise)
    return sum(select(strict && not loose, 1, 0)) == 0

property "a higher level keeps every rejection of a lower one" [numbers=float64] forall (probabilities : Real[Fin 4] in [[0.5, 0.03, 0.01, 0.02], [0.04, 0.03, 0.2, 0.011], [0.9, 0.8, 0.7, 0.001], [0.02, 0.02, 0.02, 0.02]], low : Real in [1/100, 1/20, 1/10], raise : Real in [0, 1/100, 1/5]) =
    expect monotone_in_level(probabilities, low, raise)

define reversed_order(probabilities : Real[Fin 4], level : Real) : Bool !{} =
    let forward <- benjamini_hochberg[4](probabilities, level)
    let flipped = for i : Fin 4. probabilities[3 - int(i)]
    let backward <- benjamini_hochberg[4](flipped, level)
    let unflipped = for i : Fin 4. backward[3 - int(i)]
    return sum(select(forward == unflipped, 0, 1)) == 0

property "reordering the tests reorders the decisions" [numbers=float64] forall (probabilities : Real[Fin 4] in [[0.5, 0.03, 0.01, 0.02], [0.04, 0.03, 0.2, 0.011], [0.9, 0.8, 0.7, 0.001]], level : Real in [1/20, 1/10, 1/4]) =
    expect reversed_order(probabilities, level)
```

## References

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 57(1), 289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
