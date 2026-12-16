# Step-up thresholds

Let $p_{(1)}\le\cdots\le p_{(m)}$ be the ordered probabilities for a family
of tests. At target level $q$, the Benjamini–Hochberg step-up rule finds
the greatest rank $k$ for which $p_{(k)}\le qk/m$. It rejects each
test whose probability is at most $p_{(k)}$. Tied probabilities receive
the same decision. The function accepts a nonempty family of finite
probabilities in $[0,1]$.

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

For probabilities $(0.5,0.03,0.01,0.02)$ at level 0.05, the third
ordered probability is 0.03, beneath $0.05(3/4)$. The first input is the
only one that is retained.

```qvr
define step_up_example() : Bool !{} =
    let rejected <- benjamini_hochberg[4]([0.5, 0.03, 0.01, 0.02], 0.05)
    return not rejected[0] && rejected[1] && rejected[2] && rejected[3]

test "step up returns decisions in the original order" [numbers=float64] =
    expect step_up_example()
```
