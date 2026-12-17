---
title: "Pattern models"
description: "Distances between condition patterns, pattern component likelihoods, intersubject correlations, and a check that two designs can be told apart."
---

A condition in an experiment often evokes a pattern of activity across many sensors, voxels, or neurons, and much of what is of interest lies in how patterns relate to each other instead of in any one channel. This package provides ways to state and measure such relations.

- [`patterns.distances`](patterns/distances.qvr.md) measures how far apart two patterns are, given the noise.
- [`patterns.components`](patterns/components.qvr.md) gives the likelihood of a model of the covariance among patterns.
- [`patterns.intersubject`](patterns/intersubject.qvr.md) correlates responses to the same stimulus in different people.

A fourth module, [`patterns.design`](patterns/design.qvr.md), is imported separately. It determines whether two sets of predictors can be distinguished by any data.

```qvr
export import patterns.distances
export import patterns.components
export import patterns.intersubject
```
