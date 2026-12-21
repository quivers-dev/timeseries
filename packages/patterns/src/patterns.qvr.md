---
title: "Pattern models"
description: "Distances between condition patterns, pattern component likelihoods, intersubject correlations, and a check that two designs can be told apart."
---

How do the patterns of activity evoked by different conditions, or by the same stimulus in different people, relate to each other? A condition in an experiment often evokes a pattern across many sensors, voxels, or neurons, and the quantity of interest is then a relation among patterns and not the response of any one channel. This package defines four ways to state or measure such a relation.

Three modules are re-exported by the root, as the block below shows.

- [`patterns.distances`](patterns/distances.qvr.md) measures how far apart two patterns are, given the noise.
- [`patterns.components`](patterns/components.qvr.md) gives the likelihood of a model of the covariance among condition responses.
- [`patterns.intersubject`](patterns/intersubject.qvr.md) correlates responses to the same stimulus in different people.

A fourth module, [`patterns.design`](patterns/design.qvr.md), is imported separately. It determines whether two sets of predictors can be distinguished by any data.

```qvr
export import patterns.distances
export import patterns.components
export import patterns.intersubject
```

## Package references

- Hasson, U., Nir, Y., Levy, I., Fuhrmann, G., & Malach, R. (2004). Intersubject synchronization of cortical activity during natural vision. *Science*, 303(5664), 1634–1640. [doi:10.1126/science.1089506](https://doi.org/10.1126/science.1089506)
  Cited in [`patterns.intersubject`](patterns/intersubject.qvr.md).
- Kriegeskorte, N., Mur, M., & Bandettini, P. A. (2008). Representational similarity analysis – connecting the branches of systems neuroscience. *Frontiers in Systems Neuroscience*, 2. [doi:10.3389/neuro.06.004.2008](https://doi.org/10.3389/neuro.06.004.2008)
  Cited in [`patterns.distances`](patterns/distances.qvr.md).
- Walther, A., Nili, H., Ejaz, N., Alink, A., Kriegeskorte, N., & Diedrichsen, J. (2016). Reliability of dissimilarity measures for multi-voxel pattern analysis. *NeuroImage*, 137, 188–200. [doi:10.1016/j.neuroimage.2015.12.012](https://doi.org/10.1016/j.neuroimage.2015.12.012)
  Cited in [`patterns.distances`](patterns/distances.qvr.md).
