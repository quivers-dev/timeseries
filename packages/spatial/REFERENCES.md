# References

- The edge-difference term in PyMC's intrinsic conditional autoregression gives the unweighted quadratic form used in `spatial.priors.icar_precision`. The QVR function returns the graph precision, with each edge contributing its declared weight. [PyMC ICAR documentation](https://www.pymc.io/projects/docs/en/stable/api/distributions/generated/pymc.ICAR.html)
- The derivation of the mass-weighted precision conditions on an explicit graph and a positive mass for each unit. The same page gives a two-unit check of the resulting precision. [Spatial precisions](spatial/priors.qvr.md)
