---
title: "Population models"
description: "Second-level models of how participants vary: precision-weighted summaries, model frequencies, and control of the false discovery rate."
---

An analysis of each participant yields an estimate, or a comparison of models, for that participant alone, and a claim about the population requires a further model of how participants vary. The three modules below each address one form of this second-level problem.

- [`population.summary`](population/summary.qvr.md) combines estimates that differ in precision under a Gaussian random-effects model, and it gives the restricted likelihood of [Patterson and Thompson (1971)](https://doi.org/10.1093/biomet/58.3.545) for estimates that share random effects.
- [`population.frequencies`](population/frequencies.qvr.md) scores the population frequencies of several models when participants may differ in which model describes them, following [Stephan et al. (2009, Eqs. 3–6, p. 1006)](https://doi.org/10.1016/j.neuroimage.2009.03.025).
- [`population.thresholds`](population/thresholds.qvr.md) applies the rule of [Benjamini and Hochberg (1995, §3.1, procedure (1), p. 293)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x), which controls the false discovery rate over a family of tests that are independent or positively dependent in the sense of [Benjamini and Yekutieli (2001, Property PRDS, §1.3, p. 1168)](https://doi.org/10.1214/aos/1013699998).

The root module defines nothing of its own. It re-exports the three submodules, as the block below shows, and each submodule gives the contract of its declarations beside their definitions.

```qvr
export import population.summary
export import population.frequencies
export import population.thresholds
```

## References

- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 57(1), 289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998)
- Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block information when block sizes are unequal. *Biometrika*, 58(3), 545–554. [doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)
- Stephan, K. E., Penny, W. D., Daunizeau, J., Moran, R. J., & Friston, K. J. (2009). Bayesian model selection for group studies. *NeuroImage*, 46(4), 1004–1017. [doi:10.1016/j.neuroimage.2009.03.025](https://doi.org/10.1016/j.neuroimage.2009.03.025)
