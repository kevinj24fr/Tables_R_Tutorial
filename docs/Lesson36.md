# Lesson 36: Random Survival Forest versus Cox

Script: [`R/Lesson36.R`](../R/Lesson36.R). Run from the project root with `Rscript R/Lesson36.R`.

**Question.** Does a flexible model predict better than Cox regression?

Requires the CGGA 693 clinical file. See [Data/README.md](../Data/README.md).

## Method

A random survival forest ([1](#references)) extends random forests to censored outcomes and can capture non-linear effects and interactions. Both models use age, grade, IDH and MGMT and are tested in the 693 cohort. Development performance of the forest uses out-of-bag predictions, because each tree has already seen its own training patients.

## Result

| Model | Development C-index | External C-index |
|---|---|---|
| Cox regression | 0.734 (apparent) | **0.710** |
| Random survival forest | 0.706 (out-of-bag) | 0.702 |

The forest offers no advantage. With four predictors and 218 deaths this is expected, and it agrees with a systematic review of machine learning in clinical prediction ([2](#references)).

The development values are not directly comparable, since one is apparent and the other out-of-bag. The external column is the fair comparison.

Permutation importance ranks grade first by a wide margin. IDH and MGMT are close to zero once grade is available. Importance describes this model. It is not a measure of biological relevance.

## Current developments

Tabular foundation models apply a network pretrained on synthetic data to a new dataset without tuning. Survival versions appeared in 2026 ([3](#references), [4](#references)). Their authors report competitive or leading results across public benchmarks. These are preprints. Lesson 37 tests both on this cohort.

A fair evaluation needs:

1. The same predictors and patients for every model
2. A Cox model as baseline
3. An external cohort
4. Discrimination, calibration and net benefit, each with intervals
5. Assessment of risk of bias with PROBAST+AI ([5](#references))

## References

1. Ishwaran H, et al. Random survival forests. *Ann Appl Stat* 2008;2:841-860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)
2. Christodoulou E, et al. A systematic review shows no performance benefit of machine learning over logistic regression for clinical prediction models. *J Clin Epidemiol* 2019;110:12-22. [doi:10.1016/j.jclinepi.2019.02.004](https://doi.org/10.1016/j.jclinepi.2019.02.004)
3. Böhm S, Purucker L, Hutter F, Schlosser P. SurvPFN: Towards Foundation Models for Survival Predictions. Preprint, 2026. [arXiv:2606.04564](https://arxiv.org/abs/2606.04564)
4. Qi S, Balazadeh V, Cooper M, Greiner R, Krishnan RG. SurvivalPFN: Amortizing Survival Prediction via In-Context Bayesian Inference. Preprint, 2026. [arXiv:2605.15488](https://arxiv.org/abs/2605.15488)
5. Moons KGM, et al. PROBAST+AI: an updated quality, risk of bias, and applicability assessment tool for prediction models using regression or artificial intelligence methods. *BMJ* 2025;388:e082505. [doi:10.1136/bmj-2024-082505](https://doi.org/10.1136/bmj-2024-082505)

---

[Previous: Decision Curve Analysis](Lesson35.md) | [Next: Do Pretrained AI Models Beat Cox Regression?](Lesson37.md)
