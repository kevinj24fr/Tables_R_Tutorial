# Lesson 37: Do Pretrained AI Models Beat Cox Regression?

Script: [`R/Lesson37.R`](../R/Lesson37.R). Run from the project root with `Rscript R/Lesson37.R`.

**Question.** Do survival foundation models predict better than Cox regression in patients from another cohort?

Requires the CGGA 693 clinical and RSEM files ([Data/README.md](../Data/README.md)). The pretrained models also need Python 3.12:

```bash
uv venv --python 3.12 .venv-lesson37
uv pip install --python .venv-lesson37/bin/python -r python/requirements.txt --override python/overrides.txt
```

The override is needed because the two packages ask for different PyTorch versions. SurvPFN gives the same predictions with both.

Without Python, the script runs the other models only. All computation is local. The only download is the model weights.

## Background

A prior-data fitted network is trained once on many synthetic datasets. For a new dataset it reads the training patients as context and predicts in one pass, without fitting or tuning. SurvivalPFN ([1](#references)) and SurvPFN ([2](#references)) apply this to censored outcomes. Both preprints report strong results on public benchmarks.

The field moves quickly. SurvICL ([6](#references)), a preprint of October 2026, reports that earlier pretrained models do not beat Cox regression on small cohorts and that it does. Its code was announced, but no public release was found on 21 December 2026, so it is not tested here.

## Method

| | |
|---|---|
| Development | CGGA 325, 286 patients, 202 deaths |
| External test | CGGA 693, 429 patients, 278 deaths |
| Predictors | Age, grade, IDH, 1p/19q, MGMT (complete cases) |
| Additional predictors | 50 hallmark expression scores |
| Primary endpoint | Difference in external C-index from Cox, paired bootstrap over patients |
| Secondary | Two-year AUC, Brier score, calibration; training sets of 50, 100 and 200 |

This plan was fixed before the first run. Three analyses were added afterwards: ridge Cox with clinical predictors, shuffled outcomes and reversed coding. Other models are random survival forest ([3](#references)), XGBoost ([4](#references)) and penalized Cox ([5](#references)).

## Result

Clinical predictors, external patients:

| Model | C-index | Difference from Cox (95% interval) | AUC, 2 years | Brier, 2 years |
|---|---|---|---|---|
| Grade only | 0.694 | -0.025 (-0.043 to -0.008) | 0.770 | 0.187 |
| **Cox** | **0.719** | reference | 0.796 | 0.180 |
| Ridge Cox (added later) | 0.725 | 0.006 (0.002 to 0.011) | 0.806 | 0.178 |
| Random survival forest | 0.719 | 0.001 (-0.015 to 0.015) | 0.809 | 0.173 |
| XGBoost | 0.726 | 0.007 (-0.005 to 0.020) | 0.818 | 0.177 |
| SurvivalPFN | 0.729 | 0.011 (-0.005 to 0.027) | 0.812 | 0.176 |
| SurvPFN | 0.731 | 0.013 (-0.001 to 0.026) | 0.821 | 0.172 |

![C-index difference from Cox](../plots/Lesson37_C_Index_Difference.png)

**Neither pretrained model shows a reliable gain over Cox regression.** Both intervals include zero. SurvPFN has the highest C-index, and a gain of up to about 0.03 is not excluded.

**Expression scores do not help reliably.** With 50 hallmark scores the C-index is 0.731 for ridge Cox, 0.726 for XGBoost, 0.712 for the random survival forest and 0.709 for SurvivalPFN. Every interval against clinical Cox includes zero. SurvPFN was not run here because it was pretrained on at most ten predictors.

**The baseline matters in small samples.** Mean external C-index over 20 training samples:

| Training patients | Cox | Ridge Cox | Random survival forest | SurvivalPFN | SurvPFN |
|---|---|---|---|---|---|
| 50 | 0.701 | 0.719 | 0.711 | 0.716 | 0.719 |
| 100 | 0.708 | 0.722 | 0.722 | 0.720 | 0.726 |
| 200 | 0.716 | 0.724 | 0.725 | 0.729 | 0.729 |

Against unpenalized Cox at 50 patients, the pretrained models look clearly better. Against ridge Cox, the advantage disappears. A comparison with a weak baseline would have produced a false headline.

## Testing the test

Shuffling the training outcomes removes everything there is to learn, so the C-index should average 0.5. Reversing the sign of every predictor changes no information, so the result should stay the same.

| Model, shuffled outcomes (40 repeats) | Mean C-index | Standard error |
|---|---|---|
| Cox | 0.491 | 0.014 |
| SurvivalPFN | **0.571** | 0.010 |
| SurvivalPFN, reversed coding | **0.460** | 0.011 |
| SurvPFN | 0.480 | 0.018 |
| SurvPFN, reversed coding | 0.508 | 0.019 |

![Negative control](../plots/Lesson37_Negative_Control.png)

SurvivalPFN departs from 0.5, and the direction follows the coding. This is not leakage, since the model never receives test outcomes. **Without signal, its predictions depend on whether a predictor is coded upwards or downwards.** Here most predictors are coded so that higher means higher risk, which happens to favor the model.

With real outcomes the effect is small. Over all 64 sign combinations the C-index ranges from 0.725 to 0.743 for SurvivalPFN and from 0.726 to 0.736 for SurvPFN. That spread is as large as the differences between models in the main table.

## Limits

- One disease, one consortium and one pair of cohorts. This is not a verdict on foundation models. The direction of the coding effect may differ in other data.
- The bootstrap covers sampling of test patients only. It does not include variation from the development sample or from tuning.
- The 693 cohort includes recurrent tumors (176 of the 429 patients), and presentation type is not a predictor. In the 253 primary tumors the C-index is 0.760 for Cox, 0.772 for ridge Cox and 0.783 for SurvPFN.
- Hallmark scores were scaled within each cohort. This uses the expression values of the external cohort, not its outcomes.
- The small training sets overlap and share one test set. Treat that table as descriptive.

## What to take away

1. Include a penalized regression model as a baseline.
2. Test in external patients and report the interval of the difference.
3. Shuffle the outcomes. If a model still ranks patients, find out why.
4. Recode the predictors. Stable models give stable answers.

## References

1. Qi S, Balazadeh V, Cooper M, Greiner R, Krishnan RG. SurvivalPFN: Amortizing Survival Prediction via In-Context Bayesian Inference. Preprint, 2026. [arXiv:2605.15488](https://arxiv.org/abs/2605.15488)
2. Böhm S, Purucker L, Hutter F, Schlosser P. SurvPFN: Towards Foundation Models for Survival Predictions. Preprint, 2026. [arXiv:2606.04564](https://arxiv.org/abs/2606.04564)
3. Ishwaran H, et al. Random survival forests. *Ann Appl Stat* 2008;2:841-860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)
4. Chen T, Guestrin C. XGBoost: a scalable tree boosting system. *Proc 22nd ACM SIGKDD Int Conf Knowl Discov Data Min* 2016:785-794. [doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785)
5. Simon N, et al. Regularization paths for Cox's proportional hazards model via coordinate descent. *J Stat Softw* 2011;39(5). [doi:10.18637/jss.v039.i05](https://doi.org/10.18637/jss.v039.i05)
6. Alberge J, Bleistein L, Abécassis J, Le Morvan M, Varoquaux G, Holzmüller D. SurvICL: A foundation model for in-context survival analysis. Preprint, 2026. [arXiv:2610.22242](https://arxiv.org/abs/2610.22242)

---

[Previous: Random Survival Forest versus Cox](Lesson36.md) | [Next: Is a Gene Signature Better Than Random Genes?](Lesson38.md)
