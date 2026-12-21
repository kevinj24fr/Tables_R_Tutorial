# Lesson 30: Bootstrap Internal Validation

Script: [`R/Lesson30.R`](../R/Lesson30.R). Run from the project root with `Rscript R/Lesson30.R`.

**Question.** How much of the measured performance is overfitting?

## Method

For each of 200 bootstrap samples, refit the model, then measure performance in the bootstrap sample and in the original data. The mean difference is the optimism. Subtract it from the apparent performance. The bootstrap uses all patients and gives more stable estimates than a split ([1](#references)).

## Result

290 complete cases:

| Estimate | C-index |
|---|---|
| Apparent | 0.721 |
| Optimism | 0.006 |
| **Corrected** | **0.714** |
| Twenty random 70/30 splits, mean (range) | 0.711 (0.665 to 0.757) |

The corrected calibration slope is 0.94. A slope below 1 means predictions are slightly too extreme.

The split results range over 0.09 for the same model and data. A single split could have reported either end.

## Requirements

- Repeat **every** modelling step in each bootstrap sample, including variable selection and tuning. Otherwise the optimism is underestimated.
- With missing data, impute within the resampling loop.
- Plan the sample size before starting. Published criteria target small optimism and precise risk estimates ([2](#references)).

## References

1. Steyerberg EW, et al. Internal validation of predictive models. *J Clin Epidemiol* 2001;54:774-781. [doi:10.1016/S0895-4356(01)00341-9](https://doi.org/10.1016/S0895-4356%2801%2900341-9)
2. Riley RD, et al. Calculating the sample size required for developing a clinical prediction model. *BMJ* 2020;368:m441. [doi:10.1136/bmj.m441](https://doi.org/10.1136/bmj.m441)

---

[Previous: Calibration](Lesson29.md) | [Next: Propensity Score Matching and Its Limits](Lesson31.md)
