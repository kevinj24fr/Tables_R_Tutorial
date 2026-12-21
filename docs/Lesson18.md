# Lesson 18: Validation with a Train-Test Split

Script: [`R/Lesson18.R`](../R/Lesson18.R). Run from the project root with `Rscript R/Lesson18.R`.

**Question.** How well does the model work in patients it has not seen?

## Method

The 290 complete cases are split into 203 training and 87 test patients. The model, and the cut-offs for risk groups, come from the training set only. Imputing before a split would let test patients influence training, so this lesson uses complete cases.

## Result

| | C-index |
|---|---|
| Training set | 0.722 |
| Test set | 0.728 |

The C-index ([1](#references)) is the probability that, of two comparable patients, the one with the higher predicted risk dies first. A value of 0.5 is chance.

The test value exceeds the training value. This is not evidence of an unusually good model. It shows how noisy a test set of 87 patients is.

## Limits

- A single split is an unstable way to validate in small samples. Bootstrap validation is preferred ([2](#references)). See Lesson 30.
- `concordance()` in R assumes that a higher score means longer survival. For a risk score use `reverse = TRUE`, or the helper `c_index()`. Without it a good model appears to score below 0.5.
- A random split is internal validation. Lesson 34 uses a separate cohort.

## References

1. Harrell FE, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat Med* 1996;15:361-387. [doi:10.1002/(SICI)1097-0258(19960229)15:4&lt;361::AID-SIM168&gt;3.0.CO;2-4](https://doi.org/10.1002/%28SICI%291097-0258%2819960229%2915:4%3C361::AID-SIM168%3E3.0.CO;2-4)
2. Steyerberg EW, et al. Internal validation of predictive models. *J Clin Epidemiol* 2001;54:774-781. [doi:10.1016/S0895-4356(01)00341-9](https://doi.org/10.1016/S0895-4356%2801%2900341-9)

---

[Previous: A Point-Based Prognostic Score](Lesson17.md) | [Next: Principal Component Analysis of Expression Data](Lesson19.md)
