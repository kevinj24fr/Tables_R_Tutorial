# Lesson 31: Propensity Score Matching and Its Limits

Script: [`R/Lesson31.R`](../R/Lesson31.R). Run from the project root with `Rscript R/Lesson31.R`.

**Question.** Is chemotherapy associated with better survival once treated and untreated patients are comparable?

## Method

The propensity score is the probability of treatment given measured covariates ([1](#references)). Treated and untreated patients are matched 1:1 on the score within a caliper, then compared.

## Result

| Analysis | Patients | HR for chemotherapy | 95% CI |
|---|---|---|---|
| Unadjusted | 313 | 1.41 | 1.06 to 1.88 |
| Matched | 184 | 0.90 | 0.64 to 1.27 |

The unadjusted analysis suggests harm. Patients with higher-grade tumors received chemotherapy more often: 53% of treated and 31% of untreated patients had grade IV disease. After matching, the apparent harm is gone and no clear association remains.

**Matching was not fully successful.** The standardized mean difference for age is -0.33 and for IDH status 0.18. Both exceed the usual limit of 0.1. Improve the propensity model, or adjust for these covariates in the matched sample, before reporting a result.

## What matching cannot do

- It balances measured covariates only. Performance status and extent of resection are missing.
- It does not remove immortal time bias ([2](#references)).

## Current practice: target trial emulation

Write down the randomized trial you would have run, then emulate it: eligibility, treatment strategies, assignment, start of follow-up, outcome and estimand ([3](#references)). When treatment starts after diagnosis, the clone-censor-weight approach assigns each patient to every compatible strategy and censors on deviation. A tutorial with code is available ([4](#references)). This requires treatment dates, which are absent here.

## References

1. Austin PC. An introduction to propensity score methods for reducing the effects of confounding in observational studies. *Multivariate Behav Res* 2011;46:399-424. [doi:10.1080/00273171.2011.568786](https://doi.org/10.1080/00273171.2011.568786)
2. Suissa S. Immortal time bias in pharmacoepidemiology. *Am J Epidemiol* 2008;167:492-499. [doi:10.1093/aje/kwm324](https://doi.org/10.1093/aje/kwm324)
3. Hernán MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not available. *Am J Epidemiol* 2016;183:758-764. [doi:10.1093/aje/kwv254](https://doi.org/10.1093/aje/kwv254)
4. Maringe C, et al. Reflection on modern methods: trial emulation in the presence of immortal-time bias. *Int J Epidemiol* 2020;49:1719-1729. [doi:10.1093/ije/dyaa057](https://doi.org/10.1093/ije/dyaa057)

---

[Previous: Bootstrap Internal Validation](Lesson30.md) | [Next: Cell Type Composition from Bulk RNA-seq](Lesson32.md)
