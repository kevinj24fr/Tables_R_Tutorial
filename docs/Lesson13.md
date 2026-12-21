# Lesson 13: Machine Learning Basics: Random Forest

Script: [`R/Lesson13.R`](../R/Lesson13.R). Run from the project root with `Rscript R/Lesson13.R`.

**Question.** Can clinical variables predict one-year survival?

## Method

A random forest averages many decision trees, each grown on a bootstrap sample with random subsets of predictors ([1](#references)). The binary outcome needs care: seven patients were censored before one year, so their status is unknown and they are excluded. Counting them as deaths would be wrong.

The split uses complete cases, so nothing learned from test patients reaches the training set.

## Result

Test set, 85 patients:

| | Predicted alive | Predicted deceased |
|---|---|---|
| Alive | 52 | 8 |
| Deceased | 15 | 10 |

Accuracy is 0.73. **Predicting "alive" for everyone gives 0.71.** The model finds only 10 of 25 deaths.

## Limits

- Accuracy misleads when classes are unbalanced. Report sensitivity, discrimination and calibration.
- Excluding censored patients introduces bias as censoring grows. Survival models avoid this (Lesson 36).
- Gini importance favors variables with many possible splits, such as age. Permutation importance is safer.
- A systematic review found no performance benefit of machine learning over logistic regression in clinical prediction studies at low risk of bias ([2](#references)).

## References

1. Breiman L. Random forests. *Mach Learn* 2001;45:5-32. [doi:10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324)
2. Christodoulou E, et al. A systematic review shows no performance benefit of machine learning over logistic regression for clinical prediction models. *J Clin Epidemiol* 2019;110:12-22. [doi:10.1016/j.jclinepi.2019.02.004](https://doi.org/10.1016/j.jclinepi.2019.02.004)

---

[Previous: A Complete Survival Workflow](Lesson12.md) | [Next: Combining IDH and MGMT](Lesson14.md)
