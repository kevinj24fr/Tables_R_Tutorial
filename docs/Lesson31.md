# Lesson 31: Propensity Score Matching for Treatment Comparisons

## Objective
To learn how to use propensity score matching to reduce confounding when comparing treatments in observational data.

## The Confounding Problem

In Lessons 15-16, we compared outcomes between treated and untreated patients using naive survival analysis. But observational data has a fundamental problem: **confounding by indication**.

- Sicker patients are more likely to receive aggressive treatment
- Younger patients might tolerate chemotherapy better
- IDH-wildtype patients (worse prognosis) might receive different protocols

Without adjustment, we can't tell if outcome differences are due to:
- The treatment itself, OR
- Pre-existing differences between groups

## The Dramatic Example

This lesson demonstrates the danger of naive analysis:

| Analysis | HR | p-value |
|----------|-----|---------|
| Naive | 1.50 | 0.004 |
| Propensity matched | 0.94 | 0.72 |

The naive analysis suggested chemotherapy **increased** mortality by 50%. After matching, the effect disappeared entirely. The naive result was completely wrong due to confounding.

## What is a Propensity Score?

The propensity score is the probability of receiving treatment given observed characteristics:

P(Treatment | Age, Grade, IDH, MGMT) = propensity score

Patients with similar propensity scores have similar baseline characteristics, even if one received treatment and one didn't.

## How Matching Works

1. **Estimate propensity scores** using logistic regression
2. **Match each treated patient** to an untreated patient with similar score
3. **Check balance:** Standardized Mean Difference < 0.1 for all covariates
4. **Analyze matched cohort:** Now comparing apples to apples

## Limitations

Propensity score matching is powerful but not perfect:

- **Only adjusts for measured confounders** - unmeasured confounding can still bias results
- **Reduces sample size** - unmatched patients are dropped
- **Not a substitute for randomization** - causal inference assumptions required
- **Requires positivity** - need overlap in propensity score distributions

## Clinical Relevance

- Essential for real-world evidence (RWE) studies
- Required by regulators (FDA, EMA) for observational treatment comparisons
- Helps answer: "What would have happened if we randomized?"
- Standard method in comparative effectiveness research
- Increasingly important as RWE complements clinical trials
