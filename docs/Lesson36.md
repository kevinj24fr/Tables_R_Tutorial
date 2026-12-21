# Lesson 36: Random Survival Forest

## Objective
To learn how to build and evaluate a Random Survival Forest (RSF) - a machine learning approach to survival analysis that can capture complex, non-linear relationships without pre-specifying them.

## Why Compare RSF to Cox?

Cox regression assumes:
- Linear effects of continuous predictors
- Proportional hazards
- No interactions unless specified

Random Survival Forest:
- Automatically finds non-linear relationships
- Captures interactions without specification
- Often better prediction in complex datasets
- But less interpretable than Cox

## Key RSF Parameters

- **ntree**: Number of trees (more = more stable, slower)
- **mtry**: Variables tried at each split (default = sqrt(p))
- **nodesize**: Minimum node size (smaller = more flexible)
- **nsplit**: Candidate splits per variable

## Variable Importance (VIMP)

Unlike Cox coefficients, VIMP measures:
- Drop in prediction accuracy when variable is permuted
- Higher VIMP = more predictive
- **Not comparable to hazard ratios**
- Shows predictive value, not causal effect

In this dataset:
| Variable | VIMP |
|----------|------|
| Grade | 0.383 |
| Age | 0.049 |
| IDH status | -0.001 |
| MGMT status | -0.046 |

Grade dominates; IDH and MGMT add little beyond Grade for prediction.

## Results: Cox vs RSF

| Model | Development | Validation | Drop |
|-------|-------------|------------|------|
| Cox Regression | 0.726 | 0.712 | 0.013 |
| Random Survival Forest | 0.761 | 0.698 | 0.063 |

**Key finding**: RSF achieves higher training performance but drops more in validation (0.063 vs 0.013). Cox generalizes better despite slightly lower training C-index.

## When to Use Each

### Use Cox Regression when:
- Interpretability is paramount
- You need hazard ratios for specific variables
- Sample size is small (RSF needs more data)
- You want to test specific hypotheses
- Model needs to be implemented without specialized software

### Use Random Survival Forest when:
- Prediction accuracy is the primary goal
- You suspect complex interactions
- Proportional hazards assumption is violated
- You have many predictors (p >> n)
- Non-linear effects are expected

## Practical Guidance

1. **Fit both and compare** external validation performance
2. If performance is similar, **prefer Cox** (simpler, interpretable)
3. If RSF is much better, it suggests **Cox missed something** (interactions, non-linearity)
4. **External validation is essential** for both methods

## Clinical Relevance

- RSF increasingly used in prognostic model competitions
- Can improve prediction when Cox assumptions are violated
- Variable importance guides biomarker discovery
- Always validate externally regardless of method

## Overfitting Risk

RSF's flexibility is a double-edged sword:
- More flexible = can fit training data better
- More flexible = can memorize noise
- The 0.063 drop in this dataset suggests modest overfitting
- Use OOB (out-of-bag) error as honest internal estimate
