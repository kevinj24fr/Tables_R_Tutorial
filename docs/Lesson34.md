# Lesson 34: Nomogram - Visual Risk Prediction Tool

## Objective
To learn how to create a nomogram - a visual representation of a prognostic model that allows clinicians to calculate patient risk by hand - and validate it on an external cohort.

## Why Nomograms Matter

Nomograms are the standard way to present prognostic models in clinical papers. They translate abstract model coefficients into an intuitive visual tool:

- **Points assigned to each predictor value**
- **Sum points to get total score**
- **Total score maps to predicted probability**
- **No computer needed at bedside**

## The Process

1. **Build Cox model** using `rms::cph()` (required for nomogram)
2. **Create survival function** using `Survival()`
3. **Generate nomogram** with `nomogram()` specifying time points of interest
4. **Internal validation** via bootstrap (optimism correction)
5. **External validation** on independent cohort

## Key Outputs

### Nomogram
The visual tool shows:
- Each predictor on its own axis with point values
- Total Points scale
- Predicted survival probability at 1, 2, and 3 years

### Internal Validation (Bootstrap, n=200)
- **Optimism-corrected C-index**: Honest estimate of discrimination
- **Calibration**: Do predicted probabilities match observed outcomes?

### External Validation (CGGA, n=476)
- **C-index in new cohort**: Tests generalizability
- **Risk stratification**: Do risk quartiles separate survival curves?

## Results in This Dataset

| Metric | Development | External Validation |
|--------|-------------|---------------------|
| C-index | 0.72 | 0.712 |
| Sample Size | 325 | 476 |

**Interpretation**: The model generalizes well - virtually no drop in C-index between development and external validation cohorts.

## Clinical Relevance

- Nomograms are standard in oncology (AJCC now includes nomogram-based tools)
- Enables personalized risk communication with patients
- External validation is required before clinical adoption
- Regulatory agencies increasingly expect validated nomograms

## How to Use the Nomogram

1. Find each predictor value on its axis
2. Draw a vertical line up to the "Points" axis
3. Record the points for each predictor
4. Sum all points to get "Total Points"
5. Draw a line down from Total Points to survival probability
