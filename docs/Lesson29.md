# Lesson 29: Calibration - Predicted vs Observed Survival

## Objective
To learn how to assess whether a prognostic model's predicted probabilities match the observed outcomes (calibration), complementing the discrimination metrics from Lesson 28.

## Discrimination vs Calibration

**Discrimination** (Lesson 28) answers: "Can the model rank patients correctly?"
- Measured by AUC, C-index
- A model with AUC 0.85 correctly orders 85% of patient pairs

**Calibration** answers: "Are the predicted probabilities accurate?"
- If I predict 30% survival, do ~30% of such patients actually survive?
- A miscalibrated model might systematically over- or under-predict

## Why Both Matter

A model can have **perfect discrimination but terrible calibration**:
- Imagine a model that predicts 80% survival for everyone who will survive and 70% for everyone who will die
- It ranks patients perfectly (AUC = 1.0)
- But the probabilities are meaningless (calibration is off)

For clinical use, you need BOTH:
- Discrimination: to identify high-risk patients
- Calibration: to give patients accurate probability estimates

## The Calibration Plot

The calibration plot compares predicted versus observed survival:
- **X-axis:** What the model predicts (e.g., 60% survival at 2 years)
- **Y-axis:** What actually happens (observed survival in that group)
- **Diagonal line:** Perfect calibration (predicted = observed)

Deviations reveal systematic bias:
- Points above diagonal: Model underestimates survival (too pessimistic)
- Points below diagonal: Model overestimates survival (too optimistic)

## Calibration in Subgroups

A model may be well-calibrated overall but poorly calibrated in subgroups. This lesson shows how to check calibration by:
- Tumor grade
- IDH status
- Other clinical variables

If your model predicts 60% survival for Grade II patients but they actually have 94% survival, that's clinically harmful miscalibration.

## Optimism Correction

Calibration assessed on training data is optimistically biased. The `rms` package uses bootstrap resampling to estimate and correct for this optimism, giving you honest estimates of how the model would perform on new patients.

## Clinical Relevance

- Patients need ACCURATE probability estimates for decision-making
- "Your model has AUC 0.85" doesn't help a patient understand their prognosis
- "60% survival at 2 years" is actionable - but only if calibrated
- Poor calibration can be fixed through recalibration
- Always report calibration alongside discrimination
