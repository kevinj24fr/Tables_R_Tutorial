# Lesson 28: Time-Dependent AUC for Prognostic Model Evaluation

## Objective
To learn how to properly evaluate prognostic models using time-dependent ROC curves and AUC, rather than relying solely on Kaplan-Meier curve separation and p-values.

## The Problem: P-values Don't Tell You How Good Your Model Is

In previous lessons, we built prognostic models and evaluated them by:
- Looking at whether KM curves separate
- Checking if the log-rank p-value is significant

But a p-value of 0.001 could come from:
- A model with AUC 0.65 (barely better than random)
- A model with AUC 0.90 (excellent discrimination)

**Significance is not the same as performance.**

## Why Standard ROC Doesn't Work for Survival Data

In binary classification (disease yes/no), ROC curves are straightforward - you know the true outcome for everyone. But survival data has two complications:

1. **Outcome depends on time:** A patient "alive" at 1 year might be dead at 3 years
2. **Censoring:** Some patients are lost to follow-up - we don't know their final outcome

The solution is **time-dependent ROC curves**, which ask: "At time t, how well does my model discriminate between patients who will have an event versus those who won't?"

## Interpreting Time-Dependent AUC

- **AUC = 0.5:** Model is no better than random guessing
- **AUC = 0.7:** Acceptable discrimination
- **AUC = 0.8:** Good discrimination
- **AUC > 0.85:** Excellent discrimination

The AUC answers: "If I pick two random patients, one who dies and one who survives to time t, what's the probability my model correctly identifies which is which?"

## AUC Changes Over Time

A key insight from this lesson: **model performance varies with time horizon**.

A model might have:
- AUC = 0.70 at 1 year (acceptable)
- AUC = 0.85 at 3 years (excellent)

This isn't a contradiction - it means the model predicts long-term survival better than short-term. Clinically important: the same model gives you different confidence depending on when you're making predictions.

## The C-Index

Harrell's C-index is a related measure - the overall concordance probability across all time points. It's a single number summary, while time-dependent AUC shows you the trajectory.

Report both: C-index for quick comparison, time-dependent AUC for the full picture.

## Clinical Relevance

- Answers: "How often will my model correctly rank patients by risk?"
- Essential for regulatory approval of prognostic biomarkers
- Reviewers expect time-dependent AUC in prognostic model papers
- Enables honest comparison between competing models
