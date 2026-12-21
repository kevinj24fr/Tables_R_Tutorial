# Lesson 30: Bootstrap Internal Validation

## Objective
To learn how to obtain optimism-corrected performance estimates using bootstrap resampling - a more sophisticated alternative to simple train/test splits.

## The Problem with Train-Test Splits

In Lesson 18, we used a 70/30 train-test split. This approach has limitations:

1. **Small test set:** With 325 patients split 70/30, the test set is only ~98 patients
2. **Instability:** Results vary substantially with different random splits
3. **Wasted data:** 30% of data isn't used for model fitting
4. **Single estimate:** One split doesn't capture performance variability

This lesson demonstrates the problem: running 20 different random splits produces C-index estimates ranging from 0.24 to 0.32 - a 7% spread purely due to which patients ended up in the test set.

## The Bootstrap Solution

Bootstrap validation solves these problems:

For each of B iterations (typically 200-500):
1. Draw a bootstrap sample (n patients WITH replacement)
2. Fit the model to the bootstrap sample
3. Evaluate on bootstrap sample (apparent performance)
4. Evaluate SAME model on original data (test performance)
5. Optimism = apparent - test

Final: Corrected = Original apparent - Average(Optimism)

## Why It Works

- Bootstrap sample mimics "training data" (has overlap with original)
- Original data mimics "new patients" for the bootstrap model
- The difference quantifies how much we overfit
- Uses ALL data efficiently - no data is "wasted"

## Key Outputs

The `validate()` function from the `rms` package returns:

- **Dxy:** Somers' D (related to C-index: C = 0.5 + Dxy/2)
- **Slope:** Calibration slope (1 = perfect; <1 means predictions too extreme)
- **index.orig:** Apparent performance (optimistic)
- **optimism:** How much apparent performance overestimates true performance
- **index.corrected:** Honest, optimism-corrected estimate

## Interpreting Optimism

Small optimism (< 0.02) suggests:
- Simple model relative to sample size
- Strong signal (not fitting noise)
- Model likely to generalize well

Large optimism (> 0.05) suggests:
- Overfitting
- Need more data or simpler model
- Consider penalization (ridge, LASSO)

## Clinical Relevance

- Internal validation is required before clinical use
- Bootstrap is accepted by TRIPOD guidelines for prediction models
- The calibration slope tells you if coefficient shrinkage is needed
- Provides stable, reproducible performance estimates
- External validation (new data) remains the ultimate test
