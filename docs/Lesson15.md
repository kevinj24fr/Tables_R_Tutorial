# Lesson 15: Testing an Interaction: Temozolomide and MGMT

Script: [`R/Lesson15.R`](../R/Lesson15.R). Run from the project root with `Rscript R/Lesson15.R`.

**Question.** Does the association between temozolomide and survival depend on MGMT status?

## Background

Temozolomide with radiotherapy improved survival in newly diagnosed glioblastoma ([1](#references)). In the companion analysis, the benefit was concentrated in patients with MGMT promoter methylation ([2](#references)). That evidence comes from a randomized trial.

## Method

The Cox model includes `Chemo * MGMT`. The interaction term is a ratio of hazard ratios. A value of 1 means the association is the same in both groups.

## Result

All patients: ratio 0.89 (95% CI 0.50 to 1.58), p = 0.69.

The clinical question concerns primary, IDH-wildtype, grade IV disease. Patients per cell:

| | Methylated | Unmethylated |
|---|---|---|
| No temozolomide | 6 | 11 |
| Temozolomide | 17 | 35 |

In this group the ratio is 1.49 (95% CI 0.44 to 4.98), p = 0.52.

**The comparison is not powered.** The interval includes a strong effect in either direction. These data neither support nor challenge the trial result.

## Limits

- Interaction tests need far larger samples. Detecting an interaction as large as the main effect requires about four times the sample ([3](#references)).
- Never infer an interaction because one subgroup is significant and the other is not.
- Treatment was not randomized.

## References

1. Stupp R, et al. Radiotherapy plus concomitant and adjuvant temozolomide for glioblastoma. *N Engl J Med* 2005;352:987-996. [doi:10.1056/NEJMoa043330](https://doi.org/10.1056/NEJMoa043330)
2. Hegi ME, et al. MGMT gene silencing and benefit from temozolomide in glioblastoma. *N Engl J Med* 2005;352:997-1003. [doi:10.1056/NEJMoa043331](https://doi.org/10.1056/NEJMoa043331)
3. Brookes ST, et al. Subgroup analyses in randomized trials: risks of subgroup-specific analyses. *J Clin Epidemiol* 2004;57:229-236. [doi:10.1016/j.jclinepi.2003.08.009](https://doi.org/10.1016/j.jclinepi.2003.08.009)

---

[Previous: Combining IDH and MGMT](Lesson14.md) | [Next: Adjusted Analysis of Radiotherapy](Lesson16.md)
