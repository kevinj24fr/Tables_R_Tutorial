# Lesson 34: Nomogram and External Validation

Script: [`R/Lesson34.R`](../R/Lesson34.R). Run from the project root with `Rscript R/Lesson34.R`.

**Question.** Does the model hold in an independent cohort, and does 1p/19q improve it?

Requires the CGGA 693 clinical file. See [Data/README.md](../Data/README.md).

## Method

A nomogram draws a regression model as a set of scales ([1](#references)). The model with age, grade, IDH and MGMT is developed in 313 patients, validated internally by bootstrap and then applied unchanged to 476 patients of the CGGA 693 cohort. The cohorts share no patient identifiers.

## Result

| | Patients | C-index |
|---|---|---|
| Development, bootstrap-corrected | 313 | 0.727 |
| External | 476 | 0.710 |

## Does 1p/19q help?

The WHO 2021 classification separates oligodendroglioma (IDH-mutant and 1p/19q-codeleted) from IDH-mutant astrocytoma ([2](#references)), and the groups differ in outcome ([3](#references)). Replacing IDH status with this three-level type gives, in complete cases:

| Model | Development C-index | External C-index |
|---|---|---|
| IDH status | 0.722 | 0.710 |
| IDH and 1p/19q type | 0.743 | 0.711 |

In development the improvement is highly significant (likelihood ratio p = 2e-8). **In external patients the C-index does not change.** A small p-value in development does not guarantee better prediction elsewhere.

1p/19q testing remains essential. It defines the diagnosis and guides treatment ([4](#references)). Discrimination and diagnosis are separate questions.

## Limits

- The molecular type here uses IDH and 1p/19q only. A full WHO 2021 diagnosis also needs markers such as TERT, EGFR, chromosomes 7 and 10, and CDKN2A/B.
- The C-index covers ranking. Report calibration in the external cohort as well ([5](#references)).
- Both cohorts come from one consortium. Test transport to other populations.
- Report according to TRIPOD+AI ([6](#references)).

## References

1. Iasonos A, et al. How to build and interpret a nomogram for cancer prognosis. *J Clin Oncol* 2008;26:1364-1370. [doi:10.1200/JCO.2007.12.9791](https://doi.org/10.1200/JCO.2007.12.9791)
2. Louis DN, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. *Neuro-Oncology* 2021;23:1231-1251. [doi:10.1093/neuonc/noab106](https://doi.org/10.1093/neuonc/noab106)
3. Eckel-Passow JE, et al. Glioma groups based on 1p/19q, IDH, and TERT promoter mutations in tumors. *N Engl J Med* 2015;372:2499-2508. [doi:10.1056/NEJMoa1407279](https://doi.org/10.1056/NEJMoa1407279)
4. Weller M, et al. EANO guidelines on the diagnosis and treatment of diffuse gliomas of adulthood. *Nat Rev Clin Oncol* 2021;18:170-186. [doi:10.1038/s41571-020-00447-z](https://doi.org/10.1038/s41571-020-00447-z)
5. Van Calster B, et al. Calibration: the Achilles heel of predictive analytics. *BMC Med* 2019;17:230. [doi:10.1186/s12916-019-1466-7](https://doi.org/10.1186/s12916-019-1466-7)
6. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 2024;385:e078378. [doi:10.1136/bmj-2023-078378](https://doi.org/10.1136/bmj-2023-078378)

---

[Previous: Weighted Gene Co-expression Network Analysis](Lesson33.md) | [Next: Decision Curve Analysis](Lesson35.md)
