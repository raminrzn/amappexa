# amappexa

The aMAP score for hepatocellular carcinoma (HCC) risk in adults with chronic hepatitis: the score, the risk group, and the published 5-year HCC incidence of that group. Packaged as a ModelsCloud service.

**Source**
- Fan R, Papatheodoridis G, Sun J, et al. aMAP risk score predicts hepatocellular carcinoma development in patients with chronic hepatitis. *J Hepatol* 2020;73:1368–1378. [doi:10.1016/j.jhep.2020.07.025](https://doi.org/10.1016/j.jhep.2020.07.025). Equation p.1372; ALBI p.1371.

## Model

```
ALBI = 0.66 × log10(bilirubin, µmol/L) − 0.085 × albumin (g/L)
aMAP = ({0.06 × age + 0.89 × male + 0.48 × ALBI − 0.01 × platelets (10⁹/L)} + 7.4) / 14.77 × 100
```

- **Risk group.** Low < 50, medium 50–59, high ≥ 60, on the score rounded to an integer (half away from zero). The paper gives the cutoffs 50 and 60 but not which group a boundary score falls in. This follows the authors' calculator.
- **Platelet coefficient.** The equation uses −0.01; Table 2 lists −0.012. The authors' calculator uses −0.01, and so does this package.
- **Range.** Scores are not clipped to 0–100. Values outside that range come with a note.
- **Group incidence.** The training cohort's 5-year cumulative HCC incidence for each group: low 0.8% (95% CI 0.3–1.3), medium 4.2% (2.6–5.7), high 19.9% (12.8–26.5). The ranges across nine validation cohorts are also returned. These are **group averages, not an individual's probability**.
- **No individual probability.** The paper gives baseline 5-year survival 0.984 but not the linear-predictor value it applies at, so an individual risk cannot be computed faithfully.

## Validation

17 synthetic cases were entered into the authors' calculator ([CUHK MDAC](https://mdac.cuhk.edu.hk/calculators/amap/)) on 4 December 2026:

| Check | Cases | Result |
|---|---|---|
| Integer score and risk group | 17 | 17 / 17 agree |
| Platelet coefficient −0.012 instead | 17 | 1 / 17 agree, so the calculator uses −0.01 |
| Boundaries: 49.70 → 50 medium; 59.72 → 60 high | A04, A06 | agree |
| Unit options: bilirubin mg/dL, albumin g/dL, platelets 10³/µL | A09–A11 | agree |
| Scores below 0 and above 100 (−11, 108) | A12, A13 | agree, not clipped |

The calculator shows integers only, so agreement is to the nearest integer. The unrounded score is checked against the equation by hand in the tests. All 17 cases are in `tests/testthat`.

## Service

`model_run()` takes `age` (years, 18–120), `sex` (`male`/`female`), `bilirubin` (µmol/L), `albumin` (g/L) and `platelets` (10⁹/L). Optional units are `bilirubin_unit = "mg/dL"` (× 17.1), `albumin_unit = "g/dL"` (× 10), and `platelets_unit` of `10^3/uL` or `10^3/mm^3`, which are numerically equal.

It returns `score` (unrounded), `score_rounded`, `risk_group`, `albi`, each term, the values used, `group_incidence_5y` and any `notes`.

```r
model_run(age = 55, sex = "female", bilirubin = 15, albumin = 40, platelets = 150)
# score 53.76, score_rounded 54, risk_group "medium", group 5-year incidence 4.2%
```

The article is CC BY-NC-ND 4.0. This package is new code written from the published equation, with citation. It copies no article text or figures and no calculator code, and it is not endorsed by the authors.
