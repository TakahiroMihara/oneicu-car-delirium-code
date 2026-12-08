# OneICU CAR and postoperative delirium

This repository contains the GoogleSQL extraction and R analysis for the study of the C-reactive protein-to-albumin ratio (CAR) and subsequent delirium after surgery. The primary analysis uses CAR measured during the first 24 ICU hours. Secondary analyses evaluate preoperative CAR and the paired AUC difference (preoperative minus early ICU).

## Inputs and execution

Use the authorized OneICU snapshot dated 2026-09-14. Keep exports, hospital parameters and outputs in the approved data environment.

1. To obtain the hospital eligibility parameter, run `site_screen_extract.sql` in BigQuery and export the result. Run `Rscript --vanilla site_screen.R SCREEN.csv ELIGIBLE_SITES.txt` locally. Eligible hospitals have mean CAM-ICU documentation of at least 80% across qualifying stays. Use the saved hospital selection if it is available for this snapshot.
2. In each SQL file, replace `YOUR_PROJECT`, `YOUR_CLINICAL_SNAPSHOT_DATASET` and `YOUR_DERIVED_SNAPSHOT_DATASET` as applicable. Supply the selected aliases as the `ARRAY<STRING>` parameter `@eligible_sites` to both `extract_main.sql` and `extract_background.sql`. Export all rows. The main export contains stays, assessments and laboratory tests. The background export contains corresponding patient and procedure characteristics. Existing complete exports from the same snapshot can be used directly.
3. Run the analysis locally with the two exports and a new output directory whose parent already exists. Supply quoted paths if they contain spaces. On Windows, run from the approved data directory and use relative paths if its full path contains characters your R locale cannot represent.

```sh
Rscript --vanilla run_analysis.R MAIN.csv BACKGROUND.csv OUTPUT_DIRECTORY
```

The study used R 4.5.0, pROC 1.19.0.1, boot 1.3-32, yardstick 1.3.2 and stringi 1.8.7. Hospital selection additionally uses data.table 1.18.2.1.

## Cohort and measurements

Eligible adult first ICU stays in a hospitalization have surgery recorded on the UTC admission date. Preoperative CAR uses the last valid value for each assay on preoperative days 7 through 1. When surgery is recorded on both the ICU admission date and the preceding date, preoperative CAR is unavailable. Early ICU CAR uses the first valid value for each assay from admission through hour 24. CRP is expressed in mg/L and albumin in g/dL.

The main cohort includes stays lasting more than 24 hours. A positive CAM-ICU assessment from 8 days before ICU admission through hour 24 excludes the stay. The last assessment within the first 24 hours must be negative. Follow-up runs from after hour 24 through ICU discharge or hour 168, whichever comes first. Any follow-up positive establishes delirium, including when results at the same time differ. A negative outcome requires a negative assessment with no positive, conflicting or unrecognized entry. Stays with an unknown outcome are counted in the flow.

## Numeric outputs

- `selection.csv`, `characteristics.csv`, `ascertainment.csv` and `cohort_summary.csv` give counts, denominators and quantiles for the selection flow, Table 1, Table S1 and the accompanying text.
- `auc.csv` and `leave_one_hospital_out.csv` give numeric estimates for Table 2, Table S2 and the analysis omitting each contributing hospital in turn. The sensitivity analyses restrict stays to at least 48 hours or require the last negative assessment at hours 21–24, respectively. Only hospitals with both outcomes contribute to AUCs, weighted by their positive stays. The 95% confidence intervals use 10,000 patient bootstrap draws with seed 20261205. The paired analysis uses the same patients and draws for both markers.
- `cutoffs.csv` gives the pooled confusion-matrix counts, sensitivity and specificity with 95% intervals, and positive and negative predictive values at CAR ≥1 (Table S3). Rates are proportions.
- `first_day_auc.csv`, `first_day_counts.csv` and `first_day_measurement_order.csv` give the post hoc analysis for Table S4. Among otherwise eligible stays without a pre-ICU positive, a CAM-ICU positive at any time from admission through hour 24 establishes an outcome regardless of later assessments. For all other stays, the main eligibility and outcome rules apply. Changes in AUC use the same patient bootstrap draws for both outcome definitions. The timing summary compares the first positive assessment with the later timestamp of the two CAR components.

OneICU data access is managed by MeDiCU. [OneICU database documentation](https://github.com/medicu-inc/one-icu)
