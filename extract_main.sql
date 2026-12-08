-- GoogleSQL. Replace the two dataset placeholders in your authorized environment.
-- Supply @eligible_sites as ARRAY<STRING> for the same frozen snapshot in both queries.
WITH icu_history AS (
  SELECT hospital_id, subject_id, hospital_admission_id, icu_stay_id,
    in_time, out_time, age, icu_mortality,
    MIN(in_time) OVER admission AS first_in,
    COUNTIF(in_time IS NULL) OVER admission AS missing_in
  FROM `YOUR_PROJECT.YOUR_DERIVED_SNAPSHOT_DATASET.extended_icu_stays_20260914`
  WINDOW admission AS (PARTITION BY hospital_id, subject_id, hospital_admission_id)
),
sites AS (
  SELECT hospital_id, FORMAT('SITE%03d', DENSE_RANK() OVER (ORDER BY hospital_id)) AS site
  FROM (SELECT DISTINCT hospital_id FROM icu_history WHERE age >= 18 AND in_time IS NOT NULL)
),
first_stays AS (
  SELECT *
  FROM icu_history
  QUALIFY COUNTIF(in_time = first_in) OVER (
    PARTITION BY hospital_id, subject_id, hospital_admission_id
  ) = 1 AND in_time = first_in
),
same_day AS (
  SELECT f.hospital_id, f.subject_id, f.icu_stay_id, t.site,
    f.in_time, f.out_time, f.age, f.icu_mortality, DATE(f.in_time, 'UTC') AS surgery_date,
    COUNTIF(s.date = DATE_SUB(DATE(f.in_time, 'UTC'), INTERVAL 1 DAY)) > 0 AS previous_day_surgery
  FROM first_stays AS f
  JOIN sites AS t USING (hospital_id)
  JOIN `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.surgery_20260914` AS s USING (icu_stay_id)
  WHERE f.age >= 18 AND f.subject_id IS NOT NULL AND f.hospital_admission_id IS NOT NULL
    AND f.icu_stay_id IS NOT NULL AND f.missing_in = 0
    AND t.site IN UNNEST(@eligible_sites)
    AND s.date BETWEEN DATE_SUB(DATE(f.in_time, 'UTC'), INTERVAL 1 DAY) AND DATE(f.in_time, 'UTC')
  GROUP BY f.hospital_id, f.subject_id, f.icu_stay_id, t.site,
    f.in_time, f.out_time, f.age, f.icu_mortality, surgery_date
  HAVING COUNTIF(s.date = DATE(f.in_time, 'UTC')) > 0
),
stays AS (
  SELECT *,
    ROW_NUMBER() OVER (ORDER BY icu_stay_id) AS study_stay_id,
    DENSE_RANK() OVER (ORDER BY subject_id) AS study_patient_id,
    TIMESTAMP_ADD(in_time, INTERVAL 24 HOUR) AS landmark,
    LEAST(out_time, TIMESTAMP_ADD(in_time, INTERVAL 168 HOUR)) AS end_time
  FROM same_day
),
landmark_stays AS (
  SELECT * FROM stays WHERE out_time > landmark
),
event_rows AS (
  SELECT 'A' AS kind, study_stay_id, study_patient_id, site, in_time, out_time,
    CAST(age AS FLOAT64) AS age, icu_mortality, previous_day_surgery,
    CAST(NULL AS TIMESTAMP) AS event_time, CAST(NULL AS STRING) AS camicu_score,
    CAST(NULL AS STRING) AS field_name, CAST(NULL AS STRING) AS lab_value,
    CAST(NULL AS STRING) AS unit, CAST(NULL AS BOOL) AS exceeded_range
  FROM stays
  UNION ALL
  SELECT 'C', s.study_stay_id, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
    c.time, c.camicu_score, NULL, NULL, NULL, NULL
  FROM landmark_stays AS s
  JOIN `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.camicu_20260914` AS c USING (icu_stay_id)
  WHERE c.time BETWEEN TIMESTAMP_SUB(s.in_time, INTERVAL 8 DAY) AND s.end_time
  UNION ALL
  SELECT 'L', s.study_stay_id, NULL, NULL, NULL, NULL, NULL, NULL, NULL,
    l.time, NULL, l.field_name, CAST(l.value AS STRING), l.unit, l.exceeded_range
  FROM landmark_stays AS s
  JOIN `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.laboratory_tests_blood_20260914` AS l USING (icu_stay_id)
  WHERE LOWER(TRIM(l.field_name)) IN ('crp', 'albumin')
    AND (l.time BETWEEN s.in_time AND s.landmark
      OR (NOT s.previous_day_surgery AND l.time < s.in_time
        AND DATE(l.time, 'UTC') BETWEEN DATE_SUB(s.surgery_date, INTERVAL 7 DAY)
                                    AND DATE_SUB(s.surgery_date, INTERVAL 1 DAY)))
)
SELECT *, COUNT(*) OVER () AS export_rows FROM event_rows
