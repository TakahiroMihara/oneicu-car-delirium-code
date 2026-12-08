-- GoogleSQL. Replace the two dataset placeholders in your authorized environment.
-- Supply @eligible_sites as ARRAY<STRING> for the same frozen snapshot in both queries.
WITH hist AS (
  SELECT hospital_id, subject_id, hospital_admission_id, icu_stay_id, age,
    in_time, out_time, female, icu_admission_type, icu_admission_year,
    MIN(in_time) OVER adm AS first_in, COUNTIF(in_time IS NULL) OVER adm AS missing_in
  FROM `YOUR_PROJECT.YOUR_DERIVED_SNAPSHOT_DATASET.extended_icu_stays_20260914`
  WINDOW adm AS (PARTITION BY hospital_id, subject_id, hospital_admission_id)
), sites AS (
  SELECT hospital_id, FORMAT('SITE%03d',DENSE_RANK() OVER (ORDER BY hospital_id)) AS site
  FROM (SELECT DISTINCT hospital_id FROM hist WHERE age >= 18 AND in_time IS NOT NULL)
), first_stays AS (
  SELECT * FROM hist
  QUALIFY COUNTIF(in_time=first_in) OVER (PARTITION BY hospital_id,subject_id,hospital_admission_id)=1
    AND in_time=first_in
), frame AS (
  SELECT f.icu_stay_id,f.subject_id,t.site,f.in_time,f.out_time,f.age,f.female,
    f.icu_admission_type,f.icu_admission_year,
    STRING_AGG(DISTINCT s.kcode,'|' ORDER BY s.kcode) AS procedure_codes
  FROM first_stays f JOIN sites t USING(hospital_id)
  JOIN `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.surgery_20260914` s USING(icu_stay_id)
  WHERE f.age>=18 AND f.missing_in=0 AND f.subject_id IS NOT NULL
    AND f.hospital_admission_id IS NOT NULL AND f.icu_stay_id IS NOT NULL
    AND t.site IN UNNEST(@eligible_sites)
    AND s.date=DATE(f.in_time,'UTC')
  GROUP BY f.icu_stay_id,f.subject_id,t.site,f.in_time,f.out_time,f.age,f.female,
    f.icu_admission_type,f.icu_admission_year
), numbered AS (
  SELECT *, ROW_NUMBER() OVER (ORDER BY icu_stay_id) AS study_stay_id,
    DENSE_RANK() OVER (ORDER BY subject_id) AS study_patient_id,
    TIMESTAMP_ADD(in_time,INTERVAL 24 HOUR) AS landmark FROM frame
), eligible AS (
  SELECT * FROM numbered WHERE out_time>landmark
)
SELECT n.study_stay_id,n.study_patient_id,n.site,n.in_time,n.age,n.female,
  n.icu_admission_type,n.icu_admission_year,n.procedure_codes,
  h.end_time AS sofa_end,h.sofa_24hours AS sofa_total
FROM eligible n LEFT JOIN `YOUR_PROJECT.YOUR_DERIVED_SNAPSHOT_DATASET.sofa_hourly_20260914` h
  ON n.icu_stay_id=h.icu_stay_id AND h.end_time>TIMESTAMP_SUB(n.landmark,INTERVAL 1 HOUR)
  AND h.end_time<=n.landmark
