-- Optional inputs for the documented hospital eligibility rule; GoogleSQL.
-- Use the same authorized snapshot and dataset placeholders as the two study extractions.
WITH adults AS (
  SELECT hospital_id, icu_stay_id, in_time, out_time
  FROM `YOUR_PROJECT.YOUR_DERIVED_SNAPSHOT_DATASET.extended_icu_stays_20260914`
  WHERE age >= 18 AND in_time IS NOT NULL
), sites AS (
  SELECT hospital_id, FORMAT('SITE%03d', DENSE_RANK() OVER (ORDER BY hospital_id)) AS site
  FROM (SELECT DISTINCT hospital_id FROM adults)
), candidates AS (
  SELECT s.site, a.icu_stay_id, a.in_time,
    LEAST(TIMESTAMP_DIFF(a.out_time, a.in_time, MICROSECOND) / 3600000000.0, 168) AS hours_available,
    ROW_NUMBER() OVER (ORDER BY a.icu_stay_id) AS screen_stay
  FROM adults a
  JOIN sites s USING (hospital_id)
  WHERE a.out_time >= TIMESTAMP_ADD(a.in_time, INTERVAL 30 HOUR)
    AND EXISTS (SELECT 1 FROM `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.surgery_20260914` surg
                WHERE surg.icu_stay_id = a.icu_stay_id
                  AND surg.date BETWEEN DATE_SUB(DATE(a.in_time, 'UTC'), INTERVAL 1 DAY) AND DATE(a.in_time, 'UTC'))
)
SELECT DISTINCT c.site, c.screen_stay, c.hours_available,
  TIMESTAMP_DIFF(k.time, c.in_time, MICROSECOND) / 3600000000.0 AS assessment_hour
FROM candidates c
LEFT JOIN `YOUR_PROJECT.YOUR_CLINICAL_SNAPSHOT_DATASET.camicu_20260914` k
  ON k.icu_stay_id = c.icu_stay_id
 AND k.time > TIMESTAMP_ADD(c.in_time, INTERVAL 6 HOUR)
 AND k.time <= TIMESTAMP_ADD(c.in_time, INTERVAL 150 HOUR)
 AND LOWER(TRIM(k.camicu_score)) IN ('positive','negative','unmeasurable')
