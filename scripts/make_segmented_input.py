"""Build the input for segmented_regression.R from the cleaned D1 file.

One row per measure x cause x location x year (both sexes, age-standardised rate),
with SE = (upper - lower) / (2 * 1.96) from the GBD 95% uncertainty interval.
Output: 05_segmented/input_ASR_bothsexes.csv
"""
import pandas as pd

d1 = pd.read_csv("02_clean/D1_trends_allyears_clean.csv")
s = d1[(d1.sex == "Both") & (d1.metric == "Rate") & (d1.age == "Age-standardized")].copy()
s["se"] = (s.upper - s.lower) / (2 * 1.96)
s = (s.rename(columns={"val": "asr"})[["measure", "cause", "location", "year", "asr", "se"]]
       .sort_values(["measure", "cause", "location", "year"]))
s.to_csv("05_segmented/input_ASR_bothsexes.csv", index=False)
print(s.shape)
