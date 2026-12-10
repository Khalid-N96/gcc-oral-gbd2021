"""Add the segmented-regression results (from segmented_regression.R) to the results workbook.

Adds AAPC_CI, trend_AAPC and joinpoints to T1-T3, a sheet S1_APC_segments (APC by segment)
and a sheet S8_AAPC_all (AAPC for every series).
Run after analysis.py, analysis2.py, analysis3.py and segmented_regression.R.
"""
import pandas as pd

WB = "04_outputs/GCC_oral_GBD2021_results.xlsx"
A = pd.read_csv("04_outputs/T_AAPC_fullperiod.csv")
S = pd.read_csv("04_outputs/T_APC_segments.csv")
A["AAPC_CI"] = A.apply(lambda r: f"{r.AAPC:.2f} ({r.AAPC_lo:.2f} to {r.AAPC_hi:.2f})", axis=1)
A["trend_AAPC"] = A["trend"]
S["start"] = S.start.round(1)
S["end"] = S.end.round(1)
S["APC_CI"] = S.apply(lambda r: f"{r.APC:.2f} ({r.lo:.2f} to {r.hi:.2f})", axis=1)

sheets = pd.read_excel(WB, sheet_name=None)
out = {}
for name, df in sheets.items():
    if name in ("T1_Prevalence", "T2_Incidence", "T3_YLDs"):
        m = {"T1_Prevalence": "Prevalence", "T2_Incidence": "Incidence", "T3_YLDs": "YLDs"}[name]
        df = df.merge(A[A.measure == m][["cause", "location", "AAPC_CI", "trend_AAPC", "joinpoints"]],
                      on=["cause", "location"], how="left")
    out[name] = df
out["S1_APC_segments"] = S[["measure", "cause", "location", "segment", "start", "end", "APC", "lo", "hi", "APC_CI"]]
out["S8_AAPC_all"] = A[["measure", "cause", "location", "K", "joinpoints", "AAPC", "AAPC_lo", "AAPC_hi",
                        "AAPC_CI", "trend", "BIC"]]
first = ["T1_Prevalence", "T2_Incidence", "T3_YLDs", "S1_APC_segments"]
order = first + [n for n in out if n not in first]
with pd.ExcelWriter(WB, engine="openpyxl") as xw:
    for n in order:
        out[n].to_excel(xw, sheet_name=n, index=False)
print(order)
