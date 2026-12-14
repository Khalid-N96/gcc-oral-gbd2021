"""Task 4 part 2: standard weights, Das Gupta decomposition, GCC pooled ASR, GOHAP.
Inputs: 02_clean D1, D2, D3. Pooled rates use the published GBD 2021 world population age
standard; the weights are checked by reproducing GBD's own age-standardised rates.
"""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "04_outputs/"
d1 = pd.read_csv("02_clean/D1_trends_allyears_clean.csv")
d2 = pd.read_csv("02_clean/D2_agespecific_counts_clean.csv")
d3 = pd.read_csv("02_clean/D3_population_clean.csv")
GCC = ["Saudi Arabia", "United Arab Emirates", "Kuwait", "Qatar", "Oman", "Bahrain"]
CAUSES = ["Oral disorders", "Caries of deciduous teeth", "Caries of permanent teeth",
          "Periodontal diseases", "Edentulism", "Other oral disorders"]
AGES = ["<5 years"] + [f"{a}-{a+4} years" for a in range(5, 95, 5)] + ["95+ years"]
YEARS = [1990, 2019, 2021]

pop = d3[d3.age.isin(AGES)].pivot_table(index=["location", "year"], columns="age", values="val")[AGES]
cnt = d2.pivot_table(index=["measure", "cause", "location", "year"], columns="age", values="val")[AGES]
asr = d1[(d1.sex == "Both") & (d1.metric == "Rate") & (d1.age == "Age-standardized")] \
    .set_index(["measure", "cause", "location", "year"]).val

# ---------- 1. GBD 2021 world population age standard (published, percent) ----------
# Under-5 is the sum of the six GBD under-5 groups (early neonatal ... 2-4 years).
U5 = [0.039623, 0.117777, 0.864776, 1.01009, 2.01613, 5.9934]
STD = [sum(U5), 9.65824, 8.99361, 8.28913, 7.80122, 7.59144, 7.32171, 6.82805, 6.14735, 5.51133,
       4.91312, 4.34586, 3.68223, 2.98509, 2.26526, 1.59758, 1.09729, 0.604519, 0.246663, 0.078509]
w = np.array(STD) / 100
W = pd.Series(w, index=AGES, name="weight")
X, y, keys = [], [], []
for (m, c, l, yr), row in cnt.iterrows():
    X.append(row.values / pop.loc[(l, yr)].values * 1e5); y.append(asr.loc[(m, c, l, yr)]); keys.append((m, c, l, yr))
X, y = np.array(X), np.array(y)
fit = X @ w
relerr = np.abs(fit / y - 1)
val = pd.DataFrame(keys, columns=["measure", "cause", "location", "year"]).assign(gbd_asr=y, recomputed=fit, rel_error_pct=100 * relerr)
print("weights sum", W.sum().round(6), "| median rel err %", np.median(relerr) * 100, "| max", relerr.max() * 100)
print(val.groupby("cause").rel_error_pct.max().round(3))

# ---------- 2. GCC pooled ASR + GOHAP ----------
rows = []
for m in ["Prevalence", "YLDs"]:
    for c in CAUSES:
        for yr in YEARS:
            N = sum(cnt.loc[(m, c, l, yr)].values for l in GCC)
            P = sum(pop.loc[(l, yr)].values for l in GCC)
            rows.append(dict(measure=m, cause=c, year=yr, cases=N.sum(), population=P.sum(),
                             crude_rate=N.sum() / P.sum() * 1e5, ASR_pooled=(N / P * 1e5) @ w))
gcc = pd.DataFrame(rows)
gw = gcc.pivot_table(index=["measure", "cause"], columns="year", values="ASR_pooled")
gw["pct_1990_2021"] = 100 * (gw[2021] / gw[1990] - 1)
gw["pct_2019_2021"] = 100 * (gw[2021] / gw[2019] - 1)
glob = asr.xs("Global", level="location").unstack("year")[YEARS]
gw = gw.join(glob.rename(columns={1990: "Global_1990", 2019: "Global_2019", 2021: "Global_2021"}))
gw["Global_pct_2019_2021"] = 100 * (gw.Global_2021 / gw.Global_2019 - 1)
# GOHAP: 10% relative reduction 2019->2030; linear path implies -1.82% by 2021
gw["GOHAP_required_by_2021_pct"] = -10 * 2 / 11
print(gw.round(2).to_string())

# ---------- 3. Das Gupta decomposition (cases 1990 -> 2021) ----------
def das_gupta(P1, A1, R1, P2, A2, R2):
    eP = (P2 - P1) * ((A1 @ R1 + A2 @ R2) / 3 + (A1 @ R2 + A2 @ R1) / 6)
    eA = ((A2 - A1) * ((P1 * R1 + P2 * R2) / 3 + (P1 * R2 + P2 * R1) / 6)).sum()
    eR = ((R2 - R1) * ((P1 * A1 + P2 * A2) / 3 + (P1 * A2 + P2 * A1) / 6)).sum()
    return eP, eA, eR

dec = []
for m in ["Prevalence", "YLDs"]:
    for c in CAUSES:
        for l in GCC + ["GCC (pooled)"]:
            locs = GCC if l == "GCC (pooled)" else [l]
            parts = {}
            for yr in [1990, 2021]:
                N = sum(cnt.loc[(m, c, x, yr)].values for x in locs)
                Pa = sum(pop.loc[(x, yr)].values for x in locs)
                parts[yr] = (Pa.sum(), Pa / Pa.sum(), np.divide(N, Pa))
            (P1, A1, R1), (P2, A2, R2) = parts[1990], parts[2021]
            eP, eA, eR = das_gupta(P1, A1, R1, P2, A2, R2)
            tot = P2 * (A2 @ R2) - P1 * (A1 @ R1)
            assert abs((eP + eA + eR) - tot) < 1e-6 * max(1, abs(tot))
            dec.append(dict(measure=m, cause=c, location=l, cases_1990=P1 * (A1 @ R1), cases_2021=P2 * (A2 @ R2),
                            total_change=tot, population_growth=eP, ageing=eA, epidemiological_change=eR,
                            pct_population=100 * eP / tot, pct_ageing=100 * eA / tot, pct_epidemiological=100 * eR / tot))
dec = pd.DataFrame(dec)
print(dec[(dec.measure == "Prevalence")][["cause", "location", "total_change", "pct_population", "pct_ageing", "pct_epidemiological"]].round(1).to_string(index=False))

# ---------- Save ----------
W.to_csv(OUT + "S5_standard_weights.csv")
val.to_csv(OUT + "S6_weight_validation.csv", index=False)
gw.reset_index().to_csv(OUT + "T4_GCC_pooled_GOHAP.csv", index=False)
dec.to_csv(OUT + "T5_decomposition_1990_2021.csv", index=False)
with pd.ExcelWriter(OUT + "GCC_oral_GBD2021_results.xlsx", engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
    gw.reset_index().to_excel(xw, sheet_name="T4_GCC_pooled_GOHAP", index=False)
    dec.to_excel(xw, sheet_name="T5_Decomposition", index=False)
    W.reset_index().to_excel(xw, sheet_name="S5_Std_weights", index=False)
    val.to_excel(xw, sheet_name="S6_Weight_validation", index=False)

# ---------- Figure 5: decomposition (prevalent cases), share of change ----------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
COLS = {"population_growth": "#257de0", "ageing": "#f47230", "epidemiological_change": "#00b894"}
LAB = {"population_growth": "Population growth", "ageing": "Age-structure change", "epidemiological_change": "Epidemiological change"}
order = GCC + ["GCC (pooled)"]
fig, axs = plt.subplots(2, 3, figsize=(11, 6.4), dpi=300, sharey=True)
for ax, c in zip(axs.flat, CAUSES):
    s = dec[(dec.measure == "Prevalence") & (dec.cause == c)].set_index("location").reindex(order[::-1])
    yy = np.arange(len(s))
    pos = np.zeros(len(s)); neg = np.zeros(len(s))
    for k in COLS:
        v = s[k].values / 1e3
        left = np.where(v >= 0, pos, neg)
        ax.barh(yy, v, left=left, color=COLS[k], height=0.62, edgecolor="white", linewidth=1, label=LAB[k])
        pos += np.where(v >= 0, v, 0); neg += np.where(v < 0, v, 0)
    ax.plot(s.total_change.values / 1e3, yy, "D", color="#191919", ms=4, label="Net change")
    ax.axvline(0, color="#999999", lw=0.8)
    ax.set_title(c, fontsize=9.5, loc="left"); ax.set_yticks(yy); ax.set_yticklabels(s.index, fontsize=8)
    ax.set_xlabel("Change in prevalent cases (thousands)", fontsize=8)
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False)
fig.suptitle("Decomposition of change in prevalent cases, 1990–2021", x=0.01, ha="left", fontsize=11)
fig.tight_layout(rect=(0, 0.06, 1, 0.96)); fig.savefig(OUT + "Fig5_decomposition.png"); plt.close(fig)
print("saved")
