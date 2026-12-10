"""Task 4 part 3: SDI analysis (O5).
Expected ASR by SDI: LOESS (frac 0.5) over 204 countries x 1990/2019/2021.
Observed/expected ratio for GCC countries. Spearman correlation across countries in 2021.
"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.nonparametric.smoothers_lowess import lowess
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "04_outputs/"
sdi = pd.read_csv("02_clean/D5_SDI_clean.csv")
d4 = pd.read_csv("02_clean/D4_allcountries_ASR_clean.csv").merge(sdi, on=["location_id", "year"])
d1 = pd.read_csv("02_clean/D1_trends_allyears_clean.csv")
GCC = ["Saudi Arabia", "United Arab Emirates", "Kuwait", "Qatar", "Oman", "Bahrain"]
CAUSES = ["Oral disorders", "Caries of deciduous teeth", "Caries of permanent teeth",
          "Periodontal diseases", "Edentulism", "Other oral disorders"]

# consistency check: SDI series vs compact extract for GCC
s_chk = pd.read_csv("02_clean/D5_SDI_clean.csv")
assert s_chk.groupby(["location_id", "year"]).size().max() == 1

rows, cor = [], []
curves = {}
for m in ["Prevalence", "YLDs"]:
    for c in CAUSES:
        d = d4[(d4.measure == m) & (d4.cause == c)]
        fit = lowess(d.val, d.sdi, frac=0.5, return_sorted=True)
        curves[(m, c)] = fit
        exp = lambda x: np.interp(x, fit[:, 0], fit[:, 1])
        r = d[d.year == 2021]
        rho, p = spearmanr(r.sdi, r.val)
        cor.append(dict(measure=m, cause=c, spearman_rho_2021=rho, p_value=p, n=len(r)))
        for _, x in d[d.location.isin(GCC)].iterrows():
            rows.append(dict(measure=m, cause=c, location=x.location, year=x.year, sdi=x.sdi,
                             observed=x.val, expected=exp(x.sdi), obs_exp_ratio=x.val / exp(x.sdi)))
oe = pd.DataFrame(rows); cor = pd.DataFrame(cor)
print(cor.round(3).to_string(index=False))
print(oe[(oe.measure == "Prevalence") & (oe.year == 2021)].pivot_table(index="location", columns="cause", values="obs_exp_ratio").round(2).to_string())

oe.to_csv(OUT + "T6_SDI_observed_expected.csv", index=False)
cor.to_csv(OUT + "T6b_SDI_spearman_2021.csv", index=False)
with pd.ExcelWriter(OUT + "GCC_oral_GBD2021_results.xlsx", engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
    oe.to_excel(xw, sheet_name="T6_SDI_obs_exp", index=False)
    cor.to_excel(xw, sheet_name="T6b_SDI_spearman", index=False)
    sdi.to_excel(xw, sheet_name="S7_SDI_values", index=False)

# Figure 6: ASPR vs SDI, expected curve, GCC paths 1990-2021
PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
COL = dict(zip(GCC, PAL))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
gid = {"Saudi Arabia": 152, "United Arab Emirates": 156, "Kuwait": 145, "Qatar": 151, "Oman": 150, "Bahrain": 140}
fig, axs = plt.subplots(2, 3, figsize=(11, 6.6), dpi=300)
for ax, c in zip(axs.flat, CAUSES):
    d = d4[(d4.measure == "Prevalence") & (d4.cause == c) & (d4.year == 2021)]
    ax.scatter(d.sdi, d.val, s=9, color="#c4c4c4", edgecolor="none", label="Other countries (2021)")
    f = curves[("Prevalence", c)]
    ax.plot(f[:, 0], f[:, 1], color="#191919", lw=1.6, label="Expected by SDI")
    for loc in GCC:
        s = d1[(d1.measure == "Prevalence") & (d1.cause == c) & (d1.location == loc) & (d1.sex == "Both")
               & (d1.metric == "Rate") & (d1.age == "Age-standardized")][["year", "val"]] \
            .merge(sdi[sdi.location_id == gid[loc]], on="year").sort_values("year")
        ax.plot(s.sdi, s.val, color=COL[loc], lw=2, label=loc)
        ax.plot(s.sdi.iloc[-1], s.val.iloc[-1], "o", color=COL[loc], ms=5, mec="white", mew=1)
    ax.set_title(c, fontsize=9.5, loc="left"); ax.set_xlabel("SDI", fontsize=8)
axs[0, 0].set_ylabel("ASPR per 100 000"); axs[1, 0].set_ylabel("ASPR per 100 000")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=8)
fig.suptitle("Age-standardised prevalence vs SDI: GCC trajectories 1990–2021 (dot = 2021)", x=0.01, ha="left", fontsize=11)
fig.tight_layout(rect=(0, 0.08, 1, 0.96)); fig.savefig(OUT + "Fig6_SDI.png"); plt.close(fig)
print("saved")
