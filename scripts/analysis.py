"""Task 4 analysis: GBD 2021 oral conditions in GCC countries.
Inputs: 02_clean/D1, D2, D4. Outputs: 04_outputs/*.csv, *.xlsx, figures.
Trend breakpoints (APC/AAPC) are fitted separately in R: see segmented_regression.R.
"""
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

OUT = "04_outputs/"
d1 = pd.read_csv("02_clean/D1_trends_allyears_clean.csv")
d2 = pd.read_csv("02_clean/D2_agespecific_counts_clean.csv")
d4 = pd.read_csv("02_clean/D4_allcountries_ASR_clean.csv")

GCC = ["Saudi Arabia", "United Arab Emirates", "Kuwait", "Qatar", "Oman", "Bahrain"]
LOCS = GCC + ["North Africa and Middle East", "Global"]
CAUSES = ["Oral disorders", "Caries of deciduous teeth", "Caries of permanent teeth",
          "Periodontal diseases", "Edentulism", "Other oral disorders"]
MEAS = ["Prevalence", "Incidence", "YLDs"]

def fmt(v, lo, hi, dec=1):
    return f"{v:,.{dec}f} ({lo:,.{dec}f}–{hi:,.{dec}f})"

# ---------- EAPC ----------
def eapc(years, y):
    X = sm.add_constant(np.asarray(years, float))
    m = sm.OLS(np.log(np.asarray(y, float)), X).fit()
    b, se = m.params[1], m.bse[1]
    f = lambda x: 100 * (np.exp(x) - 1)
    return f(b), f(b - 1.96 * se), f(b + 1.96 * se), m.pvalues[1]

# ---------- Tables 1-3: levels, % change, EAPC ----------
rows = []
for meas in MEAS:
    for cause in CAUSES:
        for loc in LOCS:
            base = d1[(d1.measure == meas) & (d1.cause == cause) & (d1.location == loc)]
            if base.empty:
                continue
            for sex in ["Both", "Male", "Female"]:
                b = base[base.sex == sex]
                asr = b[(b.metric == "Rate") & (b.age == "Age-standardized")].sort_values("year")
                cnt = b[(b.metric == "Number") & (b.age == "All ages")].set_index("year")
                a = asr.set_index("year")
                e = eapc(asr.year, asr.val)
                r = dict(measure=meas, cause=cause, location=loc, sex=sex,
                         count_1990=cnt.loc[1990, "val"], count_2021=cnt.loc[2021, "val"],
                         count_2021_UI=fmt(cnt.loc[2021, "val"], cnt.loc[2021, "lower"], cnt.loc[2021, "upper"], 0),
                         count_pct_change=100 * (cnt.loc[2021, "val"] / cnt.loc[1990, "val"] - 1),
                         asr_1990=a.loc[1990, "val"], asr_1990_UI=fmt(a.loc[1990, "val"], a.loc[1990, "lower"], a.loc[1990, "upper"]),
                         asr_2019=a.loc[2019, "val"], asr_2021=a.loc[2021, "val"],
                         asr_2021_UI=fmt(a.loc[2021, "val"], a.loc[2021, "lower"], a.loc[2021, "upper"]),
                         asr_pct_change=100 * (a.loc[2021, "val"] / a.loc[1990, "val"] - 1),
                         EAPC=e[0], EAPC_lo=e[1], EAPC_hi=e[2], EAPC_p=e[3],
                         EAPC_CI=f"{e[0]:.2f} ({e[1]:.2f} to {e[2]:.2f})")
                r["trend"] = "increasing" if e[1] > 0 else ("decreasing" if e[2] < 0 else "stable")
                rows.append(r)
res = pd.DataFrame(rows)

# ---------- Sex ratio 2021 ----------
sexr = (res[res.sex != "Both"].pivot_table(index=["measure", "cause", "location"], columns="sex", values="asr_2021")
        .assign(MF_ratio=lambda t: t.Male / t.Female).reset_index())

# ---------- Global rank (D4) ----------
rk = d4[(d4.year == 2021)].copy()
rk["rank_of_204"] = rk.groupby(["measure", "cause"]).val.rank(ascending=False, method="min").astype(int)
rank = rk[rk.location.isin(GCC)][["measure", "cause", "location", "val", "rank_of_204"]]

# ---------- Age distribution 2021 (D2, GCC pooled counts) ----------
AGE_ORDER = ["<5 years"] + [f"{a}-{a+4} years" for a in range(5, 95, 5)] + ["95+ years"]
ag = (d2[(d2.year == 2021) & (d2.measure == "Prevalence")]
      .groupby(["cause", "age"]).val.sum().unstack("cause").reindex(AGE_ORDER))

# ---------- Save ----------
res.to_csv(OUT + "T_levels_trends.csv", index=False)
with pd.ExcelWriter(OUT + "GCC_oral_GBD2021_results.xlsx") as xw:
    t1 = res[(res.sex == "Both") & (res.measure == "Prevalence")][
        ["cause", "location", "count_2021_UI", "count_pct_change", "asr_1990_UI", "asr_2021_UI", "asr_pct_change", "EAPC_CI", "trend"]]
    t1.to_excel(xw, "T1_Prevalence", index=False)
    res[(res.sex == "Both") & (res.measure == "Incidence")][t1.columns].to_excel(xw, "T2_Incidence", index=False)
    res[(res.sex == "Both") & (res.measure == "YLDs")][t1.columns].to_excel(xw, "T3_YLDs", index=False)
    sexr.to_excel(xw, "S2_Sex_ratio_2021", index=False)
    rank.to_excel(xw, "S3_Global_rank_2021", index=False)
    ag.reset_index().to_excel(xw, "S4_Age_dist_cases_2021", index=False)
    res.to_excel(xw, "All_results", index=False)

# ---------- Figures ----------
PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
COL = dict(zip(GCC, PAL)); COL["North Africa and Middle East"] = "#666666"; COL["Global"] = "#191919"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

def trend_panel(ax, meas, cause, legend=False):
    for loc in LOCS:
        s = d1[(d1.measure == meas) & (d1.cause == cause) & (d1.location == loc) & (d1.sex == "Both")
               & (d1.metric == "Rate") & (d1.age == "Age-standardized")].sort_values("year")
        ls = "--" if loc in ["Global", "North Africa and Middle East"] else "-"
        ax.plot(s.year, s.val, ls, color=COL[loc], lw=2 if loc in GCC else 1.6, label=loc)
    ax.set_title(cause, fontsize=9.5, loc="left")
    ax.set_xlim(1990, 2021)

MK = dict(zip(GCC, ["o", "s", "^", "D", "v", "P"]))
fig, ax = plt.subplots(figsize=(5.4, 3.6))
for loc in LOCS:
    s = d1[(d1.measure == "Prevalence") & (d1.cause == "Oral disorders") & (d1.location == loc) & (d1.sex == "Both")
           & (d1.metric == "Rate") & (d1.age == "Age-standardized")].sort_values("year")
    if loc in GCC:
        ax.plot(s.year, s.val, "-", color=COL[loc], lw=1.8, marker=MK[loc], markevery=5, ms=4, label=loc)
    else:
        ax.plot(s.year, s.val, "--", color=COL[loc], lw=1.5, label=loc)
ax.grid(False); ax.set_xlim(1989.5, 2021.5); ax.margins(y=0.04)
ax.set_ylabel("Age-standardised prevalence\nper 100 000", fontsize=9); ax.set_xlabel("Year", fontsize=9)
ax.tick_params(labelsize=7)
ax.set_title("Prevalence stayed above the global level in all six GCC countries", loc="left", fontsize=9)
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))  # outside the plot
fig.savefig(OUT + "Fig1_ASPR_trend_oral_disorders.png", dpi=400, bbox_inches="tight"); plt.close(fig)

fig, axs = plt.subplots(2, 3, figsize=(10, 6.2), dpi=300)
for ax, c in zip(axs.flat, CAUSES):
    trend_panel(ax, "Prevalence", c)
axs[0, 0].set_ylabel("ASPR per 100 000"); axs[1, 0].set_ylabel("ASPR per 100 000")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=8)
fig.suptitle("Age-standardised prevalence by oral condition, GCC countries, 1990–2021", x=0.01, ha="left", fontsize=11)
fig.tight_layout(rect=(0, 0.07, 1, 0.97)); fig.savefig(OUT + "Fig2_ASPR_trends_by_condition.png"); plt.close(fig)

# EAPC dot-and-CI plot (prevalence, Both)
e = res[(res.measure == "Prevalence") & (res.sex == "Both")]
fig, axs = plt.subplots(1, 6, figsize=(12, 3.8), dpi=300, sharey=True)
for ax, c in zip(axs, CAUSES):
    s = e[e.cause == c].set_index("location").reindex(LOCS[::-1])
    yy = np.arange(len(s))
    for i, (loc, r) in enumerate(s.iterrows()):
        ax.plot([r.EAPC_lo, r.EAPC_hi], [i, i], color=COL[loc], lw=2)
        ax.plot(r.EAPC, i, "o", color=COL[loc], ms=6, mec="white", mew=1.2)
    ax.axvline(0, color="#999999", lw=0.8)
    ax.set_title(c, fontsize=8.5, loc="left"); ax.set_yticks(yy); ax.set_yticklabels(s.index, fontsize=8)
    ax.set_xlabel("EAPC (%)", fontsize=8)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
fig.suptitle("EAPC of age-standardised prevalence, 1990–2021 (95% CI)", x=0.01, ha="left", fontsize=10.5)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(OUT + "Fig3_EAPC_prevalence.png"); plt.close(fig)

# Age distribution of prevalent cases 2021, GCC pooled, small multiples (one hue)
fig, axs = plt.subplots(2, 3, figsize=(10, 5.6), dpi=300, sharex=True)
for ax, c in zip(axs.flat, CAUSES):
    v = ag[c] / 1e3
    ax.bar(range(len(v)), v, color="#257de0", width=0.8)
    ax.set_title(c, fontsize=9, loc="left")
    ax.set_xticks(range(0, len(v), 2)); ax.set_xticklabels([AGE_ORDER[i].replace(" years", "") for i in range(0, len(v), 2)], rotation=60, fontsize=7)
axs[0, 0].set_ylabel("Prevalent cases (thousands)"); axs[1, 0].set_ylabel("Prevalent cases (thousands)")
fig.suptitle("Prevalent cases by age group, six GCC countries combined, 2021", x=0.01, ha="left", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(OUT + "Fig4_age_distribution_2021.png"); plt.close(fig)
print("done", res.shape)
