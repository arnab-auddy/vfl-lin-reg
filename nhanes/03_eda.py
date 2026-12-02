"""Thorough EDA + signal check for the final 2-party design:

  Server 1 = Interview   (Demographics + Questionnaire)
  Server 2 = MEC         (Examination + Laboratory; label owner, since SBP is
                          itself measured at the MEC alongside BMI/waist/pulse
                          and the lab panel)

Reuses data/processed/* built by 02_build_dataset.py (that script's
"Server 2/Examination" + "Server 3/Laboratory" jointly constitute the MEC
party here). Produces figures/*.png and data/processed/*.{json,csv}.
"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_squared_error, r2_score

ROOT = pathlib.Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"figure.dpi": 140, "font.size": 9})

with open(PROC / "dataset_summary.json") as f:
    dsum = json.load(f)
outcome = dsum["outcome"]
server1_raw = dsum["server1_interview"]
exam_raw = dsum["server2_examination"]
lab_raw = dsum["server3_laboratory"]
mec_raw = exam_raw + lab_raw

merged = pd.read_csv(PROC / "merged_raw.csv")

# ============================================================== missingness
miss = merged.drop(columns=["SEQN", "split"]).isna().mean().sort_values(ascending=False)
miss = miss[miss > 0]
fig, ax = plt.subplots(figsize=(7, 4.3))
ax.barh(miss.index[::-1], (miss.values[::-1] * 100), color="#4C72B0")
ax.set_xlabel("Percent missing (%)")
ax.set_title("Missingness by variable\n(analytic sample: adults 20+, valid SBP, not confirmed pregnant)", fontsize=9)
fig.tight_layout()
fig.savefig(FIG / "missingness.png")
plt.close(fig)

# ============================================================== outcome distribution
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(merged[outcome].dropna(), bins=40, color="#55A868", edgecolor="white")
ax.set_xlabel("Average systolic blood pressure (mmHg)")
ax.set_ylabel("Count")
ax.set_title("Distribution of outcome $Y$ (avg. SBP), analytic sample")
fig.tight_layout()
fig.savefig(FIG / "outcome_hist.png")
plt.close(fig)

# ============================================================== bivariate: sex, med use, race
fig, axes = plt.subplots(1, 3, figsize=(12, 4))
merged.boxplot(column=outcome, by="sex", ax=axes[0]); axes[0].set_title("SBP by sex"); axes[0].set_xlabel("")
merged.boxplot(column=outcome, by="bp_med_use", ax=axes[1]); axes[1].set_title("SBP by antihypertensive med. use"); axes[1].set_xlabel("0=no, 1=yes")
merged.boxplot(column=outcome, by="race_eth", ax=axes[2]); axes[2].set_title("SBP by race/ethnicity"); axes[2].set_xlabel("")
axes[2].tick_params(axis="x", rotation=45, labelsize=6)
fig.suptitle("")
fig.tight_layout()
fig.savefig(FIG / "sbp_by_group.png")
plt.close(fig)

# ============================================================== SBP vs age & MEC continuous vars
cont_mec = ["bmi", "waist", "pulse", "total_chol", "hdl_chol", "triglycerides", "hba1c", "creatinine"]
fig, axes = plt.subplots(3, 3, figsize=(13, 10))
axes = axes.ravel()
axes[0].scatter(merged["age"], merged[outcome], s=4, alpha=0.3, color="#4C72B0")
axes[0].set_xlabel("age"); axes[0].set_ylabel(outcome); axes[0].set_title("SBP vs age (Server 1)")
for i, c in enumerate(cont_mec, start=1):
    sub = merged[[c, outcome]].dropna()
    axes[i].scatter(sub[c], sub[outcome], s=4, alpha=0.3, color="#C44E52")
    axes[i].set_xlabel(c); axes[i].set_title(f"SBP vs {c} (Server 2)")
axes[-1].axis("off")
fig.tight_layout()
fig.savefig(FIG / "scatter_covariates.png")
plt.close(fig)

# ============================================================== correlation heatmap
corr_vars = ["age", outcome] + cont_mec
corr = merged[corr_vars].corr()
fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(corr.values, vmin=-1, vmax=1, cmap="RdBu_r")
ax.set_xticks(range(len(corr_vars))); ax.set_xticklabels(corr_vars, rotation=45, ha="right")
ax.set_yticks(range(len(corr_vars))); ax.set_yticklabels(corr_vars)
for i in range(len(corr_vars)):
    for j in range(len(corr_vars)):
        ax.text(j, i, f"{corr.values[i, j]:.2f}", ha="center", va="center", fontsize=7)
fig.colorbar(im, ax=ax, shrink=0.8, label="Pearson correlation")
ax.set_title("Correlation: outcome (Server 1's age + Server 2's MEC covariates)")
fig.tight_layout()
fig.savefig(FIG / "correlation_heatmap.png")
plt.close(fig)
corr.to_csv(PROC / "correlation_matrix.csv")

# ============================================================== descriptive stats
desc = merged[["age", "income_poverty_ratio"] + cont_mec + [outcome]].describe().T
desc = desc[["count", "mean", "std", "min", "25%", "50%", "75%", "max"]].round(3)
desc.to_csv(PROC / "summary_stats.csv")

cat_summary = {c: merged[c].value_counts(dropna=False).to_dict()
               for c in ["sex", "race_eth", "education", "smoking_status", "alcohol_use", "bp_med_use"]}

# ============================================================== signal check
tr = pd.read_csv(PROC / "train_imputed.csv")
te = pd.read_csv(PROC / "test_imputed.csv")
feature_cols = [c for c in tr.columns if c not in ("SEQN", outcome)]
prefixes_s1 = ["age", "sex_", "race_eth_", "education_", "income_poverty_ratio",
               "smoking_status_", "alcohol_use_", "physically_active", "bp_med_use"]
server1_cols = [c for c in feature_cols if any(c == p or c.startswith(p) for p in prefixes_s1)]
exam_cols = ["bmi", "waist", "pulse"]
lab_cols = [c for c in feature_cols if c not in server1_cols and c not in exam_cols]
mec_cols = exam_cols + lab_cols


def fit_eval(cols):
    Xtr, ytr = tr[cols].values.astype(float), tr[outcome].values.astype(float)
    Xte, yte = te[cols].values.astype(float), te[outcome].values.astype(float)
    m = LinearRegression().fit(Xtr, ytr)
    pred = m.predict(Xte)
    return {"r2": float(r2_score(yte, pred)), "mse": float(mean_squared_error(yte, pred)), "n_features": len(cols)}


results = {
    "server1_interview_only": fit_eval(server1_cols),
    "server2_mec_only": fit_eval(mec_cols),
    "centralized": fit_eval(server1_cols + mec_cols),
    # internal composition of the MEC party
    "mec_exam_only": fit_eval(exam_cols),
    "mec_exam_plus_lab": fit_eval(mec_cols),
}
results["r2_gain_interview_over_mec_alone"] = results["server1_interview_only"]["r2"] - results["server2_mec_only"]["r2"]
results["r2_gain_from_federation"] = results["centralized"]["r2"] - results["server2_mec_only"]["r2"]
results["server1_feature_names"] = server1_cols
results["server2_feature_names"] = mec_cols

# OLS with full coefficient table + p-values (centralized model)
Xtr_sm = sm.add_constant(tr[server1_cols + mec_cols].astype(float))
ols = sm.OLS(tr[outcome].astype(float), Xtr_sm).fit()
coef_table = pd.DataFrame({"coef": ols.params, "std_err": ols.bse, "t": ols.tvalues, "p_value": ols.pvalues})
coef_table.to_csv(PROC / "ols_coefficients.csv")
results["ols_train_r2"] = float(ols.rsquared)
results["ols_train_adj_r2"] = float(ols.rsquared_adj)

with open(PROC / "eda_results.json", "w") as f:
    json.dump({"cat_summary": cat_summary, "signal_check": results}, f, indent=2)

print(json.dumps(results, indent=2, default=str))

# ============================================================== bar chart: main 3-way comparison
fig, ax = plt.subplots(figsize=(7, 4.5))
labels = ["Server 2 (MEC)\nonly", "Server 1\n(Interview) only", "Centralized\n(both)"]
vals = [results["server2_mec_only"]["r2"], results["server1_interview_only"]["r2"], results["centralized"]["r2"]]
colors = ["#C44E52", "#4C72B0", "#55A868"]
bars = ax.bar(labels, vals, color=colors)
for i, v in enumerate(vals):
    ax.text(i, v + 0.005, f"{v:.3f}", ha="center", fontsize=10)
ax.set_ylabel("Test $R^2$")
ax.set_title("Predicting SBP: MEC alone vs. Interview alone vs. centralized")
fig.tight_layout()
fig.savefig(FIG / "baseline_bar.png")
plt.close(fig)

# ============================================================== bar chart: MEC internal composition
fig, ax = plt.subplots(figsize=(6, 4.5))
labels2 = ["Exam only\n(BMI, waist, pulse)", "Exam + Lab\n(full MEC panel)"]
vals2 = [results["mec_exam_only"]["r2"], results["mec_exam_plus_lab"]["r2"]]
bars2 = ax.bar(labels2, vals2, color=["#DD8452", "#C44E52"])
for i, v in enumerate(vals2):
    ax.text(i, v + 0.003, f"{v:.3f}", ha="center", fontsize=10)
ax.set_ylabel("Test $R^2$")
ax.set_title("Server 2 (MEC) internal composition:\nexam vitals alone vs. exam + lab panel")
fig.tight_layout()
fig.savefig(FIG / "mec_composition_bar.png")
plt.close(fig)
