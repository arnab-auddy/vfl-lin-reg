"""Build the NHANES vertical-partition benchmark, matching NHANES's own
data-collection procedure:

  Server 1 = Interview   (Demographics + Questionnaire; collected in a household
             interview -- no clinic visit or physical measurement involved)
  Server 2 = MEC         (Examination + Laboratory; both collected during the same
             Mobile Examination Center visit -- the outcome, average systolic
             blood pressure, is measured here too, alongside BMI/waist/pulse and
             the lab panel)

Examination and Laboratory variables are kept in separate lists internally (see
`server2_examination` / `server3_laboratory` in the output summary) purely so the
EDA script can report Server 2's internal composition (exam-only vs. exam+lab);
for the benchmark itself they are one party, Server 2.

Outputs (data/processed/):
  merged_raw.csv
  train_imputed.csv / val_imputed.csv / test_imputed.csv
  dataset_summary.json
"""
import json
import pathlib

import numpy as np
import pandas as pd

RNG_SEED = 42
RAW = pathlib.Path(__file__).resolve().parent.parent / "data" / "raw"
OUT = pathlib.Path(__file__).resolve().parent.parent / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_sas(RAW / f"{name}.xpt", format="xport")


def build_outcome(bpxo):
    sbp_cols = ["BPXOSY1", "BPXOSY2", "BPXOSY3"]
    pls_cols = ["BPXOPLS1", "BPXOPLS2", "BPXOPLS3"]
    df = bpxo[["SEQN"] + sbp_cols + pls_cols].copy()
    df["SBP_avg"] = df[sbp_cols].mean(axis=1, skipna=True)
    df["n_sbp_readings"] = df[sbp_cols].notna().sum(axis=1)
    df["pulse_avg"] = df[pls_cols].mean(axis=1, skipna=True)
    return df[["SEQN", "SBP_avg", "n_sbp_readings", "pulse_avg"]]


def recode_smoking(smq020, smq040):
    if pd.isna(smq020) or smq020 in (7, 9):
        return np.nan
    if smq020 == 2:
        return "Never"
    if smq020 == 1:
        if smq040 in (1, 2):
            return "Current"
        if smq040 == 3:
            return "Former"
        return np.nan
    return np.nan


def recode_alcohol(alq111, alq121):
    if pd.isna(alq111):
        return np.nan
    if alq111 == 2:
        return "Never"
    if alq111 == 1:
        if pd.isna(alq121) or alq121 in (77, 99):
            return np.nan
        if alq121 <= 5:
            return "Weekly_or_more"
        if alq121 <= 7:
            return "Monthly"
        return "Rare"
    return np.nan


def recode_activity(row):
    cols = ["PAQ605", "PAQ620", "PAQ650", "PAQ665"]
    vals = [row.get(c) for c in cols]
    if any(v == 1 for v in vals if pd.notna(v)):
        return 1
    if all(pd.isna(v) or v in (7, 9) for v in vals):
        return np.nan
    return 0


def main():
    demo = read("P_DEMO")
    bpq = read("P_BPQ")
    smq = read("P_SMQ")
    paq = read("P_PAQ")
    alq = read("P_ALQ")
    bpxo = read("P_BPXO")
    bmx = read("P_BMX")
    tchol = read("P_TCHOL")
    hdl = read("P_HDL")
    ghb = read("P_GHB")
    biopro = read("P_BIOPRO")

    y = build_outcome(bpxo)

    df = demo.merge(y, on="SEQN", how="inner")
    df = df.merge(bpq[["SEQN", "BPQ020", "BPQ050A"]], on="SEQN", how="left")
    df = df.merge(smq[["SEQN", "SMQ020", "SMQ040"]], on="SEQN", how="left")
    df = df.merge(paq[["SEQN", "PAQ605", "PAQ620", "PAQ650", "PAQ665"]], on="SEQN", how="left")
    df = df.merge(alq[["SEQN", "ALQ111", "ALQ121"]], on="SEQN", how="left")
    df = df.merge(bmx[["SEQN", "BMXBMI", "BMXWAIST"]], on="SEQN", how="left")
    df = df.merge(tchol[["SEQN", "LBXTC"]], on="SEQN", how="left")
    df = df.merge(hdl[["SEQN", "LBDHDD"]], on="SEQN", how="left")
    df = df.merge(ghb[["SEQN", "LBXGH"]], on="SEQN", how="left")
    df = df.merge(biopro[["SEQN", "LBXSCR", "LBXSTR"]], on="SEQN", how="left")

    n_merged = len(df)
    df = df[df["RIDAGEYR"] >= 20].copy()
    n_adult = len(df)
    df = df[df["n_sbp_readings"] >= 1].copy()
    n_valid_sbp = len(df)
    df = df[df["RIDEXPRG"] != 1].copy()
    n_not_pregnant = len(df)

    # ---- Server 1: Interview (Demographics + Questionnaire) ----
    df["age"] = df["RIDAGEYR"]
    df["age2"] = df["age"] ** 2
    df["sex"] = df["RIAGENDR"].map({1.0: "Male", 2.0: "Female"})
    df["race_eth"] = df["RIDRETH3"].map({
        1.0: "Mexican_American", 2.0: "Other_Hispanic", 3.0: "NH_White",
        4.0: "NH_Black", 6.0: "NH_Asian", 7.0: "Other_Multi",
    })
    df["education"] = df["DMDEDUC2"].map({
        1.0: "LT9", 2.0: "9-11", 3.0: "HS_GED", 4.0: "Some_college", 5.0: "College_grad",
    })
    df["income_poverty_ratio"] = df["INDFMPIR"]
    df["smoking_status"] = df.apply(lambda r: recode_smoking(r["SMQ020"], r["SMQ040"]), axis=1)
    df["alcohol_use"] = df.apply(lambda r: recode_alcohol(r["ALQ111"], r["ALQ121"]), axis=1)
    df["physically_active"] = df.apply(recode_activity, axis=1)
    df["bp_med_use"] = np.where(df["BPQ050A"] == 1, 1, 0)

    # ---- Server 2: MEC -- Examination sub-component (label owner: SBP measured here too) ----
    df["bmi"] = df["BMXBMI"]
    df["waist"] = df["BMXWAIST"]
    df["pulse"] = df["pulse_avg"]

    # ---- Server 2: MEC -- Laboratory sub-component ----
    df["total_chol"] = df["LBXTC"]
    df["hdl_chol"] = df["LBDHDD"]
    df["triglycerides"] = df["LBXSTR"]
    df["hba1c"] = df["LBXGH"]
    df["creatinine"] = df["LBXSCR"]

    server1_vars = ["age", "age2", "sex", "race_eth", "education", "income_poverty_ratio",
                    "smoking_status", "alcohol_use", "physically_active", "bp_med_use"]
    server2_vars = ["bmi", "waist", "pulse"]
    server3_vars = ["total_chol", "hdl_chol", "triglycerides", "hba1c", "creatinine"]
    outcome = "SBP_avg"
    id_col = "SEQN"

    analytic = df[[id_col, outcome] + server1_vars + server2_vars + server3_vars].copy()
    for c in analytic.select_dtypes(include="number").columns:
        analytic[c] = analytic[c].mask(analytic[c].abs() < 1e-6, 0.0)
    n_analytic = len(analytic)

    missing = analytic.drop(columns=[id_col]).isna().mean().sort_values(ascending=False)
    missing_table = {k: round(float(v), 4) for k, v in missing.items()}

    rng = np.random.RandomState(RNG_SEED)
    ids = analytic[id_col].values.copy()
    rng.shuffle(ids)
    n = len(ids)
    n_train = int(0.6 * n)
    n_val = int(0.2 * n)
    train_ids = set(ids[:n_train])
    val_ids = set(ids[n_train:n_train + n_val])

    def split_col(seqn):
        if seqn in train_ids:
            return "train"
        if seqn in val_ids:
            return "val"
        return "test"

    analytic["split"] = analytic[id_col].apply(split_col)
    analytic.to_csv(OUT / "merged_raw.csv", index=False)

    cont_vars = ["age", "age2", "income_poverty_ratio", "bmi", "waist", "pulse",
                 "total_chol", "hdl_chol", "triglycerides", "hba1c", "creatinine"]
    cat_vars = ["sex", "race_eth", "education", "smoking_status", "alcohol_use"]
    bin_vars = ["bp_med_use", "physically_active"]

    imp = analytic.copy()
    train_mask = imp["split"] == "train"

    for c in cont_vars:
        med = imp.loc[train_mask, c].median()
        imp[c] = imp[c].fillna(med)
    for c in cat_vars:
        mode = imp.loc[train_mask, c].mode(dropna=True)
        m = mode.iloc[0] if len(mode) else "Missing"
        imp[c] = imp[c].fillna(m)
    for c in bin_vars:
        imp[c] = imp[c].fillna(0).astype(int)
    for c in cont_vars:
        mu = imp.loc[train_mask, c].mean()
        sd = imp.loc[train_mask, c].std()
        imp[c] = (imp[c] - mu) / sd

    imp = pd.get_dummies(imp, columns=cat_vars, drop_first=True)

    imputed_counts = {}
    for s in ["train", "val", "test"]:
        part = imp[imp["split"] == s].drop(columns=["split"])
        part.to_csv(OUT / f"{s}_imputed.csv", index=False)
        imputed_counts[s] = len(part)

    summary = {
        "n_merged": n_merged, "n_age_ge_20": n_adult, "n_valid_sbp": n_valid_sbp,
        "n_not_pregnant": n_not_pregnant, "n_analytic": n_analytic,
        "missingness_by_variable": missing_table,
        "server1_interview": server1_vars,
        "server2_examination": server2_vars,
        "server3_laboratory": server3_vars,
        "outcome": outcome,
        "imputed_counts": imputed_counts,
        "rng_seed": RNG_SEED,
    }
    with open(OUT / "dataset_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({k: v for k, v in summary.items() if k != "missingness_by_variable"}, indent=2))


if __name__ == "__main__":
    main()
