#!/usr/bin/env python3
"""Apply a frozen joint-recovery ridge to a new cohort's V-segment predictors."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


TERMS = {
    "binary_evidence_ridge": ("edgeR_g1_enriched", "fisher_g1_enriched"),
    "continuous_evidence_ridge": ("edgeR_v_effect", "fisher_v_effect"),
    "aav_positive_fraction_ridge": ("edgeR_positive_fraction", "Fisher_positive_fraction"),
}
STRUCTURE = "log1p_n_g1_exclusive_aav"
GROUPS = {"g1", "g2", "g4", "g5", "g6"}
CONTRACT_FIELDS = (
    "chain", "v_annotation", "panel", "abundance_unit", "depth", "feature_schema",
)


def score(features, frozen, training, cohort, model, penalty):
    if any(not training.get(field) or training[field] != cohort.get(field)
           for field in CONTRACT_FIELDS):
        raise ValueError("The training and cohort contracts disagree on the chain, annotation or preprocessing.")
    if training["panel"] != "all_combined" or training["abundance_unit"] != "UMI":
        raise ValueError("These fits require the combined tissue and cell-subset panel with UMI counts.")
    if training["depth"] != 15000 or training["feature_schema"] != "eq7_joint_log2or_0.5":
        raise ValueError("Use the recorded 15,000-UMI joint-recovery feature definitions.")
    groups = cohort["mouse_counts"]
    if set(groups) != GROUPS or any(type(n) is not int or n < 2 for n in groups.values()):
        raise ValueError("Supply the five combined-panel groups and at least two mice per group.")
    chain = training["chain"]
    patterns = {
        "TRA": r"(?:TRA|TRD)V\d+[DN]?(?:-\d+)?(?:[/\-]DV\d+(?:-\d+)?)?",
        "TRB": r"TRBV\d+(?:-\d+)?",
    }
    if chain not in patterns or features["v_gene"].duplicated().any() or not all(
        re.fullmatch(patterns[chain], str(gene)) for gene in features["v_gene"]
    ):
        raise ValueError("Use unique, gene-level V names consistent with the selected chain.")

    terms = [*TERMS[model], STRUCTURE]
    rows = frozen.loc[
        frozen["chain"].eq(chain) & frozen["model"].eq(model) & frozen["penalty"].eq(penalty)
    ].set_index("term")
    if not rows.index.is_unique or set(rows.index) != set(terms):
        raise ValueError("The selected model and penalty lack a complete set of frozen coefficients.")
    rows = rows.loc[terms]
    fit_columns = ["weight", "ridge_intercept", "training_mean", "training_sd", "constant_baseline"]
    if not np.isfinite(rows[fit_columns].to_numpy(dtype=float)).all():
        raise ValueError("Frozen fit contains missing or nonfinite parameters.")
    if (rows["ridge_intercept"].nunique() != 1 or rows["constant_baseline"].nunique() != 1
            or rows["training_sd"].lt(0).any()):
        raise ValueError("Inconsistent frozen intercept, baseline or training scales.")
    coordinates = ["initial_share_pct", "retention_pct"]
    thresholds = np.array([training["initial_share_cutoff_pct"], training["retention_cutoff_pct"]])
    if not (np.isfinite(thresholds).all() and (thresholds > 0).all() and (thresholds <= 100).all()):
        raise ValueError("Frozen thresholds must be percentages between zero and 100.")
    x = features[terms].to_numpy(dtype=float)
    xy = features[coordinates].to_numpy(dtype=float)
    if not np.isfinite(x).all() or not np.isfinite(xy).all() or ((xy < 0) | (xy > 100)).any():
        raise ValueError("Every V segment needs finite predictors and valid percentage coordinates.")
    if (x[:, -1] < 0).any():
        raise ValueError("Log residual counts must be nonnegative.")
    if model == "binary_evidence_ridge" and not np.isin(x[:, :2], (0, 1)).all():
        raise ValueError("The two binary predictors must be 0 or 1.")
    if model == "aav_positive_fraction_ridge" and ((x[:, :2] < 0) | (x[:, :2] > 1)).any():
        raise ValueError("Positive-aaV fractions must lie between 0 and 1.")
    included = (xy >= thresholds).all(axis=1)
    output = features.loc[included, ["v_gene", *coordinates, *terms]].copy()
    output.insert(0, "chain", chain)
    output["model"] = model
    output["penalty"] = penalty
    output["predicted_joint_recovery_contrast"] = (
        rows["ridge_intercept"].iloc[0] + x[included] @ rows["weight"].to_numpy()
    )
    output["constant_baseline"] = rows["constant_baseline"].iloc[0]
    return output.sort_values("predicted_joint_recovery_contrast", ascending=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--features", type=Path, required=True)
    parser.add_argument("--coefficients", type=Path, required=True)
    parser.add_argument("--training-contract", type=Path, required=True)
    parser.add_argument("--cohort-contract", type=Path, required=True)
    parser.add_argument("--model", choices=TERMS, required=True)
    parser.add_argument("--penalty", choices=(1., 10.), default=1., type=float)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = score(
        pd.read_csv(args.features), pd.read_csv(args.coefficients),
        json.loads(args.training_contract.read_text()),
        json.loads(args.cohort_contract.read_text()),
        args.model, args.penalty,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()
