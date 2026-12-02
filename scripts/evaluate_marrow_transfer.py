"""Score six public splenic TRB libraries against the fixed internal reference."""
import argparse
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.structural_sampling import _stable_sample_seed

GROUPS = {"intact": ("SRR22437999", "SRR22437998", "SRR22437997"),
          "marrow": ("SRR12364670", "SRR12364659", "SRR12364648")}
DEPTH = 15_000
SHARE = 1.3828270804861202
RETENTION = 90.44061302681992


def trbv(call):
    genes = {hit.split("*")[0].strip() for hit in re.split(r"[,|;]", call)}
    if len(genes) == 1:
        gene = genes.pop()
        if re.fullmatch(r"TRBV\d+(?:-\d+)?", gene):
            return gene
    return ""


def rarefy(report, run):
    table = pd.read_csv(report, sep="\t", keep_default_na=False)
    table["v_gene"] = table.V.map(trbv)
    valid = (table.v_gene.ne("") & table.CDR3aa.str.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+")
             & table.J.str.startswith("TRBJ"))
    counts = table[valid].groupby(["CDR3aa", "v_gene"], sort=True)["#count"].sum()
    if counts.sum() < DEPTH or (counts <= 0).any() or (counts != counts.astype(int)).any():
        raise ValueError(f"{run}: insufficient functional fragments or invalid counts")
    rng = np.random.default_rng(_stable_sample_seed(1031, run))
    draw = pd.Series(rng.multivariate_hypergeometric(counts.astype(int), DEPTH), index=counts.index)
    return draw[draw > 0], int(counts.sum())


def compare(mice, predictions):
    means = mice.groupby(["v_gene", "group"]).joint.mean().unstack()
    target = (means.intact - means.marrow).rename("observed")
    tab = predictions.merge(target, on="v_gene", validate="many_to_one")
    tab["abs_error"] = (tab.prediction - tab.observed).abs()
    tab["constant_abs_error"] = (tab.constant_baseline - tab.observed).abs()
    err = tab.groupby(["model", "penalty"], as_index=False).agg(
        mae=("abs_error", "mean"), constant_mae=("constant_abs_error", "mean"))
    return tab, err


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["reports", "reference", "inputs", "output"]:
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    ref = pd.read_csv(args.reference).set_index(["cdr3_aa", "v_gene"]).prevalence
    if not ref.index.is_unique or not ref.between(0, 1, inclusive="right").all():
        raise ValueError("Invalid intact-reference prevalence")
    internal = pd.read_csv(args.inputs/"internal_coordinates.csv").set_index("v_gene")
    candidates = internal.index[(internal.share >= SHARE) & (internal.retention >= RETENTION)]
    pred = pd.read_csv(args.inputs/"frozen_predictions.csv")
    if len(pred.groupby(["model", "penalty"])) != 12:
        raise ValueError("Expected six regressions at each of two penalties")
    for _, fit in pred.groupby(["model", "penalty"]):
        if set(fit.v_gene) != set(candidates) or len(fit) != len(candidates):
            raise ValueError("Predictions and prespecified genes differ")
    pools = {group: set() for group in GROUPS}
    qc, outcomes = [], []
    for group, runs in GROUPS.items():
        for run in runs:
            counts, total = rarefy(args.reports/run/f"{run}_report.tsv", run)
            pools[group].update(counts.index)
            prevalence = ref.reindex(counts.index).fillna(0)
            breadth = prevalence.gt(0).groupby(level="v_gene").mean()
            burden = (counts * prevalence).groupby(level="v_gene").sum() * (1e6 / DEPTH)
            obs = pd.DataFrame({"n_unique": counts.groupby(level="v_gene").size(), "breadth": breadth,
                                "burden": burden, "joint": np.sqrt(breadth * burden)}).reindex(internal.index)
            zero_if_absent = ["n_unique", "burden", "joint"]
            obs[zero_if_absent] = obs[zero_if_absent].fillna(0)
            outcomes.append(obs.assign(run=run, group=group).reset_index())
            qc.append((run, group, total, len(counts)))
    mice = pd.concat(outcomes, ignore_index=True)
    pd.DataFrame(qc, columns=["run","group","functional_fragments","rarefied_distinct_aaV"]).to_csv(args.output/"qc.csv",index=False)
    mice.to_csv(args.output/"mouse_indices.csv",index=False)
    rule_weights = pd.read_csv(args.inputs/"selection_weights.csv").set_index("v_gene")
    if set(rule_weights.index) != set(internal.index) or not np.allclose(rule_weights.sum(), len(candidates)):
        raise ValueError("Unequal shortlist sizes or incompatible gene names")
    selection = []
    for (run, group), frame in mice.groupby(["run", "group"]):
        breadth = frame.set_index("v_gene").breadth.dropna()
        weights = rule_weights.loc[breadth.index]
        recovery = weights.mul(breadth, axis=0).sum() / weights.sum().replace(0, np.nan)
        selection.append(recovery.rename_axis("rule").reset_index(name="recovery").assign(run=run, group=group))
    selection = pd.concat(selection, ignore_index=True)
    by_group = selection.groupby(["rule", "group"]).recovery.mean().unstack()
    by_group["contrast_pp"] = 100 * (by_group.intact - by_group.marrow)
    by_group.to_csv(args.output/"selection_contrasts.csv")
    selection.to_csv(args.output/"mouse_selection.csv",index=False)
    tab, err = compare(mice, pred)
    tab.to_csv(args.output/"predicted_observed.csv", index=False)
    err.to_csv(args.output/"external_error_summary.csv", index=False)
    omissions = []
    for run in mice.run.unique():
        _, losses = compare(mice[mice.run != run], pred)
        omissions.append(losses.assign(omitted_run=run))
    pd.concat(omissions).to_csv(args.output/"leave_one_mouse_out.csv", index=False)
    full = pd.Series([v for _, v in pools["intact"]]).value_counts()
    retained = pd.Series([v for _, v in pools["intact"] - pools["marrow"]]).value_counts().reindex(full.index, fill_value=0)
    external = pd.DataFrame({"share": 100 * full / full.sum(), "retention": 100 * retained / full})
    joined = internal[["share", "retention"]].join(external, how="outer", lsuffix="_internal", rsuffix="_external")
    for cohort in ["internal","external"]:
        joined["selected_"+cohort] = ((joined["share_"+cohort] >= SHARE) &
                                     (joined["retention_"+cohort] >= RETENTION))
    joined.to_csv(args.output/"shortlist_comparison.csv",index_label="v_gene")


if __name__ == "__main__":
    main()
