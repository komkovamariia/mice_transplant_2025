#!/usr/bin/env python3
"""Choose representative structural draws and quantify the effect of subtracting g3."""

import argparse
import json
from fractions import Fraction
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.article_figures import (
    plot_dumbbell, plot_group_overlap, plot_localization, plot_retention, plot_subsets,
)
from src.eq7_weighted import pool_mice
from src.eq7_continuous import JointRecoveryPanel
from src.figures import CORAL, PURPLE, apply_article_style
from src.spike_in import SUBTRACTION_GROUPS, aa_v_key, load_snapshot_tables
from src.structural_sampling import downsample_group_tables
from src.structural_v import structural_remainder, subset_v_tables, v_plot_profile
from src.v_thresholds import fit_plot_thresholds


DEPTH = 15000
SEEDS = range(1201, 1301)
CHAINS = ("TRA", "TRB")
GROUPS = ("g1", *SUBTRACTION_GROUPS)


def profile_and_cutoffs(tables):
    profile = v_plot_profile(tables)
    share = profile["frequency_in_full_g1_pct"]
    retention = profile["retained_cdr3_share_pct"]
    cutoffs = fit_plot_thresholds(share, retention)
    return profile, cutoffs


def representative_draw(tables):
    draws = {}
    for seed in SEEDS:
        sampled, _ = downsample_group_tables(tables, depth=DEPTH, seed=seed)
        profile, cutoffs = profile_and_cutoffs(sampled)
        if cutoffs is None:
            continue
        selected = cutoffs.includes(
            profile["frequency_in_full_g1_pct"], profile["retained_cdr3_share_pct"],
        )
        draws[seed] = set(profile.loc[selected, "v"])
    if not draws:
        raise ValueError("No rarefaction yielded estimable cutoffs.")
    records = []
    for seed, genes in draws.items():
        distances = [
            Fraction(len(genes ^ other), len(genes | other) or 1)
            for other_seed, other in draws.items() if seed != other_seed
        ]
        records.append({
            "seed": seed,
            "n_selected": len(genes),
            "mean_jaccard_distance": sum(distances) / max(1, len(distances)),
            "shortlist": ";".join(sorted(genes)),
        })
    summary = pd.DataFrame(records).sort_values(["mean_jaccard_distance", "seed"])
    chosen_seed = int(summary.iloc[0]["seed"])
    summary["mean_jaccard_distance"] = summary["mean_jaccard_distance"].astype(float)
    return chosen_seed, summary


def save(fig, path):
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def render_profiles(sampled, metadata, chain, output):
    profile, cutoffs = profile_and_cutoffs(sampled)
    retention, genes = plot_retention(profile, chain, "combined", thresholds=cutoffs)
    save(retention, output / f"{chain}_retention")
    save(plot_localization(profile, genes, chain, thresholds=cutoffs),
         output / f"{chain}_localization")
    save(plot_dumbbell(profile, chain, thresholds=cutoffs), output / f"{chain}_representation")
    save(plot_group_overlap(sampled, chain), output / f"{chain}_overlap")
    profiles, cutoffs_by_subset = {}, {}
    for subset, label in (("cd4", "CD4+"), ("cd8", "CD8+")):
        samples = metadata.loc[metadata["_cell_subset"].eq(subset), "sample_id"]
        profiles[label], cutoffs_by_subset[label] = profile_and_cutoffs(
            subset_v_tables(sampled, samples),
        )
        if cutoffs_by_subset[label] is None:
            raise ValueError(f"{chain} {subset} has no estimable cutoffs at this seed.")
    save(plot_subsets(profiles, chain, thresholds_by_subset=cutoffs_by_subset),
         output / f"{chain}_subsets")
    profile.assign(initial_cutoff_pct=cutoffs.initial_share_pct,
                   retention_cutoff_pct=cutoffs.retention_pct).to_csv(
        output / f"{chain}_profile.csv", index=False,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--v-annotation", required=True, help="Exact training V annotation release.")
    args = parser.parse_args()
    metadata = pd.read_csv(args.cache / "mouse_metadata.csv", dtype=str)
    args.output.mkdir(parents=True, exist_ok=True)
    apply_article_style()
    selected, overlap, g3_status = {}, [], {}
    for chain in CHAINS:
        raw = load_snapshot_tables(args.cache / "raw", chain, metadata)
        groups = {group: raw[group] for group in GROUPS}
        seed, summary = representative_draw(groups)
        selected[chain] = seed
        summary.to_csv(args.output / f"{chain}_representative_draws.csv", index=False)
        sampled, _ = downsample_group_tables(groups, depth=DEPTH, seed=seed)
        render_profiles(sampled, metadata, chain, args.output)
        training, _ = downsample_group_tables(groups, depth=DEPTH, seed=1031)
        _, thresholds = profile_and_cutoffs(training)
        if thresholds is None:
            raise ValueError(f"{chain} training panel has no estimable cutoffs.")
        panel = JointRecoveryPanel(pool_mice(training, metadata))
        reference = [
            (*aa_v_key(key), weight)
            for key, weight in zip(panel.keys, panel.reference()) if weight > 0
        ]
        pd.DataFrame(reference, columns=["cdr3_aa", "v_gene", "prevalence"]).to_csv(
            args.output / f"{chain}_recovery_reference.csv.gz", index=False,
        )
        pd.DataFrame(sorted(structural_remainder(training)), columns=["cdr3_aa", "v_gene"]).to_csv(
            args.output / f"{chain}_selection_reference.csv.gz", index=False,
        )
        contract = {
            "chain": chain, "v_annotation": args.v_annotation, "panel": "all_combined",
            "abundance_unit": "UMI", "depth": DEPTH, "feature_schema": "eq7_joint_log2or_0.5",
            "calibration_seed": 1031,
            "initial_share_cutoff_pct": thresholds.initial_share_pct,
            "retention_cutoff_pct": thresholds.retention_pct,
        }
        (args.output / f"{chain}_training_contract.json").write_text(json.dumps(contract, indent=2) + "\n")
        g3_status[chain] = "g3 snapshot missing or no library reaches depth"
        if "g3" in raw and raw["g3"].sum(axis=0).ge(DEPTH).any():
            g3_status[chain] = "evaluated"
            g3, audit = downsample_group_tables({"g3": raw["g3"]}, depth=DEPTH, seed=seed)
            audit.to_csv(args.output / f"{chain}_g3_depth.csv", index=False)
            remaining = structural_remainder(sampled)
            shared = len(remaining.intersection(g3["g3"].index))
            overlap.append({
                "chain": chain, "seed": seed, "g1_union": len(sampled["g1"]),
                "residual": len(remaining), "residual_observed_in_g3": shared,
                "residual_undetected_in_g3": len(remaining) - shared,
            })
    (args.output / "representative_seeds.json").write_text(json.dumps(selected, indent=2) + "\n")
    (args.output / "g3_status.json").write_text(json.dumps(g3_status, indent=2) + "\n")
    if overlap:
        frame = pd.DataFrame(overlap).set_index("chain")
        columns = ["residual_undetected_in_g3", "residual_observed_in_g3"]
        ax = frame[columns].plot.barh(stacked=True, color=[PURPLE, CORAL], figsize=(6.1, 2.4))
        ax.legend(["Undetected in g3", "Also detected in g3"], frameon=True, edgecolor="black")
        ax.set(xlabel="Distinct residual aaV", ylabel="")
        save(ax.figure, args.output / "g3_residual_overlap")
        frame.to_csv(args.output / "g3_residual_overlap.csv")


if __name__ == "__main__":
    main()
