# Replicate the structural profile or apply the frozen joint-recovery fit

Run these commands from the repository root in the project environment. The
descriptive structural profile and the nested regression benchmark use separate
draws. The benchmark retains its original calibration inputs at seed 1031.

```sh
python scripts/run_structural_diagnostics.py --cache /path/to/benchmark/_inputs \
  --v-annotation repseqio.v5.1 --output results/structural_diagnostics
python scripts/plot_eq7_design.py --output /path/to/schemes
```

The cache needs the mouse metadata and raw count snapshots with original library
eligibility. Each chain chooses the draw with minimum mean Jaccard distance
across seeds 1201–1300. Exact ties favour the lower seed. The g3 diagnostic
partitions the original residual by the presence of exact aaV in g3. It runs
only for a chain with an eligible g3 library in the raw snapshots. The cutoffs
and reference tables for prospective validation use the separate 1031 draw.
Keep the aaV reference tables with the internal results and share them only as
permitted by the study data access rules.

## Score a new cohort

Use a cohort processed with the same mouse V annotation, 15,000-UMI
rarefaction and combined tissue and cell-subset definitions as training. Groups
must map to intact recipient strain (g1), intact donor strain (g2), syngeneic
donor strain (g4), allogeneic marrow (g5) and allogeneic marrow plus thymus
(g6). Use the same strain direction. The cohort JSON copies the training
contract fields `chain`, `v_annotation`, `panel`, `abundance_unit`, `depth`
and `feature_schema` and supplies `mouse_counts` for the actual cohort.

Prepare one row per V gene with `v_gene`, `initial_share_pct`, `retention_pct`
and `log1p_n_g1_exclusive_aav`. Derive the structural features by subtracting
g2, g4, g5 and g6 from g1 after library rarefaction. Compute the abundance
features on separate raw counts, summing libraries of the same mouse. All
effects orient g1 against pooled g5 and g6. Use mouse-level edgeR and pooled
Fisher statistics with Benjamini–Hochberg correction, using the log2 odds ratio
with the 0.5 cell correction. Supply the two columns for the selected model:

| Model | edgeR feature | Fisher feature |
|---|---|---|
| binary_evidence_ridge | edgeR_g1_enriched | fisher_g1_enriched |
| continuous_evidence_ridge | edgeR_v_effect | fisher_v_effect |
| aav_positive_fraction_ridge | edgeR_positive_fraction | Fisher_positive_fraction |

Binary indicators use the sign of the mean effect among aaV with FDR below
0.05, with zero when the mean is nonpositive or no aaV passes. Continuous
features are signed V-level effects times one minus V-level FDR. Fractions use
positive aaV with FDR below 0.05 divided by the number tested by that method.
Zero tested aaV gives a zero fraction.

```sh
python scripts/apply_frozen_recovery.py --features cohort_features.csv \
  --coefficients frozen_coefficients.csv --training-contract TRA_training_contract.json \
  --cohort-contract cohort.json --model aav_positive_fraction_ridge \
  --output results/cohort_predictions.csv
```

Generate coefficients using the current joint-recovery training scripts. Older
files lack `training_mean` and `training_sd` and need re-export. The scorer
uses the stored slopes and intercept in original predictor units, so it
preserves the fitted transformation without estimating new means or SDs.
The output contains the predicted g1-minus-average-recipient joint contrast
for each V segment passing the frozen cutoffs. The checker validates the
declared cohort and feature schema. Feature construction and provenance
remain part of preparing the input table.

The historical skin-graft analysis compared fixed predictions from matched
internal spleen predictors with external observations. The new scoring command
uses predictors supplied by the new cohort. Neither study with read fragment
counts supplies a matched five-group UMI panel. Use a separate cohort with
compatible inputs to evaluate transport of these fits. For validation, estimate
observed joint recovery against the recorded aaV and prevalence reference
separately from predictor construction.
