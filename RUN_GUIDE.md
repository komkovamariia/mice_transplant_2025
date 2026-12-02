# Running the analysis

## Update an HPC checkout

```bash
cd ~/mice_transplant_env_test
git status --short
git switch main
git pull --ff-only origin main
conda env update -n mice-transplant-2025 -f environment.yml --prune
conda activate mice-transplant-2025
python scripts/validate_repository.py
```

Commit or move local source changes before switching branches. Generated outputs are ignored by Git, so old untracked files can remain after a pull.

## Approach 1

Run all nine strata:

```bash
python scripts/run_analysis.py --approach 1
```

Run selected strata:

```bash
python scripts/run_analysis.py --approach 1 --strata all_combined

python scripts/run_analysis.py --approach 1 \
  --strata all_combined,cd4_combined,cd8_combined
```

Standard runs use dynamic V-segment cutoffs and write them to
`results/01_set_count/<stratum>/v_thresholds.csv`. Use
`--v-thresholds fixed` to reproduce the historic 0.6% and 70% graphical cutoffs.

### Redraw article figures from a completed run

The adaptive figure directory initially has five per-chain figures after
`thresholds`. The ridge diagnostic figures are written during `weights`.
The two recovery histograms and per-segment boxplot are generated in
`stability` and stored in the chain's `surplus` directory.

```bash
python scripts/run_v_updates.py redraw --components structural stability
python scripts/run_v_updates.py redraw --components eq7
```

The redraws use saved count snapshots, structural and stability tables,
and the completed Equation 7 CSVs. The files are written as print-resolution PNG to `figures/01_set_count_mdpi/all_combined/`. The redraw stage leaves
analysis tables untouched. Omit `--components` for all three families.
Use `--figure-output PATH` for a different destination. The new text
sizes are calibrated to a manuscript figure width of approximately
180 mm.

If adaptive stability tables have never been computed, run:

```bash
python scripts/run_v_updates.py stability --figure-output figures/01_set_count_mdpi/all_combined
```

This computes structural draws from the saved snapshots and updates the
stability CSV files. It does not rerun differential-abundance tests or
regression. If Equation 7 is still running, redraw its figures after
`calibration_summary.csv` becomes available in the `eq7_weights` directory.

### Joint recovery and external assessment

The [ridge benchmark](docs/eq7_aav_fraction.md) uses fixed penalties and the joint recovery target. The [marrow comparison](docs/external_marrow.md) describes the six public runs and the matched internal inputs for Figures 12c,d and 13.

## Input paths

Default Approach 1 inputs:

```text
/projects/mice_transplant_2025/metadata_mice_transplant.csv
/projects/mice_transplant_2025/test_run/clonosets_mice_transplant_2025_df.csv
```

Override them on the command line:

```bash
python scripts/run_analysis.py --approach 1 --strata all_combined \
  --metadata-csv /projects/mice_transplant_2025/metadata_mice_transplant.csv \
  --clonoset-index /projects/mice_transplant_2025/test_run/clonosets_mice_transplant_2025_df.csv \
  --working-dir /projects/mice_transplant_2025/test_run
```

The metadata table must contain `chain`, `sample_no`, `sample_id`, `group_no`, `mouse_no`, `source` and `subtype`. The clonoset index must contain `sample_id`, `filename` and `chain`. Approach 1 reads the MiXCR exports referenced by the index and does not require the derived Parquet table.

See [config/example.env](config/example.env) for environment-variable overrides and [docs/notebook_input_provenance.md](docs/notebook_input_provenance.md) for the input map.

## Logs, resume and output checks

Follow a running notebook with:

```bash
tail -f logs/00_all_combined.log
tail -f logs/01_cd4_thymus.log
```

To rerun after interruption:

```bash
python scripts/run_analysis.py --approach 1 --strata all_combined --resume
```

Resume starts a new kernel and replays cells from the beginning. Existing checkpoint outputs are kept for inspection, but Python and R objects are rebuilt.

A successful Approach 1 stratum contains at least:

```text
results/01_set_count/<stratum>/run_summary.json
results/01_set_count/<stratum>/trav_ranking.csv
results/01_set_count/<stratum>/distinctive_trav.csv
results/01_set_count/<stratum>/tra_v_retention.csv
results/01_set_count/<stratum>/figure_manifest.csv
```

The representative-seed strata also write:

```text
representative_downsampling_seed.json
tra_rarefaction_seed_summary.csv
tra_rarefaction_v_profiles.csv
trb_rarefaction_v_profiles.csv
{tra,trb}_adaptive_only_g1_by_seed.csv
{tra,trb}_adaptive_only_g1_summary.csv
{tra,trb}_rarefaction_adaptive_stability.csv
{tra,trb}_balanced_mouse_adaptive_stability.csv
```

`run_summary.json` should contain:

```text
edgeR quasi-likelihood model fitted successfully.
```

Figures are stored under `figures/01_set_count/<stratum>/TRA/` and `TRB/`. The main V-segment files include:

```text
TRA_g1_v_segment_representation.png
TRA_g1_v_segment_retention.png
TRA_g1_v_segment_localization.png
TRB_g1_v_segment_representation.png
TRB_g1_v_segment_retention.png
TRB_g1_v_segment_localization.png
```

For the representative-seed strata, the stability outputs also include `TRA_g1_rarefaction_stability.png`, `TRB_g1_rarefaction_stability.png`, `TRA_g1_balanced_mouse_stability.png`, `TRB_g1_balanced_mouse_stability.png` and `{TRA,TRB}_g1_adaptive_only_g1_stability.png`.

A complete nine-stratum run writes `results/01_set_count/all_strata_distinctive_trav_summary.csv` and refreshes `figures/01_set_count.zip`.

## Spike-in experiment

Sequential run:

```bash
python scripts/run_analysis.py --mode spike-in --spike-run-id sensitivity_01
```

The sequential default uses fractions `0.0001,0.001,0.01`, corresponding to 0.01%, 0.1% and 1% of the original g1 TRA UMI library.

Custom grid:

```bash
python scripts/run_analysis.py --mode spike-in \
  --spike-run-id sensitivity_expanded \
  --spike-clones 10 \
  --spike-fractions 0.00001,0.0001,0.001,0.01,0.1 \
  --spike-seed 1031
```

Use the manuscript dose grid to generate the four-panel sensitivity figure for both chains:

```bash
python scripts/run_analysis.py --mode spike-in --strata all_combined \
  --spike-run-id article_tra --spike-chain TRA --spike-v-gene TRAV8N-2 --spike-fractions article
python scripts/run_analysis.py --mode spike-in --strata all_combined \
  --spike-run-id article_trb --spike-chain TRB --spike-fractions article
```

An exact V segment requested with `--spike-v-gene` must satisfy the baseline eligibility rules. With no explicit gene, selection uses the baseline and seed. Slurm preparation accepts `--chain TRB` and `--fractions article`. Use a fresh run ID for each experiment. See [figures/README.md](figures/README.md) for the figure filenames and `surplus` layout.

Results are written under `results/01_spike_in/<run_id>/`; executed notebooks and logs use `audit_runs/spike_in/<run_id>/` and `logs/spike_in/<run_id>/`. The protocol and output definitions are in [docs/spike_in.md](docs/spike_in.md).

## Aldan-3 spike-in jobs

For the bounded 24-CPU Slurm setup, use [docs/aldan3_parallel.md](docs/aldan3_parallel.md). Preparation writes the plan and shell scripts only. Submission is a separate command.

```bash
python scripts/slurm_spike.py diagnose

python scripts/slurm_spike.py prepare \
  --run-id combined_24cpu_01 \
  --cpu-budget 24 \
  --baseline-cpus 24 \
  --cpus 8 \
  --max-parallel 3 \
  --mem 64G \
  --partition short \
  --time 02:00:00
```

Use the Aldan-3 guide before submitting the baseline or dose array.

## Direct notebook execution

`venn_original.ipynb` defaults to `all_combined`. A compartment can also be executed directly with nbconvert:

```bash
mkdir -p audit_runs
MICE_TCR_STRATUM=cd4_thymus jupyter nbconvert \
  --to notebook --execute venn_original.ipynb \
  --ExecutePreprocessor.timeout=-1 \
  --output-dir audit_runs \
  --output 01_cd4_thymus.executed.ipynb
```

The runner is preferred for normal analysis because it also handles logs, checkpoints, output verification and figure archives.

## Approaches 2 to 4

```bash
python scripts/run_analysis.py --approach 2 --data-dir /absolute/path/to/derived_data
python scripts/run_analysis.py --approach 3 --data-dir /absolute/path/to/derived_data
python scripts/run_analysis.py --approach 4
python scripts/run_analysis.py --approach all --data-dir /absolute/path/to/derived_data
```

Approaches 2 and 3 use `clean_clonotypes_aaV.parquet`. Approach 4 reads their standardized ranking tables together with Approach 1 outputs.

CPU allocation outside the spike-in scheduler is described in [docs/parallel_execution.md](docs/parallel_execution.md).

## Validation

```bash
python scripts/validate_repository.py
python -m compileall -q src scripts
python -m pytest -q
```

### Repertoire QC and depth figures

The exploratory `presenting_repseq.ipynb` includes clonoset summaries and the
early F2/MDS depth checks. The paper's depth checks use
[`src/repertoire_depth.py`](src/repertoire_depth.py) from the standard analysis.
The redraw stage reads the saved depth and MDS tables. Library summaries and
exploratory CDR3 and diversity analyses do not need to run to redraw the paper.

For the manuscript anchor, verify the cached seeds and depth before drawing:

```bash
python scripts/run_v_updates.py redraw --expect-run 1249 1031 15000
```

The values refer to the structural snapshot, calibration rarefaction and
target depth, in that order. Redraw leaves the existing cache and coefficients
in place and writes print-resolution PNGs. Older PDFs are not overwritten.
