# Independent marrow comparison

The primary external comparison uses splenic TRB from intact BALB/c mice in Wu et al. (PRJNA906203, doi:10.1186/s12864-024-10632-4) and BALB/c recipients of C57BL/6 marrow and mature donor T cells in Zheng et al. (PRJNA650133, doi:10.1182/bloodadvances.2019000977). The three recipients were sampled on day nine. Treatment and study coincide. The original internal endpoint includes two recipient arms and the external comparison has one. The supplementary out-of-domain assessment uses the intact and skin-grafted splenic CD4+ groups from Tereshchenko et al. (PRJNA954716).

## Assemble the six public libraries

Use SRA Toolkit 3.4.1 and TRUST4 v1.1.7 with its bundled mouse reference. The deposited SRA spot order is part of the preassembly sampling definition. Set TRUST4 to the directory of the compiled release. The following commands run in Bash with vdb-dump on PATH. The example uses a local Linux network namespace to read each downloaded SRA without a remote lookup.

~~~bash
set -euo pipefail
mkdir -p reads sra reports
for run in SRR22437999 SRR22437998 SRR22437997 SRR12364670 SRR12364659 SRR12364648; do
    archive="$PWD/sra/$run.sra"
    curl -fL "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" -o "$archive"
    spots=$(unshare --user --map-root-user --net vdb-dump "$archive" --info |
        awk '/^SEQ[ ]*:/ {gsub(",","",$3);print $3}')
    unshare --user --map-root-user --net vdb-dump "$archive" -f tab \
        -C 'READ,READ_LEN,(INSDC:quality:text:phred_33)QUALITY' |
        python scripts/sample_marrow_pairs.py "$run" "$spots" reads
    ref="$TRUST4/mouse/mouse_IMGT+C.fa"
    mkdir -p "reports/$run"
    "$TRUST4/run-trust4" -f "$ref" --ref "$ref" --repseq -t 2 -o "$run" \
        -1 "$PWD/reads/${run}_1.fq.gz" -2 "$PWD/reads/${run}_2.fq.gz" \
        --od "$PWD/reports/$run" --clean 1
done
~~~

Each run contributes 250,000 randomly sampled read pairs before assembly and 15,000 counted functional fragments after assembly. External abundance is in fragments. Internal abundance is in UMIs. See qc.csv for usable counts by mouse.

## Score the comparisons

Use the matched splenic intact-minus-g5 reference file supplied with the study workflow under institutional data-access conditions. Its columns are cdr3_aa, v_gene and prevalence. The archived compressed reference has SHA-256 `994d2cef01dcd5fedcdeb5407b13f5f827e431984c2e2e14fb106881af7788c4`. Each unique aaV has the proportion of internal intact mice carrying it. Do not substitute the combined-panel reference.

~~~bash
python scripts/evaluate_marrow_transfer.py --reports reports \
    --reference PRJNA650133_TRB_internal_spleen_reference.csv.gz \
    --inputs publication/marrow --output rebuilt
python scripts/plot_marrow_shortlist.py rebuilt/shortlist_comparison.csv figure13.png
python scripts/plot_eq7_manuscript.py --selection path/to/selection_results \
    --internal path/to/internal_results --external rebuilt --output figures/manuscript
~~~

The seven internal selection rules each allocate four positions, with fractional weights for ties. For selection, the mouse-level denominator includes only genes present in that mouse. The prediction endpoint assigns zero joint index to a missing gene. The internal matched cutoffs are applied inclusively to both panels; only the four internally designated genes enter external MAE. The reference prevalence weights and the four predictions per model were fixed internally. No external group label, predictor or outcome was used to fit a coefficient. The prediction files evaluate the transfer of fixed internal forecasts.

The three combined forecasts are drawn from the archived combined-panel ridge fits applied to internal splenic predictors. Single-predictor regressions use the same 75 internal triplets and targets, weighted equally per triplet. Matched edgeR inputs use the original internal mouse counts. For both penalties, frozen_predictions.csv stores the predictions and constant baseline. combined_fits.csv stores the three combined fits with their original-scale intercepts and slopes and the corresponding training scales. comparator_fits.csv stores standardized single-predictor coefficients, feature means and standard deviations. Table entries in external_error_summary.csv are unweighted MAEs over the four genes. leave_one_mouse_out.csv repeats evaluation after omitting one external animal, keeping predictions fixed. All estimates are descriptive.
