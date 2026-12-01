# small CRISPR Analysis via Locally calIBrated Reference (sCALIBR)

This pipeline is designed to find significant gRNA enrichment/depletion accounting for both FDR and FNR rates. This is achieved by calculating the likelihood of the observed gRNA fold change for each gene differing from the distribution of the set of true neutral control gRNAs in the screen.

## System Requirements

### Operating Systems
This package has been tested on:
- macOS: Tahoe (26.5.1)
- Linux: Ubuntu 22.04 LTS
- Windows: 11

### Software Dependencies
- Python 3.13.5

See required packages and versions in requirement.txt

### Hardware Requirements
Runs on a standard computer with enough RAM for in-memory operations (e.g., 8 GB). <br />
No non-standard hardware required.

## Installation

Clone the repository:
```
git clone https://github.com/PHJonesGroup/sCALIBR.git
cd sCALIBR/
```

Create and activate a virtual environment:
```
python -m venv myvenv
source myvenv/bin/activate      # On Windows: myvenv\Scripts\activate
```

Install dependencies:
```
pip install -r requirements.txt
```

**Typical install time:** ~10 minutes on a standard desktop with a normal internet connection.

## Running the python script
To run on your own data:

1. Copy the example config: `cp config.yaml my_config.yaml`
2. Edit the parameters (see the table below).
3. Run: `python3 scalibr.py --config my_config.yaml`

### Configuration parameters

| Parameter         | Description                                               | Example                               |
|-------------------|-----------------------------------------------------------|---------------------------------------|
| `input_counts`    | Path to the counts CSV                                    | `demo_data/WT_....csv`                |
| `output_dir`      | Directory where results are written                       | `output`                              |
| `target_type`     | Choice of target genes                                    | `GOI`                                 |
| `control_type`    | Control gene type(s) ; a list (e.g. `['Neutral expressed gene', 'Zero-expressed gene']`) pools them into one control set | `Zero-expressed genes`|
| `contrasts`       | List of contrasts to run; each has a `name`, and `baseline`/`treatment` with lists of replicates (if present) | see below          |
| `step`            | Bin sizes for histograms                                  | `0.05`                                |
| `thr_lfchz`       | LFC threshold for volcano plot                            | `2`                                 |
| `significance_threshold` | Hit threshold on the BH-adjusted q-value, for gRNAs and genes (both FDR-controlled) | `0.05` |
| `positive_control_type` | Optional. Positive-control gene type (e.g. essential genes), used only for replicate QC (SSMD/AUROC vs controls) | `Essential gene` |
| `min_baseline_count` | Optional. Per contrast, drop gRNAs (all gene types) with fewer than this many normalised reads in any of its baseline samples; their LFCs are mostly counting noise. Omit or `0` = no filter | `30` |

#### Contrasts

`contrasts` defines one or more comparisons to run. Each contrast is run as an
independent analysis on its own samples only: sample QC, normalisation (to the mean
library size of the contrast's samples), PCA, heatmap, scoring and plots, with results
written to a subfolder named after its `name`. Samples outside the contrast never
affect it, so to exclude a failed replicate just leave it out of the contrast.

Each contrast has three fields:

- **`name`** — a label for the contrast, used for output filenames and subfolders.
- **`baseline`** — list of samples treated as the reference, paired in order with
  `treatment`; or a single sample (e.g. one T0 or plasmid) shared by every treatment replicate.
- **`treatment`** — list of samples treated as the treatment.

Example:

```yaml
contrasts:
  - name: T1_vs_T0             # two replicates contrast
    baseline:  [T0_F, T0_M]
    treatment: [T1_F, T1_M]
  - name: T1_vs_T0_F_only      # one replicate contrast
    baseline:  [T0_F]
    treatment: [T1_F]
  - name: T18_vs_T0            # one T0 shared by three replicates
    baseline:  [T0]
    treatment: [T18_A, T18_B, T18_C]
```

### Format of count file

For the pipeline to run correctly, the input count file must follow this exact column order and naming convention:

| sgRNA_name     | gene         | gene_type        | `<baseline_name>_<replicateN>`  | `<cond_name>_<replicateN>`      |
|----------------|--------------|------------------|---------------------------------|---------------------------------|
| X_sgRNA1       | X            | GOI              |                                 |                                 |
| X_sgRNA2       | X            | GOI              |                                 |                                 |
| X_sgRNA3       | X            | GOI              |                                 |                                 |
| X_sgRNA4       | X            | GOI              |                                 |                                 |
| Y_sgRNA1       | Y            | Non-targetting   |                                 |                                 |
| Y_sgRNA2       | Y            | Non-targetting   |                                 |                                 |

**Column descriptions:**

- **`sgRNA_name`** — unique identifier for each guide RNA
- **`gene`** — the target gene for that guide
- **`gene_type`** — guide/gene category (e.g. `GOI`, `Essential gene`, `Non-targeting`, `Intergenic`, `Zero-expressed gene`)
- **`<baseline_name>_<replicateN>`, `<cond_name>_<replicateN>`** — raw read counts per sample, one column per replicate per condition

**Notes:**

- Replicates are optional. If your experiment has no replicates, include a single count column per condition (e.g. `<baseline_name>`, `<cond_name>`) instead of per-replicate columns.
- Column order must be preserved exactly as shown — `sgRNA_name`, `gene`, `gene_type`, followed by all baseline/condition count columns.

### Outputs
Every file below is written to the contrast's subfolder (`output_dir/<contrast name>/`), so
each contrast folder is a complete, self-contained result. A `run_log_*.txt` appears directly in
`output_dir` only if the run stopped before the first contrast started (e.g. a config error).

| File Name                                             | Description                                                                                                                       |
|-------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------|
| `distri_gene_types_{contrast_name}.png`               | Individual LFC distributions for all the different gene types (eg. genes of interests, zero expressed genes, non-targeting etc)   | 
| `distri_gene_types_overlaid_{contrast_name}.png`      | Overlaid LFC distributions for all the different gene types (eg. genes of interests, zero expressed genes, non-targeting etc)     |    
| `distri_LFC_{control_type}_{contrast_name}.png`       | Distribution of LFC, Z-corrected LFC and median Z-corrected LFC of chosen control genes                                           |    
| `distri_LFC_{target_type}_{contrast_name}.png`        | LFC and Z-corrected LFC gRNA distribution for target genes                                                                        | 
| `gene_distribution_gRNA.png`                          | Number of gRNAs attributed to each gene                                                                                           | 
| `gene_variability_boxplots.html`                      | Interactive box plots of variability between gRNAs for each gene                                                                  | 
| `gRNA_counts_normalisation.png`                       | Total raw (top) and normalised (bottom) read count summed over all gRNAs in each condition                                        | 
| `normalised_counts_mean_med.png`                      | Mean versus median of the normalised gRNA counts for each of condition                                                            | 
| `normalised_counts.csv`                               | Normalised counts of the contrast's samples in csv format                                                                         | 
| `normalised_pca_qc.pdf`                               | Sample PCA on log2 normalised counts: all gRNAs, and within each gene type                                                        | 
| `sample_similarity_heatmap.pdf`                       | Sample-to-sample similarity of normalised counts                                                                                  | 
| `p_distri_targ_cont_{contrast_name}.png`              | Control-calibrated p-value curves of target vs control gRNAs                                                                      | 
| `qc_sample_metrics.csv`                               | Per sample: total reads, reads per gRNA, zero-count fraction, Gini index, and flags against similar samples                       | 
| `qc_replicate_metrics_{contrast_name}.csv` / `.pdf`   | Per replicate: control median and SD, control SD vs other replicates and vs targets, leave-one-out Spearman (targets, controls), SSMD/AUROC of positive controls, and flags | 
| `low_count_gRNAs_{contrast_name}.csv`                 | gRNAs removed by `min_baseline_count`, with their normalised counts (only if any were removed)                                   | 
| `run_log_{YYYYmmdd_HHMMSS}.txt`                       | One per run and contrast: settings, config as written, input checksum, code version, the contrast's QC flags and histogram range, and whether it completed |
| `control_stats_{contrast_name}.txt`                   | Control-null mean and SD (one per replicate in sample mode) and number of control gRNAs                                          | 
| `target_{contrast_name}_gRNA.csv`                     | LFC, Z-corrected LFC, q-value, condition table for target genes                                                                   | 
| `volcano_gRNA_{contrast_name}.png`                    | Volcano plot on gRNA and gene level                                                                                               | 
| `volcano_plot_interactive_{contrast_name}.html`       | Interactive volcano plot on gRNA and gene  CSV                                                                                    | 
| `volcano_{contrast_name}_grna.csv`                    | Per gRNA: median normalised LFC over replicates, direction, p (directional Fisher over its replicates; the two-sided p with one replicate) and BH q across gRNAs |
| `volcano_{contrast_name}_gene.csv`                    | Per gene: median normalised LFC, direction, Fisher p (2 × the smaller of depletion / enrichment), BH q; per-sample columns too in sample mode |

Each plot generated by this pipeline is saved alongside a `*_data.csv` file containing its underlying data.

## Pipeline Steps
Steps 1–6 run separately for each contrast, on its samples only.

1. Normalise counts to the mean library size of the contrast's samples: round(1 + mean(N) × count / N); optionally drop
   gRNAs with few baseline reads (`min_baseline_count`).
2. Log fold change per gRNA and replicate, treatment vs its paired (or shared) baseline.
3. Control null: the distribution of control-gRNA LFCs, pooled over replicates or one per
   replicate (`normalisation_method`); normalised LFC = (LFC − control mean) / control SD.
4. Empirical one-sided p-values per gRNA and replicate: depletion and enrichment,
   p = (k + 1) / (n + 1) against the n control values.
5. Directional Fisher test, run separately on the depletion and the enrichment p-values;
   p = 2 × the smaller. Per gRNA over its replicates, per gene over its gRNAs × replicates.
   Correlation between replicates of the same gRNA (e.g. a shared T0) is estimated on the
   controls and accounted for with Brown's method; it is reported in the run log.
6. Benjamini–Hochberg across target gRNAs and across target genes; hits are q ≤
   `significance_threshold` and |normalised LFC| ≥ `thr_lfchz`.
