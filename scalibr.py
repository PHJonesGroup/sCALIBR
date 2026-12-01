import pandas as pd
import numpy as np
import os
import yaml
from pathlib import Path
import argparse
import sys
from importlib.metadata import version, PackageNotFoundError

from modules import run_log, plot_grna_distribution
from modules import normalise_total, plot_gene_variability, plot_pca, plot_heatmap
from modules import norm_table_individ, plot_mean_median
from modules import separate_target_control, lfc_table, qc_metrics
from modules import CTR_stats
from modules import p_control_target_implement
from modules import computeZ, make_tables_Z, plot_histograms, gene_fisher
from modules import volcano_gRNA_gene_hits, volcano_gRNA_gene_hits_interactive

try:
    __version__ = version("scalibr")
except PackageNotFoundError:
    __version__ = "unknown"        

def parse_args():
    parser = argparse.ArgumentParser(
        prog="scalibr",
        description="sCALIBR: Small CRISPR Analysis via Locally calIBrated Reference. "
                    "Identifies significant gRNA enrichment/depletion in targeted CRISPR "
                    "screens by calibrating against true-neutral control gRNAs.",
        epilog="Example: scalibr --config config_WT.yaml",
    )
    parser.add_argument(
        "--config",
        default="config.yaml",
        metavar="FILE",
        help="Path to the YAML config file (default: config.yaml)",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    return parser.parse_args()

def load_config(path):
    if not os.path.exists(path):
        sys.exit(f"Config error: file not found: {path}")
    with open(path, "r") as f:
        try:
            return yaml.safe_load(f)
        except yaml.YAMLError as e:
            sys.exit(f"Config error: could not parse {path}\n{e}")

def check_counts(T, contrasts, path):
    """Stop with a clear message if the count file does not follow the expected layout."""
    counts = T.columns[3:]
    text = [c for c in counts if not pd.api.types.is_numeric_dtype(T[c])]
    if text:
        sys.exit(f"Input error: {path} must have sgRNA, gene, gene_type as its first three "
                 f"columns, then only count columns; non-numeric count column(s): {text}. "
                 f"Third column is '{T.columns[2]}'.")
    na = T[counts].isna().sum()
    if na.any():
        sys.exit(f"Input error: {path} has missing counts in "
                 f"{na[na > 0].to_dict()} (gRNAs per column); remove those gRNAs or fill with 0.")
    unknown = sorted({s for c in contrasts for s in c["baseline"] + c["treatment"]} - set(counts))
    if unknown:
        sys.exit(f"Config error: contrast sample(s) not found in {path}: {unknown}")

def main():
    args = parse_args()
    config = load_config(args.config)

    input_counts = Path(config["input_counts"])
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True) 

    significance_threshold = config["significance_threshold"]
    norm_method = config["normalisation_method"]
    valid_methods = {"sample", "pooled"}
    if norm_method not in valid_methods:
        sys.exit(f"Config error: normalisation_method must be one of "
                 f"{sorted(valid_methods)}, got '{norm_method}'")
    target_type = config["target_type"]
    control_type = config["control_type"]       # one gene_type, or a list to pool
    if isinstance(control_type, str):
        control_type = [control_type]
    if (not isinstance(control_type, list) or not control_type
            or not all(isinstance(c, str) for c in control_type)):
        sys.exit(f"Config error: control_type must be a gene_type name or a list of them, "
                 f"got {config['control_type']!r}")
    control_label = " + ".join(control_type)    # used in plot titles, file names, stats
    step = config["step"]       # histogram range (st, en) is set per contrast from the LFCs
    thr_lfchz = config["thr_lfchz"]
    if "fisher_scale_factor" in config:
        sys.exit("Config error: fisher_scale_factor has been removed; replicate correlation is "
                 "now estimated from the controls (Brown's method). Delete it from the config.")
    positive_type = config.get("positive_control_type")   # e.g. essential genes, for QC only
    min_baseline_count = config.get("min_baseline_count") or 0   # 0 / missing = no filter
    if not isinstance(min_baseline_count, (int, float)) or min_baseline_count < 0:
        sys.exit(f"Config error: min_baseline_count must be a number >= 0, "
                 f"got {config['min_baseline_count']!r}")
    thr_lfcdz = -thr_lfchz

    ssc     = 1 # small sample correction count
    MIN_NULL_SIZE = 200 # control values per null below which the gRNA p floor (2/(n+1) > 0.01) is warned about

    # Record this run's settings in <output_dir>/run_log_<timestamp>.txt
    log = run_log.RunLog(output_dir, args.config, __version__)
    log.section("Settings")
    log.field("normalisation_method", norm_method)
    log.field("target_type", target_type)
    log.field("control_type", f"{control_label} ({len(control_type)} type(s) pooled)")
    log.field("min_baseline_count", f"{min_baseline_count} (normalised reads, every baseline "
              f"sample of the contrast)" if min_baseline_count else "off")
    log.field("significance_threshold", significance_threshold)
    log.field("thr_lfchz / thr_lfcdz", f"{thr_lfchz} / {thr_lfcdz}")
    log.field("step", step)
    log.field("Histogram range", "set per contrast from the data (see Contrasts)")
    log.field("Fixed constants", f"ssc = {ssc}")
    log.field("Gene-level test", "median normalised LFC; Fisher's method run separately on gRNA "
              "depletion and enrichment p-values, gene p = 2 x the smaller, "
              "BH across target genes" + ("; per sample, and a final result with Fisher's "
                                          "method once over all samples' raw gRNA p-values"
                                          if norm_method == "sample" else ""))
    log.field("gRNA-level test", "median normalised LFC; the same directional Fisher test over "
              "the gRNA's replicates, BH across target gRNAs")
    log.field("Replicate correlation", "Brown's method: covariance of -2 ln p between "
              "replicates estimated on the controls, per contrast (see Contrasts)")

    # ============================ MODULE 1 ============================
    T_vert = pd.read_csv(input_counts)
    check_counts(T_vert, config["contrasts"], input_counts)
    log.input_file(input_counts, T_vert)

    # keep only samples used in a contrast, so excluded samples (e.g. a failed
    # replicate) don't enter normalisation, sample QC, PCA or the heatmap
    used = {s for c in config["contrasts"] for s in c["baseline"] + c["treatment"]}
    dropped = [c for c in T_vert.columns[3:] if c not in used]
    T_vert = T_vert[[c for c in T_vert.columns if c in used or c in T_vert.columns[:3]]]
    log.field("Samples not in any contrast (excluded)", ", ".join(dropped) or "none")
    gene_names = T_vert.iloc[:, 1]  # second column (gene names)

    # Number of gRNAs per gene/intergenic name, counted over the whole file
    grna_per_gene = gene_names.value_counts()
    plot_grna_distribution.plot_grna_distribution(grna_per_gene.tolist(), output_dir)
    log.field("positive_control_type", positive_type or "none (QC separation metrics skipped)")
    log.config_text()

    # Count-level QC per sample: depth, zero-count gRNAs, Gini index
    baselines = {s for c in config["contrasts"] for s in c["baseline"]}
    qc_samples = qc_metrics.sample_metrics(T_vert, baselines, output_dir)
    log.section("Sample QC (qc_sample_metrics.csv)")
    flagged = qc_samples[qc_samples["flags"] != ""]
    log.write("all samples pass" if flagged.empty else
              "\n".join(f"FLAG {r.sample}: {r.flags}" for r in flagged.itertuples()))

    log.section("Contrasts")

    # Normalise counts within a sample
    norm_dat = normalise_total.normalise_total(ssc, T_vert, output_dir)
    norm_dat.to_csv(os.path.join(output_dir, 'normalised_counts.csv'), index=False)
    plot_pca.plot_pca(norm_dat, output_dir, name="normalised" )
    plot_heatmap.plot_heatmap(norm_dat, output_dir)

    # control summary is rebuilt each run (rows are appended per contrast below)
    summary_path = os.path.join(output_dir, "control_stats_by_contrast.txt")
    with open(summary_path, "w") as fh:
        fh.write("contrast\tbaseline\ttreatment\tcontrol_type\tnorm_method\t"
                 "n_control_gRNA\tmean\tsd\n")

    # loops over contrasts
    for contrast in config["contrasts"]:
        name     = contrast["name"]
        baseline = contrast["baseline"]
        cond1    = contrast["treatment"]

        if len(baseline) != len(cond1) and len(baseline) != 1:
            log.stop(f"Contrast {name}: baseline must have one sample per treatment "
                     f"replicate, or a single sample shared by all of them")
        if len(baseline) == 1 and len(cond1) > 1:
            log.write(f"{name}: one baseline ({baseline[0]}) shared by {len(cond1)} treatment "
                      f"replicates; their correlation is taken into account (Brown's method)")

        c_outdir = output_dir / name
        c_outdir.mkdir(parents=True, exist_ok=True)

        # filter dataframe for count
        wanted_prefixes = baseline + cond1          # e.g. ['T0_F','T0_M','T1_F+','T1_M+']
        keep = list(norm_dat.columns[:3]) + [
            c for c in norm_dat.columns[3:]
            if any(c == p for p in wanted_prefixes)
        ]
        norm_dat_filtered = norm_dat[keep]

        # optional: drop gRNAs with too few normalised reads in any baseline sample
        if min_baseline_count:
            base_cols = [b for b in baseline if b in norm_dat_filtered.columns]
            low = (norm_dat_filtered[base_cols] < min_baseline_count).any(axis=1)
            if low.any():
                norm_dat_filtered[low].to_csv(
                    c_outdir / f"low_count_gRNAs_{name}.csv", index=False)
            by_type = norm_dat_filtered.loc[low, "gene_type"].value_counts()
            log.write(f"{name}: removed {int(low.sum())} of {len(low)} gRNAs with < "
                      f"{min_baseline_count} normalised reads in a baseline sample"
                      + (" (" + ", ".join(f"{t}: {n}" for t, n in by_type.items()) + ")"
                         if low.any() else ""))
            norm_dat_filtered = norm_dat_filtered[~low].reset_index(drop=True)

        plot_pca.plot_pca(norm_dat_filtered, c_outdir, name="normalised" )

        plot_gene_variability.plot_gene_variability(norm_dat_filtered, c_outdir, baseline, cond1, target_type)
        
        # Format normalised counts, compute mean and median of normalised counts
        tab_norm_T0, tab_norm_T1 = norm_table_individ.norm_table_individ(norm_dat_filtered, baseline, cond1)
        plot_mean_median.plot_mean_median(tab_norm_T0, tab_norm_T1, c_outdir, mode='replicate')
        plot_mean_median.plot_mean_median(tab_norm_T0, tab_norm_T1, c_outdir,mode='pooled')

        # ============================ MODULE 2 ============================
        # Separate and show controls, NTs, zGE, and normalised counts distribution
        T_target, T_control, hist, bin_edges, st, en = separate_target_control.separate_target_control(
            step, norm_dat_filtered, target_type, control_type, baseline, cond1, name, c_outdir)

        # per-replicate LFCs (all gene types), for replicate QC
        lfc_all = lfc_table.lfc_table(norm_dat_filtered, baseline, cond1)
        if lfc_all.shape[1] - 3 >= 2:
            # Replicate QC: control noise, controls vs targets, leave-one-out agreement
            qc_reps = qc_metrics.replicate_metrics(
                lfc_all, target_type, control_type, positive_type, name, c_outdir)
            for r in qc_reps[qc_reps["flags"] != ""].itertuples():
                log.write(f"{name}: FLAG {r.replicate}: {r.flags}")

        # Control null: mean/SD and p-curve (pooled, or one per replicate)
        me_sd, p_cont = CTR_stats.CTR_stats(
            st, en, step, T_control, hist, name, control_label, norm_method, c_outdir)
        log.write(f"{name}: {', '.join(baseline)} -> {', '.join(cond1)} | "
                  f"{len(T_target)} target, {len(T_control)} control gRNAs | "
                  f"histogram range [{st}, {en}]")

        # few controls -> high gRNA p floor: one-sided 1/(n+1), two-sided 2/(n+1)
        ctrl_lfc = T_control[[c for c in T_control.columns if c.startswith("lfc")]]
        n_null = (int(np.isfinite(ctrl_lfc.to_numpy(dtype=float)).sum()) if norm_method == "pooled"
                  else int(np.isfinite(ctrl_lfc.to_numpy(dtype=float)).sum(axis=0).min()))
        p_floor = 2 / (n_null + 1)
        null_desc = "pooled null" if norm_method == "pooled" else "smallest per-replicate null"
        if p_floor > significance_threshold:
            msg = (f"{name}: WARNING only {n_null} control values in the {null_desc}: the "
                   f"smallest possible two-sided gRNA p is {p_floor:.3g}, so no gRNA can pass "
                   f"significance_threshold {significance_threshold}")
        elif n_null < MIN_NULL_SIZE:
            msg = (f"{name}: WARNING only {n_null} control values in the {null_desc}: "
                   f"smallest possible two-sided gRNA p is {p_floor:.3g}")
        else:
            msg = None
        if msg:
            log.write(msg)
            print(msg)

        # pooled: me_sd is (2,); sample: (n_rep, 2) -> comma-separated per replicate
        me_sd_2d = np.atleast_2d(me_sd)
        mean_str = ",".join(f"{v:.6f}" for v in me_sd_2d[:, 0])
        sd_str   = ",".join(f"{v:.6f}" for v in me_sd_2d[:, 1])

        with open(summary_path, "a") as fh:
            fh.write(f"{name}\t{','.join(baseline)}\t{','.join(cond1)}\t"
                    f"{control_label}\t{norm_method}\t{len(T_control)}\t"
                    f"{mean_str}\t{sd_str}\n")
            
        # Get recalibrated p/q values for gRNAs
        T_vert_q = p_control_target_implement.p_control_target_implement(T_target, T_control, bin_edges, p_cont)

        # replicate correlation of the controls' p-values (Brown's method in the tests)
        gt_q = T_vert_q['gene_type'].astype(str).str.strip()
        rep_cov = gene_fisher.rep_covariance(T_vert_q[gt_q.isin(control_type)])
        n_rep = len(rep_cov['dep'])
        if n_rep > 1:
            off = ~np.eye(n_rep, dtype=bool)
            r_dep = (rep_cov['dep'] / 4).to_numpy()[off].mean()   # var of -2 ln p = 4
            r_enr = (rep_cov['enr'] / 4).to_numpy()[off].mean()
            log.write(f"{name}: replicate correlation of control p-values (Brown's method): "
                      f"depletion {r_dep:.2f}, enrichment {r_enr:.2f}")

        # keep targets only: controls were needed to calibrate Q / Z, not for
        # the target histogram, target table or volcano plots
        is_target = gt_q == target_type
        T_vert_q = T_vert_q[is_target].reset_index(drop=True)

        # Compute Z LFC for targets only
        lfc_cols = [c for c in T_vert_q.columns if c.startswith('lfc')]
        LFC_t = T_vert_q[lfc_cols].to_numpy(dtype=float)

        Z_t, plot_bins, perc_t, perc_zt = computeZ.computeZ(st, en, step, LFC_t, me_sd)

        plot_histograms.plot_histograms(
            bin_edges=plot_bins, perc_lfc=perc_t, perc_z=perc_zt, 
            title=f'Distribution of {target_type} gRNAs: {name}',
            save_name=f'distri_LFC_{target_type}_{name}', 
            output_dir=c_outdir)

        T_t = make_tables_Z.make_tables_Z(T_vert_q, Z_t)

        T_t.to_csv(os.path.join(c_outdir, f'target_{name}_gRNA.csv'), index=False)

        # -------------------- 2.5 --------------------
        # Find extreme sets (enriched/ depleted) and volcano for gRNA and gene
        T_gRNA, T_gene = volcano_gRNA_gene_hits.volcano_gRNA_gene_hits(
            significance_threshold, thr_lfchz, thr_lfcdz, T_t, name, c_outdir, norm_method, rep_cov)

        volcano_gRNA_gene_hits_interactive.volcano_gRNA_gene_hits_interactive(
            significance_threshold, thr_lfchz, thr_lfcdz, T_t, name, c_outdir, norm_method, rep_cov)

        T_gRNA.to_csv(os.path.join(c_outdir, f"volcano_{name}_grna.csv"), index=False)
        T_gene.to_csv(os.path.join(c_outdir, f"volcano_{name}_gene.csv"), index=False)

    log.finish()

if __name__ == "__main__":
    main()