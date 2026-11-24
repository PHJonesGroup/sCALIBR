import matplotlib.pyplot as plt
import os
import numpy as np
import matplotlib as mpl
mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42

from .plot_volcano import plot_volcano
from .gene_fisher import gene_fisher, grna_fisher
from .bh_adjust import bh_adjust
from .collapse_table import collapse_table


def volcano_gRNA_gene_hits(significance_threshold, thr_lfchz, thr_lfcdz,
                           T_vert, plot_name, output_dir,
                           norm_method="pooled", rep_cov=None):
    """
    Draw per-gRNA and per-gene Z volcano plots side by side and return their tables.

    Panels: per-gRNA (left), per-gene (right), both with BH q on the y-axis.
    Per gRNA: median normalised LFC over replicates, and grna_fisher
    (directional Fisher over its replicates, BH across gRNAs). Per gene:
    gene_fisher (median normalised LFC, directional Fisher, BH across genes).
    In 'sample' mode one extra figure per sample, volcano_<plot_name>_<rep>.pdf,
    shows that sample's gRNA values (two-sided p, BH within the sample) and
    per-sample gene results.

    Parameters
    ----------
    significance_threshold : float
        Hit threshold on the BH q-value, for gRNAs and genes.
    thr_lfchz, thr_lfcdz : float
        Right / left critical thresholds on the normalised lfc scale.
    T_vert : pandas.DataFrame
        Per-gRNA table: [gRNA, gene, gene_type, lfc(_<rep>)...,
        normalised_lfc(_<rep>)..., p(_<rep>)...]; p = raw empirical gRNA p-value.
    plot_name : str
        Contrast name, used in the title and output filename.
    output_dir : str
        Directory where the figure is saved.
    norm_method : {'pooled', 'sample'}, optional
        Gene-level aggregation mode, passed to gene_fisher.
    rep_cov : dict, optional
        Replicate covariance of -2 ln p from the controls (gene_fisher.rep_covariance),
        passed to grna_fisher / gene_fisher for Brown's correction.

    Returns
    -------
    T_gRNA : pandas.DataFrame
        Per-gRNA table [gRNA, gene, normalised_lfc, direction, p, q]:
        replicate-median normalised LFC, directional Fisher p over the
        replicates, and its BH q across gRNAs.
    T_gene : pandas.DataFrame
        Per-gene table from gene_fisher: [gene, normalised_lfc, fisher_p, q, ...]
        (per-replicate columns too in 'sample' mode); empty if there are no genes.
    """
    grnas = T_vert['gRNA']
    genes = T_vert['gene']

    # one normalised LFC per gRNA (replicate median) and one test over its replicates
    scoreZ = collapse_table(T_vert, prefix="normalised_lfc", exact="normalised_lfc")
    T_test = grna_fisher(T_vert, rep_cov)

    # --- per-gene aggregation ---
    T_gene = gene_fisher(T_vert, norm_method, rep_cov)

    # final volcano (all samples)
    T_gRNA = _volcano_figure(significance_threshold, thr_lfchz, thr_lfcdz,
                             scoreZ, T_test['q'], genes, grnas, T_gene,
                             'normalised_lfc', 'q', plot_name,
                             os.path.join(output_dir, f"volcano_{plot_name}.pdf"))

    # sample mode: one volcano per sample, from that sample's gRNA and gene values
    if norm_method == "sample" and not T_gene.empty:
        for sfx in [c[len('p'):] for c in T_vert.columns if c.startswith('p_')]:
            _volcano_figure(significance_threshold, thr_lfchz, thr_lfcdz,
                            T_vert[f'normalised_lfc{sfx}'], bh_adjust(T_vert[f'p{sfx}']),
                            genes, grnas, T_gene, f'normalised_lfc{sfx}', f'q{sfx}',
                            f"{plot_name} ({sfx.lstrip('_')})",
                            os.path.join(output_dir, f"volcano_{plot_name}{sfx}.pdf"))

    T_gRNA = (T_gRNA.drop(columns='fdr')
                    .rename(columns={'score': 'normalised_lfc'})
                    .assign(direction=T_test['direction'].values,
                            p=T_test['p'].values, q=T_test['q'].values))

    return T_gRNA, T_gene


def _volcano_figure(significance_threshold, thr_lfchz, thr_lfcdz, scoreZ, pval, genes, grnas,
                    T_gene, gene_lfc_col, gene_q_col, title, path):
    """Two-panel volcano (per gRNA, per gene) saved to path; returns the gRNA table."""
    fig, axs = plt.subplots(1, 2, figsize=(14, 6))
    plt.suptitle(title, fontsize=20)

    # --- Left: per-gRNA Z ---
    T_gRNA = plot_volcano(
        significance_threshold, thr_lfchz, thr_lfcdz,
        scoreZ, pval, genes, ax=axs[0], grna=grnas)
    axs[0].set_xlabel('Normalised LFC', fontsize=14)
    axs[0].set_ylabel('-log10(q-value)', fontsize=14)
    axs[0].set_title('Volcano per gRNA', fontsize=16)

    if not T_gene.empty:
        # --- Right: per-gene Z ---
        plot_volcano(
            significance_threshold, thr_lfchz, thr_lfcdz,
            T_gene[gene_lfc_col].values,
            T_gene[gene_q_col].values, T_gene['gene'].values,
            ax=axs[1])
        axs[1].set_xlabel('Normalised LFC', fontsize=14)
        axs[1].set_title('Volcano per gene', fontsize=16)
    else:
        axs[1].axis('off')

    # one shared legend instead of two
    for ax in axs.flat:
        leg = ax.get_legend()
        if leg is not None:
            leg.remove()

    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels,
               loc='center left', bbox_to_anchor=(1.0, 0.5),
               frameon=True, edgecolor='black', facecolor='white',
               framealpha=1.0, fontsize=12)

    plt.tight_layout()
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return T_gRNA
