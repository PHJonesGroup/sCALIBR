import numpy as np
import pandas as pd
from scipy.special import gammaincc

from .bh_adjust import bh_adjust


def rep_covariance(T_ctrl):
    """
    Covariance between replicates of -2 ln p, estimated on control gRNAs.

    Under the null each -2 ln p has mean 2 and variance 4. When replicates share
    a baseline (or a gRNA behaves alike in every library) a gRNA's p-values in
    different replicates are correlated; this measures that on the controls,
    which have no true effect, separately for the depletion and enrichment
    p-values. Negative covariances are set to 0 (no credit for anti-correlation).

    Parameters
    ----------
    T_ctrl : pandas.DataFrame
        Control gRNAs with dep_p(_<rep>) and enr_p(_<rep>) columns.

    Returns
    -------
    dict
        {'dep': DataFrame, 'enr': DataFrame}, each n_rep x n_rep, indexed by
        replicate suffix ('' or '_<rep>').
    """
    sfx = _rep_suffixes(T_ctrl)
    out = {}
    for side in ('dep', 'enr'):
        x = -2 * np.log(T_ctrl[[f'{side}_p{s}' for s in sfx]].astype(float))
        x.columns = sfx
        out[side] = x.cov().clip(lower=0)
    return out


def brown_combine(P, cov=None):
    """
    Fisher's method on a gRNA x replicate block of p-values, with Brown's
    correction for correlation between replicates of the same gRNA.

    X = -2 sum(ln p) has mean E = 2k for k p-values. Its variance is 4k plus
    twice the covariance of every pair of p-values from the same gRNA (row);
    gRNAs are taken as independent. X / c is compared with chi-square on f
    degrees of freedom, c = Var / (2E), f = 2E^2 / Var (Brown 1975). With no
    covariance (cov None, or one replicate) this is plain Fisher: c = 1, f = 2k.
    p-values of exactly 0 are set to machine epsilon; NaN values are ignored.

    Parameters
    ----------
    P : array-like
        (n_gRNA, n_rep) p-values; a 1-D array is one gRNA's replicates.
    cov : array-like, optional
        (n_rep, n_rep) covariance of -2 ln p between replicates, from
        rep_covariance; only off-diagonal entries are used.

    Returns
    -------
    float
        Combined p-value (NaN if no finite p-values).
    """
    P = np.atleast_2d(np.asarray(P, dtype=float))
    ok = np.isfinite(P)
    k = ok.sum()
    if k == 0:
        return np.nan
    X = -2 * np.sum(np.log(np.where(P[ok] == 0, np.finfo(float).eps, P[ok])))
    var = 4.0 * k
    if cov is not None and P.shape[1] > 1:
        C = np.asarray(cov, dtype=float).copy()
        np.fill_diagonal(C, 0)
        m = ok.astype(float)
        var += np.einsum('ir,rs,is->', m, C, m)      # = 2 x sum over pairs r < s
    E = 2.0 * k
    c, f = var / (2 * E), 2 * E ** 2 / var
    return gammaincc(f / 2, X / (2 * c))


def _rep_suffixes(T_vert):
    """Replicate suffixes shared by the normalised_lfc and p columns ('' or '_<rep>')."""
    sfx = [c[len('dep_p'):] for c in T_vert.columns if c.startswith('dep_p')]
    if not sfx:
        raise KeyError(f"No dep_p columns. Columns: {T_vert.columns.tolist()}")
    return sfx


def _sub_cov(rep_cov, side, sfx):
    """The replicates-in-sfx block of rep_cov[side], or None."""
    return None if rep_cov is None else rep_cov[side].loc[sfx, sfx].to_numpy()


def _per_gene(T_vert, nl_cols, sfx, rep_cov):
    """
    Median normalised LFC and directional Fisher p per gene over the replicates in sfx.

    Fisher's method runs twice: on every gRNA's depletion p (is the gene
    depleted?) and on every gRNA's enrichment p (is it enriched?). A gRNA moving
    the other way has a p near 1 and counts against the gene. The gene p is
    twice the smaller of the two, capped at 1, for testing both directions.
    """
    dep_cols = [f'dep_p{s}' for s in sfx]
    enr_cols = [f'enr_p{s}' for s in sfx]
    cov_dep, cov_enr = _sub_cov(rep_cov, 'dep', sfx), _sub_cov(rep_cov, 'enr', sfx)
    rows = []
    for gene, g in T_vert.groupby('gene', sort=True):
        nl = g[nl_cols].to_numpy(dtype=float).ravel()
        dep = g[dep_cols].to_numpy(dtype=float)
        fp_dep = brown_combine(dep, cov_dep)
        fp_enr = brown_combine(g[enr_cols].to_numpy(dtype=float), cov_enr)
        rows.append({'gene': gene,
                     'normalised_lfc': np.nanmedian(nl) if np.isfinite(nl).any() else np.nan,
                     'fisher_p': min(1.0, 2 * min(fp_dep, fp_enr)),
                     'direction': 'depleted' if fp_dep <= fp_enr else 'enriched',
                     'fisher_p_dep': fp_dep,
                     'fisher_p_enr': fp_enr,
                     'n_p': int(np.isfinite(dep).sum())})
    return pd.DataFrame(rows)


def grna_fisher(T_vert, rep_cov=None):
    """
    Per-gRNA directional Fisher test over its replicates, BH-corrected across gRNAs.

    The same test as for genes, with one gRNA's replicates in place of a gene's
    gRNAs: Fisher's method on the gRNA's depletion p-values and, separately, on
    its enrichment p-values, with Brown's correction for replicate correlation;
    p = twice the smaller, capped at 1. With one replicate this is that
    replicate's two-sided p.

    Parameters
    ----------
    T_vert : pandas.DataFrame
        Per-gRNA table with dep_p(_<rep>) and enr_p(_<rep>) columns, targets only.
    rep_cov : dict, optional
        From rep_covariance; None = replicates independent (plain Fisher).

    Returns
    -------
    pandas.DataFrame
        [p, direction, q], one row per gRNA, same index as T_vert.
    """
    sfx = _rep_suffixes(T_vert)
    dep = T_vert[[f'dep_p{s}' for s in sfx]].to_numpy(dtype=float)
    enr = T_vert[[f'enr_p{s}' for s in sfx]].to_numpy(dtype=float)
    cov_dep, cov_enr = _sub_cov(rep_cov, 'dep', sfx), _sub_cov(rep_cov, 'enr', sfx)
    p_dep = np.array([brown_combine(r, cov_dep) for r in dep])
    p_enr = np.array([brown_combine(r, cov_enr) for r in enr])
    p = np.minimum(1.0, 2 * np.minimum(p_dep, p_enr))
    return pd.DataFrame({'p': p,
                         'direction': np.where(p_dep <= p_enr, 'depleted', 'enriched'),
                         'q': bh_adjust(p)}, index=T_vert.index)


def gene_fisher(T_vert, norm_method="pooled", rep_cov=None):
    """
    Gene-level normalised LFC and directional Fisher p-values, BH-corrected across genes.

    For each gene, Fisher's method is run separately on the depletion and the
    enrichment p-values of its gRNAs; the gene p is twice the smaller of the
    two (capped at 1) and 'direction' records which one it was. Correlation
    between replicates of the same gRNA is accounted for with Brown's method
    (rep_cov, estimated on the controls); gRNAs are taken as independent.

    'pooled' : per gene, the median normalised LFC over all guide x replicate
               values, and the directional Fisher test over all their gRNA
               p-values; BH over the gene p-values of all target genes.
    'sample' : per replicate, the median normalised LFC and the directional
               Fisher test over the gene's guides in that replicate, BH within
               that replicate (one result per sample). Then a final result
               pooling the samples: the directional Fisher test once over all
               the gene's raw gRNA p-values from every sample (guides x
               samples), BH across genes, and the median of the per-replicate
               median normalised LFCs. Fisher's method is never applied to
               Fisher p-values.

    Parameters
    ----------
    T_vert : pandas.DataFrame
        Per-gRNA table [gRNA, gene, gene_type, lfc(_<rep>)...,
        normalised_lfc(_<rep>)..., p(_<rep>), dep_p(_<rep>), enr_p(_<rep>)...],
        targets only; dep_p / enr_p = raw empirical one-sided gRNA p-values.
    norm_method : {'pooled', 'sample'}
        Aggregation mode, as above.
    rep_cov : dict, optional
        From rep_covariance; None = replicates independent (plain Fisher).

    Returns
    -------
    pandas.DataFrame
        'pooled': [gene, normalised_lfc, fisher_p, direction, q, n_p,
        fisher_p_dep, fisher_p_enr].
        'sample': the same, then per replicate normalised_lfc_<rep>,
        fisher_p_<rep>, direction_<rep>, q_<rep>; fisher_p / q are the final
        result over all samples' raw gRNA p-values.
    """
    sfx = _rep_suffixes(T_vert)
    cols = ['gene', 'normalised_lfc', 'fisher_p', 'direction', 'q', 'n_p',
            'fisher_p_dep', 'fisher_p_enr']

    if norm_method == "pooled":
        out = _per_gene(T_vert, [f'normalised_lfc{s}' for s in sfx], sfx, rep_cov)
        out['q'] = bh_adjust(out['fisher_p'])
        return out[cols]

    if norm_method != "sample":
        raise ValueError(f"norm_method must be 'pooled' or 'sample', got '{norm_method}'")

    per_rep = []
    for s in sfx:
        r = _per_gene(T_vert, [f'normalised_lfc{s}'], [s], rep_cov)
        r[f'q{s}'] = bh_adjust(r['fisher_p'])
        per_rep.append(r.rename(columns={'normalised_lfc': f'normalised_lfc{s}',
                                         'fisher_p': f'fisher_p{s}',
                                         'direction': f'direction{s}'})
                        [['gene', f'normalised_lfc{s}', f'fisher_p{s}', f'direction{s}', f'q{s}']]
                        .set_index('gene'))
    wide = pd.concat(per_rep, axis=1)

    # final result: Fisher once over all raw gRNA p-values of the gene, every sample
    out = _per_gene(T_vert, [f'normalised_lfc{s}' for s in sfx], sfx, rep_cov)
    out['normalised_lfc'] = wide[[f'normalised_lfc{s}' for s in sfx]].median(axis=1).reindex(out['gene']).to_numpy()
    out['q'] = bh_adjust(out['fisher_p'])
    out = out[cols]
    rep_cols = [c for s in sfx
                for c in (f'normalised_lfc{s}', f'fisher_p{s}', f'direction{s}', f'q{s}')]
    return out.join(wide[rep_cols], on='gene')
