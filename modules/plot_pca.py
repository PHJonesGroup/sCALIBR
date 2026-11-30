import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.decomposition import PCA
from .sample_group import sample_group

def _label_points(ax, xy, labels, colors, n_iter=500):
    """
    Label points without overlaps: labels start next to their point and are
    pushed apart (from each other and from the points) in screen space; a
    grey leader line joins any label that ended up away from its point.
    """
    xs, ys = xy[:, 0], xy[:, 1]
    padx = (np.ptp(xs) or 1.0) * 0.25
    pady = (np.ptp(ys) or 1.0) * 0.25
    ax.set_xlim(xs.min() - padx, xs.max() + padx)
    ax.set_ylim(ys.min() - pady, ys.max() + pady)

    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    to_px, to_data = ax.transData, ax.transData.inverted()
    box = ax.get_window_extent(renderer)

    texts = [ax.text(x, y, lab, fontsize=7, color=col, ha="center", va="center", zorder=4)
             for (x, y), lab, col in zip(xy, labels, colors)]
    size = np.array([[t.get_window_extent(renderer).width + 4,
                      t.get_window_extent(renderer).height + 2] for t in texts])
    pts = to_px.transform(xy)
    pos = pts + np.column_stack([size[:, 0] / 2 + 4, size[:, 1] / 2 + 2])  # right of point
    pt_r = 4                                                             # point radius, px

    for _ in range(n_iter):
        moved = False
        # label vs label: stack overlapping labels vertically (keeps crowded
        # labels in a readable column next to their cluster)
        for i in range(len(pos)):
            for j in range(i + 1, len(pos)):
                ox = (size[i, 0] + size[j, 0]) / 2 - abs(pos[i, 0] - pos[j, 0])
                oy = (size[i, 1] + size[j, 1]) / 2 - abs(pos[i, 1] - pos[j, 1])
                if ox > 0 and oy > 0:
                    s = np.sign(pos[i, 1] - pos[j, 1]) or np.sign(pts[i, 1] - pts[j, 1]) or 1
                    pos[i, 1] += s * (oy / 2 + 0.5)
                    pos[j, 1] -= s * (oy / 2 + 0.5)
                    moved = True
        # label vs point: no label covers a point
        for i in range(len(pos)):
            for p in pts:
                ox = size[i, 0] / 2 + pt_r - abs(pos[i, 0] - p[0])
                oy = size[i, 1] / 2 + pt_r - abs(pos[i, 1] - p[1])
                if ox > 0 and oy > 0:
                    pos[i, 1] += (np.sign(pos[i, 1] - p[1]) or 1) * (oy + 0.5)
                    moved = True
        # keep labels inside the axes
        pos[:, 0] = np.clip(pos[:, 0], box.x0 + size[:, 0] / 2, box.x1 - size[:, 0] / 2)
        pos[:, 1] = np.clip(pos[:, 1], box.y0 + size[:, 1] / 2, box.y1 - size[:, 1] / 2)
        if not moved:
            break

    for t, p, q, s, col in zip(texts, pos, pts, size, colors):
        t.set_position(to_data.transform(p))
        # leader line when the label is no longer next to its point
        if np.hypot(*(p - q)) > np.hypot(*s) / 2 + 8:
            # end the line at the label box edge, not its centre
            d = q - p
            f = min(s[0] / 2 / abs(d[0]) if d[0] else np.inf,
                    s[1] / 2 / abs(d[1]) if d[1] else np.inf)
            ax.plot(*to_data.transform([q, p + d * f]).T,
                    color="grey", lw=0.4, zorder=2)


def plot_pca(norm_dat, output_dir, name):
    """Plot sample PCA side by side: all gRNAs, and within each gene_type.

    Samples are the observations and gRNAs the features, so each point is one
    sample. Points are coloured by sample group — the sample name with any
    trailing '_R<N>' replicate tag removed, so replicates of the same group
    share a colour and a single legend entry. The left panel uses all gRNAs;
    the right panel runs a separate PCA within each gene_type, keeping the
    sample-group colours and encoding gene_type as marker shape.

    Parameters
    ----------
    norm_dat : pandas.DataFrame
        Three ID columns (sgRNA_name, gene, gene_type), then one normalised
        count column per sample. Counts are log2(x + 1) transformed before
        PCA, so a few high-count gRNAs don't dominate the components.
    output_dir : str
        Directory where plot is saved.
    name : str
        Prefix of the output file, <name>_pca_qc.pdf.

    Returns
    -------
    None
    """
    count_cols = list(norm_dat.columns[3:])
    if not count_cols:
        raise ValueError(f"No count columns after the first 3. "
                         f"Columns: {norm_dat.columns.tolist()}")

    # sample -> group (replicate tag stripped); one colour per group
    groups = [sample_group(s) for s in count_cols]
    uniq_groups = sorted(set(groups))
    palette = ["#377EB8", "#E41A1C", "#1D9E75", "#7F77DD",
               "#888780", "#BA7517", "#D4537E", "#D85A30"]
    group_color = {g: palette[i % len(palette)] for i, g in enumerate(uniq_groups)}
    sample_color = [group_color[g] for g in groups]

    def pca_of(sub):
        """PCA on a gRNA x sample block -> (coords, explained variance %)."""
        X = sub[count_cols].astype(float).to_numpy()
        X = np.log2(X + 1).T                      # samples as rows
        X = X - X.mean(axis=0, keepdims=True)     # centre each gRNA
        n_comp = min(2, X.shape[0], X.shape[1])
        p = PCA(n_components=n_comp)
        coords = p.fit_transform(X)
        if coords.shape[1] == 1:
            coords = np.column_stack([coords, np.zeros(len(coords))])
        var = list(p.explained_variance_ratio_ * 100) + [0.0]
        return coords, var

    _, axs = plt.subplots(1, 2, figsize=(13, 5.5))

    # ---- panel 1: all gRNAs ----
    coords, var = pca_of(norm_dat)
    axs[0].scatter(coords[:, 0], coords[:, 1], color=sample_color, s=40, zorder=3)
    axs[0].set_title("All gRNAs", fontsize=13)
    axs[0].set_xlabel(f"PC1 ({var[0]:.1f}%)")
    axs[0].set_ylabel(f"PC2 ({var[1]:.1f}%)")

    # ---- panel 2: separate PCA per gene_type, shape = gene_type ----
    gt = norm_dat["gene_type"].astype(str).str.strip()
    cats = sorted(gt.unique())
    markers = ["o", "s", "^", "D", "v", "P", "X"]
    cat_marker = {c: markers[i % len(markers)] for i, c in enumerate(cats)}

    # each gene type has its own PCA, so its variance explained goes in the legend
    cat_var = {}
    for cat in cats:
        sub = norm_dat[gt == cat]
        if len(sub) < 2:
            continue
        coords_c, cat_var[cat] = pca_of(sub)
        axs[1].scatter(coords_c[:, 0], coords_c[:, 1],
                       color=sample_color, marker=cat_marker[cat],
                       s=40, zorder=3)
    axs[1].set_title("gRNAs within each gene type", fontsize=13)
    axs[1].set_xlabel("PC1 (separate PCA per gene type)")
    axs[1].set_ylabel("PC2 (separate PCA per gene type)")

    sample_leg = axs[1].legend(
        handles=[Line2D([], [], marker="o", linestyle="",
                        color=group_color[g], label=g, markersize=7)
                 for g in uniq_groups],
        title="sample", fontsize=9, frameon=True, edgecolor="black",
        ncol=int(np.ceil(len(uniq_groups) / 14)),
        loc="upper left", bbox_to_anchor=(1.02, 1.0))
    axs[1].add_artist(sample_leg)          # keep it when the second legend is added

    axs[1].legend(
        handles=[Line2D([], [], marker=cat_marker[c], linestyle="",
                        color="#444441", markersize=7,
                        label=f"{c} (PC1 {cat_var[c][0]:.0f}%, PC2 {cat_var[c][1]:.0f}%)")
                 for c in cat_var],
        title="gene type (variance explained)", fontsize=8, frameon=True, edgecolor="black",
        loc="best")                        # inside the panel: the sample legend can be long
    
    for ax in axs:
        ax.axhline(0, color="grey", linewidth=0.5, zorder=1)
        ax.axvline(0, color="grey", linewidth=0.5, zorder=1)
        ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    # labels last: they are placed in screen space, so the layout must be final
    _label_points(axs[0], coords, count_cols, sample_color)
    plt.savefig(os.path.join(output_dir, f"{name}_pca_qc.pdf"), bbox_inches="tight",
                bbox_extra_artists=[sample_leg])   # else the outside legend is cropped
    plt.close()