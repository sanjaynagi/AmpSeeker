import numpy as np
import pandas as pd
import plotly.express as px
import warnings

warnings.filterwarnings('ignore')

import allel
from scipy.spatial.distance import squareform

import shared

def plot_pca(pca_df, colour_column, cohort_columns, dataset,  x='PC1',y='PC2',z='PC3', color_mapping=None, height=500, width=750):
    """Create a 3D PCA scatter plot.

    Parameters
    ----------
    pca_df : pandas.DataFrame
        Dataframe containing PCA coordinates and sample metadata.
    colour_column : str
        Column used to colour the points.
    cohort_columns : list of str
        Metadata columns to include in hover labels.
    dataset : str
        Dataset label used in the plot title.
    x, y, z : str, default=("PC1", "PC2", "PC3")
        PCA coordinate columns to plot.
    color_mapping : dict, optional
        Nested mapping of colour columns to Plotly discrete colour maps.
    height : int, default=500
        Figure height in pixels.
    width : int, default=750
        Figure width in pixels.

    Returns
    -------
    plotly.graph_objects.Figure
        Interactive 3D scatter plot of PCA coordinates.
    """
    fig= px.scatter_3d(
        pca_df, 
        x=x, 
        y=y,
        z=z, 
        title=f"PCA {dataset} | PC1 vs PC2 vs PC3 coloured by {colour_column}",
        color=colour_column, 
        hover_data=cohort_columns + ['sample_id'],
        color_discrete_map=color_mapping[colour_column], 
        template='simple_white',
        height=height,
        width=width
    )

    return fig


def compute_njt_inputs(geno, metadata, cohort_col):
    """Prepare filtered distances and metadata for neighbour-joining plots.

    Parameters
    ----------
    geno : allel.GenotypeArray
        Genotype array with variants on axis 0 and samples on axis 1.
    metadata : pandas.DataFrame
        Sample metadata containing `sample_id` and the requested cohort column.
    cohort_col : str
        Metadata column used to group pairwise distances.

    Returns
    -------
    tuple
        Tuple of `(dists, leaf_data, exclude_outliers)` containing the cleaned
        square distance matrix, metadata for retained samples, and sample IDs
        removed as outliers.
    """
    # Keep only segregating sites, i.e. sites where at least two alleles are
    # observed across samples, then remove highly missing sites. A missing site
    # is a site with no genotype call in one or more samples. Here "highly
    # missing" means missing in more than 40% of samples, which is a more
    # permissive threshold than the PCA default because NJT is used here as an
    # exploratory visualisation.
    ac = geno.count_alleles()
    seg = ac.is_segregating()
    gn_seg = geno.compress(seg, axis=0)
    missing_mask = gn_seg.is_missing().sum(axis=1) > gn_seg.shape[1] * 0.4
    gn_seg = gn_seg.compress(~missing_mask, axis=0)

    ac = allel.GenotypeArray(gn_seg).to_allele_counts(max_allele=3)
    x = np.ascontiguousarray(np.swapaxes(ac.values, 0, 1))

    condensed = shared.multiallelic_diplotype_pdist(x, metric=shared.multiallelic_diplotype_mean_cityblock)
    dist_sq = squareform(condensed)
    df_samples = metadata.set_index('sample_id')
    sample_ids = df_samples.index.to_numpy()
    n_samples = len(sample_ids)

    # Identify outlier samples directly from the condensed upper-triangle vector,
    # avoiding an O(N^2) stacked pandas DataFrame and string-based deduplication.
    iu, ju = np.triu_indices(n_samples, k=1)
    codes, uniques = pd.factorize(df_samples[cohort_col], sort=False)
    n_cohs = len(uniques)
    ci = codes[iu]
    cj = codes[ju]
    valid_coh = (ci >= 0) & (cj >= 0)

    exclude_outliers = np.array([], dtype=sample_ids.dtype)
    if np.any(valid_coh):
        # Canonicalize unordered cohort pairs so grouping does not depend on
        # alphabetical sample_id ordering.
        c_lo = np.minimum(ci[valid_coh], cj[valid_coh]).astype(np.int64)
        c_hi = np.maximum(ci[valid_coh], cj[valid_coh]).astype(np.int64)
        pair_key = c_lo * np.int64(n_cohs) + c_hi
        _, inv = np.unique(pair_key, return_inverse=True)
        n_grps = int(inv.max()) + 1

        d_valid = condensed[valid_coh].astype(np.float64)
        finite = ~np.isnan(d_valid)
        grp_sum = np.bincount(inv[finite], weights=d_valid[finite], minlength=n_grps)
        grp_cnt = np.bincount(inv[finite], minlength=n_grps)
        with np.errstate(invalid='ignore', divide='ignore'):
            grp_mean = grp_sum / grp_cnt
        normalised_dist = d_valid - grp_mean[inv]

        n_top = int(len(normalised_dist) * 0.005)
        if n_top > 0:
            sort_keys = np.where(np.isnan(normalised_dist), -np.inf, normalised_dist)
            top_idx = np.argsort(-sort_keys, kind='mergesort')[:n_top]
            iu_top = iu[valid_coh][top_idx]
            ju_top = ju[valid_coh][top_idx]
            far_samples = np.concatenate([sample_ids[iu_top], sample_ids[ju_top]])
            far_samples, far_counts = np.unique(far_samples, return_counts=True)
            exclude_outliers = far_samples[far_counts > int(n_samples * 0.1)]

    keep_mask = ~df_samples.index.isin(exclude_outliers)
    dists = dist_sq[np.ix_(keep_mask, keep_mask)]
    leaf_data = df_samples.loc[keep_mask].reset_index()

    nan_mask = np.isnan(dists).sum(axis=0) > 0
    dists = dists[~nan_mask][:, ~nan_mask]

    return dists, leaf_data, exclude_outliers


def run_njt_analysis(geno, metadata, cohort_cols, cohort_col, color_mapping, wkdir):
    """Run neighbour-joining tree analysis and export cohort plots.

    Parameters
    ----------
    geno : allel.GenotypeArray
        Genotype array used to compute pairwise distances.
    metadata : pandas.DataFrame
        Sample metadata aligned to `geno`.
    cohort_cols : list of str
        Metadata columns to plot on separate NJT figures.
    cohort_col : str
        Metadata column used to define pairwise cohort groups.
    color_mapping : dict
        Plotly colour maps keyed by metadata column.
    wkdir : str or path-like
        Working directory where PNG outputs are written.

    Returns
    -------
    list
        List of Plotly figures produced by `anjl.plot`.
    """
    import anjl

    dists, leaf_data, exclude_outliers = compute_njt_inputs(geno=geno, metadata=metadata, cohort_col=cohort_col)
    print(f'excluding extreme outliers from NJT {exclude_outliers}')

    z = anjl.dynamic_nj(dists)
    figures = []
    for col in cohort_cols:
        fig = anjl.plot(
            z,
            leaf_data=leaf_data,
            color=col,
            hover_name='sample_id',
            hover_data=cohort_cols,
            color_discrete_map=color_mapping[col],
            marker_size=8,
        )
        fig.write_image(f"{wkdir}/results/njt_{col}.png", scale=2)
        figures.append(fig)

    return figures
