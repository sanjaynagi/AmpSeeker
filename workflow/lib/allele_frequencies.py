import numpy as np
import pandas as pd
import plotly.express as px

import warnings
warnings.filterwarnings('ignore')

import shared as amp

def vcf_to_snp_dataframe(vcf_path, metadata, platform, filter_missing=None):
    """Build a SNP-level dataframe from a VCF.

    Parameters
    ----------
    vcf_path : str or path-like
        Path to the VCF file.
    metadata : pandas.DataFrame
        Sample metadata used to align and filter the genotype array.
    platform : {"illumina", "nanopore"}
        Sequencing platform passed through to variant loading.
    filter_missing : float, optional
        Maximum allowed fraction of missing calls per site.

    Returns
    -------
    tuple
        Tuple of `(snp_df, geno)` where `snp_df` is exploded to one row per
        alternate allele and `geno` is the filtered genotype array.
    """
    geno, pos, contig, metadata, ref, alt, ann = amp.load_variants(
        vcf_path=vcf_path,
        metadata=metadata,
        platform=platform,
        filter_missing=filter_missing,
        filter_indel=True,
    )
    
    # make dataframe of variant positions and merge with bed
    snp_df = pd.DataFrame({'contig':contig, 'pos':pos, 'ref':ref, 'alt':[list(a[a != ""]) for a in alt], 'ann':ann})

    snp_df = snp_df.explode('alt').reset_index().rename(columns={'index':'variant_index'})
    snp_df = snp_df.assign(alt_index=snp_df.groupby(['contig','pos']).cumcount() + 1) 
    snp_df = snp_df.assign(label=lambda x: x.pos.astype(str) + " | " +  x.alt.fillna('NA'))

    # split and find correct annotation 
    anns = []
    for alt_val, raw_ann in zip(snp_df['alt'].tolist(), snp_df['ann'].tolist()):
        if not isinstance(raw_ann, str):
            anns.append("")
        else:
            row_ann = raw_ann.split(",")
            # keep only RD Vgsc annotations
            if 'AGAP004707' in raw_ann:
                row_ann = [a for a in row_ann if "AGAP004707-RD" in a]

            if isinstance(alt_val, str):
                anns.append(",".join([a for a in row_ann if a.startswith(alt_val)]))
            else:
                anns.append("")

    snp_df = snp_df.assign(ann=anns)
    
    return snp_df, geno

def calculate_frequencies_cohort(snp_df, metadata, geno, cohort_col, af_filter, missense_filter):
    """Calculate cohort-specific alternate allele frequencies.

    Parameters
    ----------
    snp_df : pandas.DataFrame
        SNP dataframe produced by :func:`vcf_to_snp_dataframe`.
    metadata : pandas.DataFrame
        Sample metadata aligned to `geno`.
    geno : allel.GenotypeArray
        Genotype array used to derive allele counts.
    cohort_col : str
        Metadata column defining cohorts.
    af_filter : bool
        Whether to retain only variants with frequency above 0.05 in at least
        one cohort.
    missense_filter : bool
        Whether to retain only missense variants.

    Returns
    -------
    pandas.DataFrame
        SNP annotation and frequency table indexed by formatted variant label.
    """
    np.seterr(all="ignore")
    
    df = snp_df.copy()
    
    # get indices of each cohort
    coh_dict = {}
    cohs = metadata[cohort_col].unique()
    cohs = cohs[~pd.isnull(cohs)]
    for coh in cohs:
        coh_dict[coh] = np.where(metadata[cohort_col] == coh)[0]
    
    # get allele counts for each population
    ac = geno.count_alleles_subpops(coh_dict, max_allele=3)

    var_idx = df['variant_index'].to_numpy()
    alt_idx = df['alt_index'].to_numpy()
    coh_cols = {}
    with np.errstate(divide="ignore", invalid="ignore"):
        for coh in cohs:
            ac_coh = ac[coh]
            total_counts = ac_coh.sum(axis=1)[var_idx]
            alt_counts = ac_coh[var_idx, alt_idx]
            coh_cols[f'count_{coh}'] = alt_counts
            coh_cols[f'frq_{coh}'] = np.round(alt_counts / total_counts, 3)

    df = pd.concat([df, pd.DataFrame(coh_cols, index=df.index)], axis=1)
    
    freq_df = df.set_index('label').filter(like='frq')
    
    ann_df = snp_df.ann.str.split("|", expand=True).iloc[:, :11].drop(columns=[0,7,8])
    ann_df.columns = ['type', 'effect', 'gene', 'geneID', 'modifier', 'transcript', 'base_change', 'aa_change']
    snp_df = pd.concat([snp_df[['contig', 'pos', 'ref', 'alt']], ann_df], axis=1)
    snp_freq_df = pd.concat([snp_df, freq_df.reset_index()], axis=1)

    snp_freq_df = snp_freq_df.assign(label=
                  lambda x: x.contig + " | " + x.gene + " | " + x.pos.astype(str) + " | " + x.aa_change.str.replace("p.", "") + " | " + x.alt.fillna(" ")
                 )
    
    if af_filter:
        af_pass = (snp_freq_df.filter(like='frq') > 0.05).any(axis=1)
        snp_freq_df = snp_freq_df[af_pass]
    
    if missense_filter:
        snp_freq_df = snp_freq_df.query("type == 'missense_variant'")
    
    return snp_freq_df.set_index('label')

def plot_allele_frequencies(df, cohort_col, colscale="Reds"):
    """Plot a heatmap of alternate allele frequencies.

    Parameters
    ----------
    df : pandas.DataFrame
        Matrix-like dataframe of allele frequencies.
    cohort_col : str
        Cohort label used in the plot title.
    colscale : str, default="Reds"
        Plotly continuous color scale name.

    Returns
    -------
    plotly.graph_objects.Figure
        Heatmap figure of allele frequencies by cohort.
    """
    fig = px.imshow(
            img=df,
            zmin=0,
            zmax=1,
            width=np.max([800, df.shape[1] * 100]),
            height=200 + (df.shape[0] * 18),
            text_auto=True,
            aspect=1,
            color_continuous_scale=colscale,
            title=f"Allele frequencies | by {cohort_col}",
        template='simple_white'
        )
    fig.update(layout_coloraxis_showscale=False)

    return fig
