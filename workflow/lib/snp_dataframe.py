import numpy as np
import pandas as pd
import shared

import warnings
warnings.filterwarnings('ignore')


def _genotype_array_to_gt(geno):
    """Convert an ``allel.GenotypeArray`` to VCF-style genotype strings.

    Avoids ``allel.GenotypeArray.to_gt()``, which relies on ``np.chararray``
    (removed in NumPy 2.4).
    """
    values = np.asarray(geno.values)
    if values.size == 0:
        return np.empty(values.shape[:-1], dtype=str)

    max_allele = int(values.max())
    nchar = max(1, int(np.floor(np.log10(max_allele))) + 1) if max_allele > 0 else 1

    a = values.astype(f"U{nchar}")
    a[values < 0] = "."
    if geno.mask is not None:
        a[geno.mask] = "."

    if geno.is_phased is None:
        sep = "/"
    else:
        sep = np.where(geno.is_phased, "|", "/")

    gt = a[..., 0]
    for i in range(1, values.shape[-1]):
        gt = np.char.add(np.char.add(gt, sep), a[..., i])
    return gt


def _is_missing_genotype(genotype):
    """Return True if a VCF genotype string represents a missing call.

    Works for any ploidy: haploid ``.``, diploid ``./.``, tetraploid
    ``./././.`` etc. A genotype is treated as missing if every allele
    position is ``.``.
    """
    if genotype is None:
        return True
    alleles = str(genotype).replace('|', '/').split('/')
    return all(a == '.' for a in alleles)

def _rewrite_gt_for_allele(genotype, allele_num):
    """Rewrite a single genotype string to isolate one alternate allele."""
    if _is_missing_genotype(genotype):
        return genotype
    target = str(allele_num + 1)
    gt_alleles = str(genotype).replace('|', '/').split('/')
    new_gt = ['0' if (gt != '.' and gt != '0' and gt != target) else gt for gt in gt_alleles]
    return '/'.join(new_gt)


def _count_alt_alleles_value(genotype):
    """Convert a single genotype value to its alternate-allele count or NaN."""
    if _is_missing_genotype(genotype):
        return np.nan
    alleles = str(genotype).replace('|', '/').split('/')
    return sum(1 for allele in alleles if allele != '0' and allele != '.')


def vcf_to_excel(vcf_path, excel_path, convert_genotypes=False, split_multiallelic=False):
    """Load a VCF and optionally export it to Excel.

    Parameters
    ----------
    vcf_path : str or path-like
        Path to the input VCF file.
    excel_path : str or path-like or None
        Output path for the Excel workbook. If `None`, no file is written.
    convert_genotypes : bool, default=False
        Whether to convert genotype strings to alternate-allele counts.
    split_multiallelic : bool, default=False
        Whether to expand multiallelic records into one row per alternate
        allele.

    Returns
    -------
    pandas.DataFrame
        DataFrame representation of the VCF, optionally transformed.
    """
    if convert_genotypes:
        # Operate directly on the integer GenotypeArray to avoid converting
        # genotypes to strings and parsing them back into counts.
        core = shared.load_vcf(vcf_path)
        contig = core["contig"]
        pos = core["pos"]
        filter_pass = core["filter_pass"]
        ref = core["ref"]
        alt_rows = [[a for a in row if a != ""] for row in core["alt"]]
        ann = core["ann"]
        geno = core["geno"]

        ac = geno.count_alleles(max_allele=3)
        mask_seg = ac.is_segregating()
        geno = geno.compress(mask_seg, axis=0)
        contig = contig[mask_seg]
        pos = pos[mask_seg]
        filter_pass = filter_pass[mask_seg]
        ref = ref[mask_seg]
        alt_rows = [row for row, keep in zip(alt_rows, mask_seg) if keep]
        ann = ann[mask_seg]

        gt = geno.values
        if split_multiallelic:
            row_idx = []
            target_allele = []
            alt_out = []
            for i, alleles in enumerate(alt_rows):
                if len(alleles) > 1:
                    for allele_num, allele in enumerate(alleles):
                        row_idx.append(i)
                        target_allele.append(allele_num + 1)
                        alt_out.append(allele)
                else:
                    row_idx.append(i)
                    target_allele.append(0)
                    alt_out.append(alleles[0] if alleles else "")
            row_idx = np.asarray(row_idx, dtype=np.intp)
            target_allele = np.asarray(target_allele, dtype=gt.dtype)
            gt = gt[row_idx]
            contig = contig[row_idx]
            pos = pos[row_idx]
            filter_pass = filter_pass[row_idx]
            ref = ref[row_idx]
            ann = ann[row_idx]
            alt_col = np.array(alt_out, dtype=object)

            all_missing = (gt == -1).all(axis=2)
            is_split = (target_allele > 0)[:, None]
            counts = np.where(
                is_split,
                (gt == target_allele[:, None, None]).sum(axis=2),
                (gt > 0).sum(axis=2),
            )
        else:
            alt_col = np.array([",".join(row) for row in alt_rows], dtype=object)
            all_missing = (gt == -1).all(axis=2)
            counts = (gt > 0).sum(axis=2)

        counts_obj = counts.astype(object)
        counts_obj[all_missing] = np.nan

        meta_df = pd.DataFrame(
            {
                'CHROM': contig,
                'POS': pos,
                'FILTER_PASS': filter_pass,
                'REF': ref,
                'ALT': alt_col,
                'ANN': ann,
            }
        )
        geno_df = pd.DataFrame(counts_obj, columns=core["samples"], dtype=object)
        vcf_df = pd.concat([meta_df, geno_df], axis=1)
    else:
        vcf_df = vcf_to_df(vcf_path)
        samples = vcf_df.columns[6:]
        if split_multiallelic:
            vcf_df = split_rows_with_multiple_alleles(vcf_df, samples)

    if excel_path:
        # Write to Excel
        vcf_df.to_excel(excel_path, index=False)

    return vcf_df

def vcf_to_df(vcf_path, seg=True):
    """Convert a VCF file into a tabular dataframe.

    Parameters
    ----------
    vcf_path : str or path-like
        Path to the input VCF file.
    seg : bool, default=True
        Whether to retain only segregating sites.

    Returns
    -------
    pandas.DataFrame
        Variant-level metadata joined with per-sample genotype strings.
    """
    core = shared.load_vcf(vcf_path)
    contig = core["contig"]
    pos = core["pos"]
    filter_pass = core["filter_pass"]
    ref = core["ref"]
    alt = np.array([",".join([a for a in row if a != ""]) for row in core["alt"]], dtype=object)
    ann = core["ann"]
    geno = core["geno"]

    if seg:
        ac = geno.count_alleles(max_allele=3)
        mask_seg = ac.is_segregating()
        geno = geno.compress(mask_seg, axis=0)
        contig = contig[mask_seg]
        pos = pos[mask_seg]
        filter_pass = filter_pass[mask_seg]
        ref = ref[mask_seg]
        alt = alt[mask_seg]
        ann = ann[mask_seg]

    ### make pd dataframe version of vcf
    vcf_df = pd.DataFrame({'CHROM': contig, 'POS': pos, 'FILTER_PASS': filter_pass, 'REF': ref, 'ALT': alt, 'ANN': ann})
    # make pd dataframe version of genotypes
    geno_df = pd.DataFrame(_genotype_array_to_gt(geno), columns=core["samples"])
    vcf = pd.concat([vcf_df, geno_df], axis=1)
    return vcf

def split_rows_with_multiple_alleles(df, samples):
    """Expand multiallelic rows into one row per alternate allele.

    Parameters
    ----------
    df : pandas.DataFrame
        VCF-derived dataframe containing an `ALT` column and genotype columns.
    samples : sequence of str
        Names of the genotype columns to rewrite for each split allele.

    Returns
    -------
    pandas.DataFrame
        Dataframe with multiallelic variants expanded to separate rows.
    """
    sample_cols = list(samples)
    columns = list(df.columns)
    alt_idx = columns.index('ALT')
    sample_pos = [columns.index(c) for c in sample_cols]
    values = df.to_numpy(dtype=object)
    alt_splits = [str(a).split(',') for a in values[:, alt_idx]]

    new_rows = []
    rewrite_cache = {}
    for row_arr, alt_alleles in zip(values, alt_splits):
        if len(alt_alleles) > 1:
            for allele_num, allele in enumerate(alt_alleles):
                new_row = row_arr.copy()
                new_row[alt_idx] = allele
                for col_idx in sample_pos:
                    gt = row_arr[col_idx]
                    key = (allele_num, gt)
                    rewritten = rewrite_cache.get(key)
                    if rewritten is None:
                        rewritten = _rewrite_gt_for_allele(gt, allele_num)
                        rewrite_cache[key] = rewritten
                    new_row[col_idx] = rewritten
                new_rows.append(new_row)
        else:
            new_rows.append(row_arr)

    if not new_rows:
        return df.iloc[0:0].copy().reset_index(drop=True)

    return pd.DataFrame(new_rows, columns=columns)


def convert_genotype_to_alt_allele_count(df, samples):
    """Replace genotype strings with alternate-allele counts.

    Parameters
    ----------
    df : pandas.DataFrame
        VCF-derived dataframe containing genotype strings.
    samples : sequence of str
        Names of genotype columns to convert.

    Returns
    -------
    pandas.DataFrame
        Copy of `df` with genotype columns converted to counts or `NaN` for
        missing calls.
    """
    nalt_df = df.copy()
    sample_cols = list(samples)
    if not sample_cols or len(df) == 0:
        return nalt_df.astype({col: "object" for col in sample_cols})

    # Convert via a lookup table over unique genotype values — avoids O(rows*cols)
    # pandas .at[] indexing and repeated string splitting across identical calls.
    raw = df[sample_cols].to_numpy(dtype=object)
    unique_vals = pd.unique(raw.ravel())
    count_map = {val: _count_alt_alleles_value(val) for val in unique_vals}
    mapped = np.fromiter((count_map[v] for v in raw.ravel()), dtype=object, count=raw.size).reshape(raw.shape)

    for j, col in enumerate(sample_cols):
        nalt_df[col] = pd.Series(mapped[:, j], index=nalt_df.index, dtype=object)

    return nalt_df
