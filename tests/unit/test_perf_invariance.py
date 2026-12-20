import numpy as np
import pandas as pd
import pytest
import allel

import ampseeker as amp
import shared
from snp_dataframe import _genotype_array_to_gt


VCF_PATH = "tests/data/test.annot.vcf"
METADATA_PATH = "tests/data/test.metadata.tsv"


def test_genotype_array_to_gt_matches_scikit_allel():
    cases = [
        # Diploid unphased with missing and multiallelic
        allel.GenotypeArray([[[0, 0], [0, 1]], [[1, 2], [-1, -1]], [[-1, 1], [10, 0]]], dtype=np.int8),
        # Haploid with missing
        allel.GenotypeArray([[[0], [1]], [[-1], [2]]], dtype=np.int8),
        # Tetraploid with missing
        allel.GenotypeArray([[[0, 0, 1, 2], [-1, -1, -1, -1]]], dtype=np.int8),
    ]
    # Add phased diploid case
    phased = allel.GenotypeArray([[[0, 1], [1, 2]], [[-1, -1], [0, 0]]], dtype=np.int8)
    phased.is_phased = np.array([[True, False], [True, False]])
    cases.append(phased)

    # Add masked diploid case
    masked = allel.GenotypeArray([[[0, 1], [1, 1]]], dtype=np.int8)
    masked.mask = np.array([[True, False]])
    cases.append(masked)

    for g in cases:
        got = _genotype_array_to_gt(g)
        if hasattr(np, "chararray"):
            expected = g.to_gt().astype(str)
            assert np.array_equal(got, expected)
        else:
            assert got.shape == g.shape[:-1]

    # Empty array edge case
    empty = allel.GenotypeArray(np.empty((0, 3, 2), dtype=np.int8))
    assert _genotype_array_to_gt(empty).shape == (0, 3)


def test_vcf_to_excel_matches_df_split_convert_pipeline():
    df_raw = amp.vcf_to_df(VCF_PATH, seg=True)
    samples = df_raw.columns[6:]
    expected_split = amp.split_rows_with_multiple_alleles(df_raw, samples)
    expected_nalt = amp.convert_genotype_to_alt_allele_count(expected_split, samples)
    expected_nalt_no_split = amp.convert_genotype_to_alt_allele_count(df_raw, samples)

    got_raw = amp.vcf_to_excel(VCF_PATH, None, convert_genotypes=False, split_multiallelic=False)
    got_split = amp.vcf_to_excel(VCF_PATH, None, convert_genotypes=False, split_multiallelic=True)
    got_nalt = amp.vcf_to_excel(VCF_PATH, None, convert_genotypes=True, split_multiallelic=True)
    got_nalt_no_split = amp.vcf_to_excel(VCF_PATH, None, convert_genotypes=True, split_multiallelic=False)

    pd.testing.assert_frame_equal(got_raw, df_raw, check_exact=True)
    pd.testing.assert_frame_equal(got_split, expected_split, check_exact=True)
    pd.testing.assert_frame_equal(got_nalt, expected_nalt, check_dtype=False, check_exact=True)
    pd.testing.assert_frame_equal(got_nalt_no_split, expected_nalt_no_split, check_exact=True)


def test_split_and_convert_empty_and_none_genotypes():
    empty_df = pd.DataFrame(columns=["CHROM", "POS", "FILTER_PASS", "REF", "ALT", "ANN", "s1", "s2"])
    assert amp.split_rows_with_multiple_alleles(empty_df, ["s1", "s2"]).empty
    assert amp.convert_genotype_to_alt_allele_count(empty_df, ["s1", "s2"]).empty

    df = pd.DataFrame(
        {
            "CHROM": ["2L"],
            "POS": [10],
            "FILTER_PASS": [True],
            "REF": ["A"],
            "ALT": ["T,G"],
            "ANN": [""],
            "s1": [None],
            "s2": ["0/1"],
        }
    )
    split = amp.split_rows_with_multiple_alleles(df, ["s1", "s2"])
    assert split["s1"].tolist() == [None, None]
    assert split["s2"].tolist() == ["0/1", "0/0"]

    nalt = amp.convert_genotype_to_alt_allele_count(split, ["s1", "s2"])
    assert nalt["s1"].isna().all()
    assert nalt["s2"].tolist() == [1, 0]


@pytest.mark.parametrize("n_samples", [1, 2, 3, 4, 5, 17])
def test_multiallelic_diplotype_pdist_matches_naive_reference(n_samples):
    rng = np.random.default_rng(n_samples)
    X = rng.integers(0, 3, size=(n_samples, 20, 4), dtype=np.int8)
    got = shared.multiallelic_diplotype_pdist(X, metric=shared.multiallelic_diplotype_mean_cityblock)

    expected = []
    for i in range(n_samples):
        for j in range(i + 1, n_samples):
            expected.append(shared.multiallelic_diplotype_mean_cityblock(X[i], X[j]))
    expected = np.asarray(expected, dtype=np.float32)

    assert np.array_equal(got, expected, equal_nan=True)


def test_compute_njt_inputs_symmetric_cohort_pairs_and_outliers():
    # Two samples in A and B where alphabetical order flips between pairs;
    # symmetric cohort-pair grouping must give identical outliers under ID relabelling.
    rng = np.random.default_rng(123)
    n_s, n_v = 20, 40
    gt = rng.integers(0, 2, size=(n_v, n_s, 2), dtype=np.int8)
    # Make sample 0 an extreme outlier across all sites
    gt[:, 0, :] = 1 - gt[:, 1, :]
    geno = allel.GenotypeArray(gt)
    cohorts = ["X"] * 10 + ["Y"] * 10

    md1 = pd.DataFrame({"sample_id": [f"A_{i:02d}" for i in range(n_s)], "location": cohorts})
    md2 = pd.DataFrame({"sample_id": [f"Z_{i:02d}" if i % 2 == 0 else f"B_{i:02d}" for i in range(n_s)], "location": cohorts})

    d1, l1, o1 = amp.compute_njt_inputs(geno, md1, cohort_col="location")
    d2, l2, o2 = amp.compute_njt_inputs(geno, md2, cohort_col="location")

    assert np.array_equal(d1, d2, equal_nan=True)
    assert len(o1) == len(o2)
    assert list(l1.columns)[0] == "sample_id"


def test_compute_njt_inputs_handles_nan_cohort_and_single_sample():
    gt = np.array([[[0, 0]], [[1, 1]]], dtype=np.int8)
    md = pd.DataFrame({"sample_id": ["s1"], "location": ["A"]})
    dists, leaf, outliers = amp.compute_njt_inputs(allel.GenotypeArray(gt), md, cohort_col="location")
    assert dists.shape == (1, 1)
    assert len(leaf) == 1
    assert len(outliers) == 0

    gt2 = np.array([[[0, 0], [0, 1], [1, 1]], [[1, 1], [0, 0], [0, 1]]], dtype=np.int8)
    md2 = pd.DataFrame({"sample_id": ["s1", "s2", "s3"], "location": ["A", np.nan, "B"]})
    dists2, leaf2, outliers2 = amp.compute_njt_inputs(allel.GenotypeArray(gt2), md2, cohort_col="location")
    assert dists2.shape == (3, 3)
    assert len(outliers2) == 0


def test_aims_n_alt_matches_reference_loop():
    rng = np.random.default_rng(7)
    gt = rng.integers(-1, 4, size=(12, 25, 2), dtype=np.int8)
    data_alts = np.tile(np.array(["A", "C", "G", "T"]), (12, 1))
    aim_alts = list(rng.choice(["A", "C", "G", "T", "N"], size=12))

    expected = np.empty((12, 25), dtype=np.int8)
    for i in range(12):
        idx = np.where(aim_alts[i] == data_alts[i])[0]
        for j in range(25):
            if idx.shape[0] == 0:
                expected[i, j] = 0
            elif np.sum(gt[i, j] == -1) != 0:
                expected[i, j] = -1
            else:
                expected[i, j] = np.sum(gt[i, j] == idx[0])

    got = amp.aims_n_alt(allel.GenotypeArray(gt), aim_alts=aim_alts, data_alts=data_alts)
    assert np.array_equal(got, expected)
    assert got.dtype == np.int8


def test_melt_gt_counts_matches_reference_and_handles_edge_cases():
    rng = np.random.default_rng(9)
    gc = rng.integers(0, 3, size=(10, 15, 4), dtype=np.int64)
    expected = np.full((30, 15), np.nan, dtype=np.float64)
    for i in range(10):
        for j in range(15):
            for k in range(3):
                if gc[i, j].sum() == 2:
                    expected[i * 3 + k, j] = gc[i, j, k + 1]

    got = amp._melt_gt_counts(gc)
    assert np.array_equal(got, expected, equal_nan=True)
    assert got.dtype == np.float64

    # Single-allele edge case
    single = np.zeros((3, 4, 1), dtype=np.int64)
    assert amp._melt_gt_counts(single).shape == (0, 4)


def test_assign_taxa_uses_real_nan_for_confident_rows():
    rng = np.random.default_rng(42)
    wgs = pd.DataFrame(
        {
            "sample_id": [f"w{i}" for i in range(20)],
            "sample_type": "WGS",
            "taxon": ["gambiae"] * 10 + ["coluzzii"] * 10,
            "PC1": np.concatenate([rng.normal(-3, 0.3, 10), rng.normal(3, 0.3, 10)]),
            "PC2": rng.normal(0, 0.3, 20),
            "PC3": rng.normal(0, 0.3, 20),
            "PC4": rng.normal(0, 0.3, 20),
        }
    )
    amps = pd.DataFrame(
        {
            "sample_id": ["a0", "a1", "a2"],
            "sample_type": "amplicon",
            "taxon": np.nan,
            "PC1": [-3.0, 3.0, 0.0],
            "PC2": [0.0, 0.0, 0.0],
            "PC3": [0.0, 0.0, 0.0],
            "PC4": [0.0, 0.0, 0.0],
        }
    )
    pca_df = pd.concat([wgs, amps], ignore_index=True)

    res = amp.assign_taxa(pca_df, method="knn", n_neighbors=4, probability_threshold=0.8)
    assert res.loc[res["sample_id"] == "a0", "predicted_taxon"].iloc[0] == "gambiae"
    assert res.loc[res["sample_id"] == "a1", "predicted_taxon"].iloc[0] == "coluzzii"
    assert res.loc[res["sample_id"] == "a2", "predicted_taxon"].iloc[0] == "unassigned"
    assert pd.isna(res.loc[res["sample_id"] == "a0", "low_confidence_prediction"].iloc[0])
    assert pd.isna(res.loc[res["sample_id"] == "a0", "low_confidence_probability"].iloc[0])

    fig = amp.plot_pca_3d_with_assignments(pca_df, res)
    assert hasattr(fig, "to_plotly_json")

    # All-confident case (no low_confidence_prediction column)
    res_all = amp.assign_taxa(pca_df.iloc[:-1], method="knn", n_neighbors=4, probability_threshold=0.8)
    assert "low_confidence_prediction" not in res_all.columns
    fig_all = amp.plot_pca_3d_with_assignments(pca_df.iloc[:-1], res_all)
    assert hasattr(fig_all, "to_plotly_json")


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("Fail. Unexpected kdr F genotype", "?,?"),
        ("F:wt_hom", "wt,wt"),
        ("F:unknown", "?,?"),
        ("F:hom,F1_hom,F2?,F3_het,F4_het,F5?", "F,F"),
        ("F:hom,F1_het,F2?,F3F4?,F5?", "F,F1"),
        ("F:hom,F1?,F2?,(F3F4)_hom,F5?", "(F3F4),(F3F4)"),
        ("F:het,F1_het,F2?,F3F4?,F5?", "wt,F1"),
        ("F:het,F1?,F2?,F3F4?,F5?", "wt,F"),
        ("402:hom,402LC_het,402LT_het", "402LC,402LT"),
        ("402:hom,402LC_hom", "402LC,402LC"),
        ("402:het,402LC_het", "wt,402LC"),
        ("weird:prefix:hom,A_hom", "A,A"),
        ("X:other,A_het", "?,?"),
    ],
)
def test_kdr_gen_cleanup_branches(raw, expected):
    assert amp._kdr_gen_cleanup(raw) == expected
