import allel
import numba
import numpy as np
import pandas as pd
import plotly.express as px
from sklearn.neighbors import KNeighborsClassifier

def aims_n_alt(gt, aim_alts, data_alts):
    """Count target AIM alternate alleles for each sample and site.

    Parameters
    ----------
    gt : numpy.ndarray
        Genotype calls with shape `(n_sites, n_samples, ploidy)`.
    aim_alts : numpy.ndarray
        Alternate alleles expected for the AIM panel.
    data_alts : numpy.ndarray
        Alternate alleles observed in the loaded genotype data.

    Returns
    -------
    numpy.ndarray
        Integer array of alternate-allele counts, with `-1` for missing calls.
    """
    gt_arr = np.asarray(gt)
    data_alts_arr = np.asarray(data_alts)
    aim_alts_arr = np.asarray(aim_alts)[:, None]

    matches = data_alts_arr == aim_alts_arr
    has_match = matches.any(axis=1)
    tagsnp_idx = matches.argmax(axis=1)

    has_missing = (gt_arr == -1).any(axis=2)
    tag_counts = (gt_arr == tagsnp_idx[:, None, None]).sum(axis=2)

    aim_n_alt = np.where(has_match[:, None], np.where(has_missing, -1, tag_counts), 0)
    return aim_n_alt.astype(np.int8)

def pca_all_samples(gn_wgs, gn_amp, df_wgs_samples, df_amp_samples, n_components=6, cohort_cols='sample_id'):
    """Run PCA on combined WGS and amplicon samples.

    Parameters
    ----------
    gn_wgs : allel.GenotypeArray
        Genotypes for reference samples with known taxa.
    gn_amp : allel.GenotypeArray
        Genotypes for amplicon samples to classify.
    df_wgs_samples : pandas.DataFrame
        Metadata for reference samples, including a `taxon` column.
    df_amp_samples : pandas.DataFrame
        Metadata for amplicon samples.
    n_components : int, default=6
        Number of principal components to compute.
    cohort_cols : str, default="sample_id"
        Comma-separated metadata columns to retain from the amplicon samples.

    Returns
    -------
    pandas.DataFrame
        Combined metadata and PCA coordinates for all samples.
    """
    # Create metadata for amplicon samples
    df_amp_samples = df_amp_samples.assign(sample_type='amplicon')
    
    # Add sample type to WGS metadata
    df_wgs_samples = df_wgs_samples.copy()
    df_wgs_samples = df_wgs_samples.assign(sample_type='WGS')
    # Combine metadata
    df_all_samples = pd.concat([df_wgs_samples.reset_index(), df_amp_samples[['sample_id', 'sample_type'] + cohort_cols.split(",")]], ignore_index=True)
    
    # Combine genotype data
    print(f"Combining {gn_wgs.shape[1]} WGS samples and {gn_amp.shape[1]} amplicon samples")
    combined_geno = allel.GenotypeArray(np.concatenate([gn_wgs[:], gn_amp[:]], axis=1))
    
    # Perform PCA
    print("Performing PCA on combined data")
    gn_alt = combined_geno.to_n_alt()
    print("Removing any invariant sites")
    loc_var = np.any(gn_alt != gn_alt[:, 0, np.newaxis], axis=1)
    gn_var = np.compress(loc_var, gn_alt, axis=0)
    
    print(f"Running PCA with {gn_var.shape[0]} variable sites and {gn_var.shape[1]} samples")
    coords, model = allel.pca(gn_var, n_components=n_components)
    
    # Flip axes back so PC1 is same orientation in each window
    for i in range(n_components):
        c = coords[:, i]
        if np.abs(c.min()) > np.abs(c.max()):
            coords[:, i] = c * -1
    
    # Create PCA DataFrame
    pca_df = pd.DataFrame(coords)
    pca_df.columns = [f"PC{pc+1}" for pc in range(n_components)]
    pca_df = pd.concat([df_all_samples.reset_index(drop=True), pca_df], axis=1)
    
    print("PCA completed successfully")
    return pca_df

def assign_taxa(pca_df, method='knn', n_neighbors=5, probability_threshold=0.8, **kwargs):
    """Assign taxa to amplicon samples from PCA coordinates.

    Parameters
    ----------
    pca_df : pandas.DataFrame
        Dataframe containing PCA coordinates, taxa, and sample types.
    method : {"knn", "svm"}, default="knn"
        Classification method used for assignment.
    n_neighbors : int, default=5
        Number of neighbours for KNN classification.
    probability_threshold : float, default=0.8
        Minimum class probability required for a confident assignment.
    **kwargs
        Additional keyword arguments passed to the chosen classifier.

    Returns
    -------
    pandas.DataFrame
        Assignment table for amplicon samples including predicted taxon and
        confidence values.
    """
    from sklearn.svm import SVC
    
    # Separate training (WGS) and test (amplicon) data
    wgs_samples = pca_df[pca_df['sample_type'] == 'WGS']
    amp_samples = pca_df[pca_df['sample_type'] == 'amplicon']
    
    print(f"Training data: {len(wgs_samples)} WGS samples")
    print(f"Test data: {len(amp_samples)} amplicon samples")
    
    # Extract features for training (PC1-4)
    pc_features = ['PC1', 'PC2', 'PC3', 'PC4']
    X_train = wgs_samples[pc_features].values
    y_train = wgs_samples['taxon'].values
    
    # Extract features for testing
    X_test = amp_samples[pc_features].values
    
    # Initialize classifier based on method
    if method.lower() == 'knn':
        print(f"Training KNN classifier with {n_neighbors} neighbors")
        classifier = KNeighborsClassifier(n_neighbors=n_neighbors, **kwargs)
    elif method.lower() == 'svm':
        print("Training SVM classifier")
        # Ensure probability=True for SVM to get prediction probabilities
        svm_kwargs = {'probability': True}
        svm_kwargs.update(kwargs)
        classifier = SVC(**svm_kwargs)
    else:
        raise ValueError(f"Unsupported method: {method}. Choose 'knn' or 'svm'")
    
    # Train classifier
    classifier.fit(X_train, y_train)
    
    # Predict taxa
    predictions = classifier.predict(X_test)
    probabilities = classifier.predict_proba(X_test)
    max_probs = np.max(probabilities, axis=1)
    
    # Create assignment DataFrame
    assignment_df = amp_samples[['sample_id']].copy()
    
    # Apply probability threshold for assignment
    confident = max_probs >= probability_threshold
    assignment_df['predicted_taxon'] = np.where(confident, predictions, 'unassigned')
    assignment_df['probability'] = np.where(confident, max_probs, 0.0)
    assignment_df['classifier'] = method.lower()

    if not confident.all():
        low_mask = ~confident
        assignment_df.loc[low_mask, 'low_confidence_prediction'] = predictions[low_mask]
        assignment_df.loc[low_mask, 'low_confidence_probability'] = max_probs[low_mask]
    
    # Count assignments
    assigned_count = sum(assignment_df['predicted_taxon'] != 'unassigned')
    print(f"Assigned {assigned_count} out of {len(amp_samples)} samples with confidence ≥ {probability_threshold}")
    
    if assigned_count < len(amp_samples):
        print(f"{len(amp_samples) - assigned_count} samples were below the confidence threshold")
    
    # Print summary of assignments
    print("\nTaxon assignment summary:")
    print(assignment_df['predicted_taxon'].value_counts())
    
    return assignment_df

def plot_pca_3d_with_assignments(pca_df, assignment_df, title="PCA with Taxon Assignments", 
                              height=800, width=800):
    """Plot PCA coordinates together with predicted taxon assignments.

    Parameters
    ----------
    pca_df : pandas.DataFrame
        Dataframe with PCA coordinates and sample metadata.
    assignment_df : pandas.DataFrame
        Predicted taxon assignments for amplicon samples.
    title : str, default="PCA with Taxon Assignments"
        Figure title.
    height : int, default=800
        Figure height in pixels.
    width : int, default=800
        Figure width in pixels.

    Returns
    -------
    plotly.graph_objects.Figure
        Interactive 3D scatter plot annotated with assignment status.
    """
    import plotly.graph_objects as go
    
    # Create a copy of the PCA DataFrame for visualization
    plot_df = pca_df.copy()
    
    # Index assignment table once for O(1) lookups instead of repeated scans
    assign_by_id = assignment_df.drop_duplicates('sample_id', keep='first').set_index('sample_id')
    is_amp = plot_df['sample_type'] == 'amplicon'
    mapped_pred = plot_df.loc[is_amp, 'sample_id'].map(assign_by_id['predicted_taxon'])
    display_amp = np.where(
        mapped_pred.isna(),
        np.nan,
        np.where(mapped_pred == 'unassigned', 'unassigned', mapped_pred.astype(str) + " (predicted)"),
    )
    plot_df.loc[is_amp, 'display_taxon'] = display_amp
    
    # For WGS samples, use the known taxon but add a "reference" label
    plot_df.loc[plot_df['sample_type'] == 'WGS', 'display_taxon'] = plot_df.loc[plot_df['sample_type'] == 'WGS', 'taxon'] + " (VObs reference)"
    
    # Split the data by sample type for different marker styles
    wgs_samples = plot_df[plot_df['sample_type'] == 'WGS']
    amp_samples = plot_df[plot_df['sample_type'] == 'amplicon']
    
    # Create an empty figure
    fig = go.Figure()
    
    # Add reference (WGS) samples - use circles
    for taxon in wgs_samples['display_taxon'].unique():
        subset = wgs_samples[wgs_samples['display_taxon'] == taxon]
        fig.add_trace(go.Scatter3d(
            x=subset['PC1'],
            y=subset['PC2'],
            z=subset['PC3'],
            mode='markers',
            marker=dict(
                size=5,
                symbol='circle',
                opacity=0.7
            ),
            name=taxon,
            hovertemplate="<b>%{text}</b><br>PC1: %{x:.2f}<br>PC2: %{y:.2f}<br>PC3: %{z:.2f}<br>Sample Type: Reference<br>Taxon: " + taxon.replace(" (reference)", "") + "<extra></extra>",
            text=subset['sample_id']
        ))
    
    # Add amplicon samples - use diamonds/cross for greater visibility
    for taxon in amp_samples['display_taxon'].unique():
        subset = amp_samples[amp_samples['display_taxon'] == taxon]
        
        # Skip unassigned for a moment
        if taxon == 'unassigned':
            continue
        
        # For assigned samples, display probability
        probs = [f"{p:.2f}" for p in assign_by_id['probability'].reindex(subset['sample_id']).to_numpy()]
        
        fig.add_trace(go.Scatter3d(
            x=subset['PC1'],
            y=subset['PC2'],
            z=subset['PC3'],
            mode='markers',
            marker=dict(
                size=7,
                symbol='diamond',
                opacity=0.9
            ),
            name=taxon,
            hovertemplate="<b>%{text}</b><br>PC1: %{x:.2f}<br>PC2: %{y:.2f}<br>PC3: %{z:.2f}<br>Sample Type: Amplicon<br>Assigned Taxon: " + taxon.replace(" (predicted)", "") + "<br>Probability: %{customdata}<extra></extra>",
            text=subset['sample_id'],
            customdata=probs
        ))
    
    # Add unassigned amplicon samples
    unassigned = amp_samples[amp_samples['display_taxon'] == 'unassigned']
    if len(unassigned) > 0:
        # For unassigned, show low confidence prediction if available
        if 'low_confidence_prediction' in assign_by_id.columns:
            low_rows = assign_by_id[['low_confidence_prediction', 'low_confidence_probability']].reindex(unassigned['sample_id'])
            hover_data = [
                f"{pred} ({prob:.2f})" if pd.notna(pred) else "No prediction"
                for pred, prob in zip(
                    low_rows['low_confidence_prediction'].tolist(),
                    low_rows['low_confidence_probability'].tolist(),
                )
            ]
        else:
            hover_data = ["No prediction"] * len(unassigned)
        
        fig.add_trace(go.Scatter3d(
            x=unassigned['PC1'],
            y=unassigned['PC2'],
            z=unassigned['PC3'],
            mode='markers',
            marker=dict(
                size=7,
                symbol='x',
                color='gray',
                opacity=0.7
            ),
            name='unassigned',
            hovertemplate="<b>%{text}</b><br>PC1: %{x:.2f}<br>PC2: %{y:.2f}<br>PC3: %{z:.2f}<br>Sample Type: Amplicon<br>Status: Unassigned<br>Low confidence: %{customdata}<extra></extra>",
            text=unassigned['sample_id'],
            customdata=hover_data
        ))
    
    # Improve layout
    fig.update_layout(
        title=title,
        scene=dict(
            xaxis_title='PC1',
            yaxis_title='PC2',
            zaxis_title='PC3'
        ),
        height=height,
        width=width,
        margin=dict(l=0, r=0, b=0, t=40),
        legend_title_text='Taxa'
    )
    
    return fig

def _melt_gt_counts(gt_counts):
    """Flatten genotype allele counts into per-allele rows.

    Parameters
    ----------
    gt_counts : numpy.ndarray
        Genotype allele counts with shape `(n_snps, n_samples, n_alleles)`.

    Returns
    -------
    numpy.ndarray
        Array shaped `(n_snps * (n_alleles - 1), n_samples)` containing
        alternate-allele counts and `NaN` for invalid genotypes.
    """
    n_snps, n_samples, n_alleles = gt_counts.shape
    valid = gt_counts.sum(axis=2) == 2
    melted = np.where(valid[:, :, None], gt_counts[:, :, 1:], np.nan).astype(np.float64, copy=False)
    return melted.transpose(0, 2, 1).reshape(n_snps * (n_alleles - 1), n_samples)

def get_consensus_taxon(row):
    """Return the majority taxon call across multiple assignment methods.

    Parameters
    ----------
    row : pandas.Series
        Row containing `aim_taxon`, `pca_taxon`, and `tree_taxon` fields.

    Returns
    -------
    str
        Consensus taxon when at least two methods agree, otherwise
        `"unassigned"`.
    """
    # Extract the taxon values
    aim_taxon = row['aim_taxon']
    pca_taxon = row['pca_taxon']
    tree_taxon = row['tree_taxon']
    
    # Count occurrences of each taxon
    taxon_counts = {}
    for taxon in [aim_taxon, pca_taxon, tree_taxon]:
        if pd.notna(taxon):  # Skip NaN values
            taxon_counts[taxon] = taxon_counts.get(taxon, 0) + 1
    
    # Find the most common taxon
    max_count = 0
    max_taxon = None
    for taxon, count in taxon_counts.items():
        if count > max_count:
            max_count = count
            max_taxon = taxon
    
    # If at least two columns agree, return that taxon, otherwise 'unassigned'
    if max_count >= 2:
        return max_taxon
    else:
        return 'unassigned'
