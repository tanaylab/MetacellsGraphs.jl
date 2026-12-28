# Daf Data Sources

The gets and fills of a `daf` repository. They hand the data to the puts of [Data Sources](data_sources.md) and to the
generic puts of [`SomeGraphs.Sources`](@extref SomeGraphs SomeGraphs.Sources).

## Generic

These fill the data half of any role from a `daf` query. A specific data source uses them under the hood and adds only
how to show the result.

### Axis Names

```@docs
MetacellsGraphs.DataSources.daf_fill_axis_names_data!
MetacellsGraphs.DataSources.daf_get_axis_entries_vector
```

### Axis Vectors

```@docs
MetacellsGraphs.DataSources.daf_fill_axis_vector_data!
MetacellsGraphs.DataSources.daf_get_axis_vector
```

### Axes Names

```@docs
MetacellsGraphs.DataSources.daf_fill_axes_names_data!
```

### Axes Matrices

```@docs
MetacellsGraphs.DataSources.daf_fill_axes_matrix_data!
MetacellsGraphs.DataSources.daf_get_axes_matrix
```

## Display Buckets

```@docs
MetacellsGraphs.DataSources.daf_get_size_vector
MetacellsGraphs.DataSources.daf_fill_size!
MetacellsGraphs.DataSources.daf_get_correlation_vector
MetacellsGraphs.DataSources.daf_fill_correlation!
MetacellsGraphs.DataSources.daf_get_boolean_vector
MetacellsGraphs.DataSources.daf_fill_boolean!
MetacellsGraphs.DataSources.daf_get_category_vector
MetacellsGraphs.DataSources.daf_fill_category!
MetacellsGraphs.DataSources.daf_get_category_colors
```

## Gene Expression

### Gene Expression Vectors

```@docs
MetacellsGraphs.DataSources.daf_fill_gene_expression!
MetacellsGraphs.DataSources.daf_get_gene_expression_vector
```

### Gene Expression Matrices

```@docs
MetacellsGraphs.DataSources.daf_fill_genes_expression_matrix!
MetacellsGraphs.DataSources.daf_get_genes_expression_matrix
```

### Gene Fold Matrices

```@docs
MetacellsGraphs.DataSources.daf_fill_genes_fold_matrix!
MetacellsGraphs.DataSources.daf_get_genes_fold_matrix
MetacellsGraphs.DataSources.daf_get_is_significant_gene_vector
```

### Pooled Gene Expression

```@docs
MetacellsGraphs.DataSources.daf_fill_pooled_fraction!
MetacellsGraphs.DataSources.daf_get_pooled_fraction_vector
```

## Differential Expression

```@docs
MetacellsGraphs.DataSources.daf_get_differential_expression_report
```

## Gene Correlations

```@docs
MetacellsGraphs.DataSources.daf_fill_gene_correlation!
MetacellsGraphs.DataSources.daf_get_gene_correlation_vector
MetacellsGraphs.DataSources.daf_get_gene_is_correlated_vector
MetacellsGraphs.DataSources.daf_fill_correlation_between_cells_and_punctuated_metacells!
MetacellsGraphs.DataSources.daf_get_correlation_between_cells_and_punctuated_metacells_vector
MetacellsGraphs.DataSources.daf_fill_correlation_between_cells_and_projected_punctuated_metacells!
MetacellsGraphs.DataSources.daf_get_correlation_between_cells_and_projected_punctuated_metacells_vector
MetacellsGraphs.DataSources.daf_fill_correlation_between_cells_and_projected_metacells!
MetacellsGraphs.DataSources.daf_get_correlation_between_cells_and_projected_metacells_vector
```

## UMAP Coordinates

```@docs
MetacellsGraphs.DataSources.daf_fill_umap!
MetacellsGraphs.DataSources.daf_get_umap_vector
```

## Gene Selection

These pick which genes a graph shows, to pass as the `genes` of another data source.

```@docs
MetacellsGraphs.DataSources.daf_get_top_marker_gene_indices
MetacellsGraphs.DataSources.daf_get_top_marker_gene_names
MetacellsGraphs.DataSources.daf_get_skeleton_gene_indices
MetacellsGraphs.DataSources.daf_get_skeleton_gene_names
MetacellsGraphs.DataSources.daf_get_pertinent_marker_gene_indices
MetacellsGraphs.DataSources.daf_get_pertinent_marker_gene_names
MetacellsGraphs.DataSources.daf_get_most_correlated_gene_indices
MetacellsGraphs.DataSources.daf_get_most_correlated_gene_names
MetacellsGraphs.DataSources.daf_get_gene_markers_correlation_vector
```

## Entry Masks

These pick which entries of an axis a graph shows, and return a Boolean mask over the whole axis, to pass as the
`entries` of another data source. Masks combine by `.&`.

```@docs
MetacellsGraphs.DataSources.daf_get_is_in_categories_vector
MetacellsGraphs.DataSources.daf_get_is_in_neighborhood_vector
MetacellsGraphs.DataSources.daf_get_is_in_environment_vector
```

## Counts

### Total UMIs

```@docs
MetacellsGraphs.DataSources.daf_fill_total_UMIs!
MetacellsGraphs.DataSources.daf_get_total_UMIs_vector
```

### Cells and Metacells

```@docs
MetacellsGraphs.DataSources.daf_fill_n_cells!
MetacellsGraphs.DataSources.daf_get_n_cells_vector
MetacellsGraphs.DataSources.daf_fill_n_metacells!
MetacellsGraphs.DataSources.daf_get_n_metacells_vector
```

### Means

```@docs
MetacellsGraphs.DataSources.daf_fill_mean_cells_per_metacell!
MetacellsGraphs.DataSources.daf_get_mean_cells_per_metacell_vector
MetacellsGraphs.DataSources.daf_fill_mean_total_UMIs_per_metacell!
MetacellsGraphs.DataSources.daf_get_mean_total_UMIs_per_metacell_vector
MetacellsGraphs.DataSources.daf_fill_mean_total_UMIs_per_cell!
MetacellsGraphs.DataSources.daf_get_mean_total_UMIs_per_cell_vector
```

### Pooled UMIs

```@docs
MetacellsGraphs.DataSources.daf_fill_pooled_UMIs!
MetacellsGraphs.DataSources.daf_get_pooled_UMIs_vector
```

## Blocks

```@docs
MetacellsGraphs.DataSources.daf_fill_block!
MetacellsGraphs.DataSources.daf_get_block_vector
MetacellsGraphs.DataSources.daf_get_block_colors
```

## Global Flow Order

```@docs
MetacellsGraphs.DataSources.daf_fill_global_flow_order!
MetacellsGraphs.DataSources.daf_get_global_flow_order_vector
```

## Types

```@docs
MetacellsGraphs.DataSources.daf_get_default_type
MetacellsGraphs.DataSources.daf_fill_type!
MetacellsGraphs.DataSources.daf_get_type_vector
MetacellsGraphs.DataSources.daf_get_type_colors
MetacellsGraphs.DataSources.daf_get_type_axes
MetacellsGraphs.DataSources.daf_get_type_group_axes
MetacellsGraphs.DataSources.daf_fill_focused_type!
MetacellsGraphs.DataSources.daf_get_focused_type_vector
MetacellsGraphs.DataSources.daf_get_focused_type_colors
```

## Gene Flags

```@docs
MetacellsGraphs.DataSources.daf_fill_is_lateral!
MetacellsGraphs.DataSources.daf_get_is_lateral_vector
MetacellsGraphs.DataSources.daf_fill_is_marker!
MetacellsGraphs.DataSources.daf_get_is_marker_vector
MetacellsGraphs.DataSources.daf_get_is_pertinent_marker_vector
MetacellsGraphs.DataSources.daf_fill_is_transcription_factor!
MetacellsGraphs.DataSources.daf_get_is_transcription_factor_vector
MetacellsGraphs.DataSources.daf_fill_is_regulator!
MetacellsGraphs.DataSources.daf_get_is_regulator_vector
MetacellsGraphs.DataSources.daf_fill_is_forbidden!
MetacellsGraphs.DataSources.daf_get_is_forbidden_vector
MetacellsGraphs.DataSources.daf_fill_is_skeleton!
MetacellsGraphs.DataSources.daf_get_is_skeleton_vector
MetacellsGraphs.DataSources.daf_fill_is_correlated_with_skeleton!
MetacellsGraphs.DataSources.daf_get_is_correlated_with_skeleton_vector
MetacellsGraphs.DataSources.daf_fill_is_mitochondrial!
MetacellsGraphs.DataSources.daf_get_is_mitochondrial_vector
MetacellsGraphs.DataSources.daf_fill_is_ribosomal!
MetacellsGraphs.DataSources.daf_get_is_ribosomal_vector
MetacellsGraphs.DataSources.daf_fill_is_excluded!
MetacellsGraphs.DataSources.daf_get_is_excluded_vector
```

## Low Level Functions

```@docs
MetacellsGraphs.DataSources.daf_get_vector_query
MetacellsGraphs.DataSources.daf_get_matrix_query
```

## Index

```@index
Pages = ["daf_data_sources.md"]
```
