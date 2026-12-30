# Data Sources

```@docs
MetacellsGraphs.DataSources
```

The gets and fills of each kind are on its own page: [Daf Data Sources](daf_data_sources.md), [Sharpened Data
Sources](sharpened_data_sources.md) and [Gene Report Data Sources](gene_report_data_sources.md). This page holds the
puts and the constants, which every kind shares.

## Display Buckets

Properties fall into a few buckets by how they are shown. Each bucket has one configuration function, and the data
source of each property uses the function of its bucket.

Most buckets also have a put, which shows values already fetched. Each kind has generic data sources of the buckets,
taking the name of a property: a get, which fetches it, and a fill, which fetches and shows it (e.g.
[`daf_fill_size!`](@ref)). The data sources of the stored properties of each bucket (e.g.
[`daf_fill_n_cells!`](@ref)) are generated from a table. Each fetches with its own get, and shows the values with the
put of its bucket.

```@docs
MetacellsGraphs.DataSources.put_size_configuration!
MetacellsGraphs.DataSources.put_size_values!
MetacellsGraphs.DataSources.SIZE_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.put_fixed_size_configuration!
MetacellsGraphs.DataSources.GENE_POINT_SIZE_FOR_GRAPHS
MetacellsGraphs.DataSources.METACELL_POINT_SIZE_FOR_GRAPHS
MetacellsGraphs.DataSources.BLOCK_POINT_SIZE_FOR_GRAPHS
MetacellsGraphs.DataSources.put_expression_level_configuration!
MetacellsGraphs.DataSources.GENE_FRACTION_REGULARIZATION_FOR_GRAPHS
MetacellsGraphs.DataSources.MAXIMUM_GENE_FRACTION_FOR_GRAPHS
MetacellsGraphs.DataSources.EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.put_fold_configuration!
MetacellsGraphs.DataSources.MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS
MetacellsGraphs.DataSources.SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS
MetacellsGraphs.DataSources.MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS
MetacellsGraphs.DataSources.SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS
MetacellsGraphs.DataSources.FOLD_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.put_correlation_configuration!
MetacellsGraphs.DataSources.put_correlation_values!
MetacellsGraphs.DataSources.CORRELATION_HOVER_FORMAT_FOR_GRAPHS
MetacellsGraphs.DataSources.put_boolean_configuration!
MetacellsGraphs.DataSources.put_boolean_values!
MetacellsGraphs.DataSources.put_category_configuration!
MetacellsGraphs.DataSources.put_category_values!
MetacellsGraphs.DataSources.put_coordinates_configuration!
```

## UMAP Coordinates

```@docs
MetacellsGraphs.DataSources.put_umap_data!
```

## Differential Expression

```@docs
MetacellsGraphs.DataSources.get_differential_expression_report_of_UMIs
```

## Gene Selection

```@docs
MetacellsGraphs.DataSources.TOP_MARKERS_COUNT_FOR_GRAPHS
MetacellsGraphs.DataSources.MOST_CORRELATED_GENES_COUNT_FOR_GRAPHS
```

## Index

```@index
Pages = ["data_sources.md"]
```
