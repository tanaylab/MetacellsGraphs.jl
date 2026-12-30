# Data Sources

```@docs
MetacellsGraphs.DataSources
```

The gets and fills of each kind are on its own page: [Daf Data Sources](daf_data_sources.md), [Sharpened Data
Sources](sharpened_data_sources.md) and [Gene Report Data Sources](gene_report_data_sources.md). The puts which show the
values, and the constants which every kind shares, are on [The Template](template.md).

Each kind has generic data sources of the display buckets, taking the name of a property: a get, which fetches it, and a
fill, which fetches and shows it (e.g. [`daf_fill_size!`](@ref)). The data sources of the stored properties of each
bucket (e.g. [`daf_fill_n_cells!`](@ref)) are generated from a table. Each fetches with its own get, and shows the
values with the put of its bucket.

## Differential Expression

```@docs
MetacellsGraphs.DataSources.get_differential_expression_report_of_UMIs
MetacellsGraphs.DataSources.de_report_get_significance_vector
MetacellsGraphs.DataSources.de_report_get_fold_rank_vector
```

## Index

```@index
Pages = ["data_sources.md"]
```
