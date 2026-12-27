# Gene Report Data Sources

Some graphs show a report computed by `Metacells`, which is a `DataFrame` rather than a property of a `daf` repository.
These fetch from a frame instead, and hand the result to the puts of [Data Sources](data_sources.md).

## Frame Columns

```@docs
MetacellsGraphs.DataSources.gene_report_fill_column_vector_data!
MetacellsGraphs.DataSources.gene_report_fill_column_names_data!
MetacellsGraphs.DataSources.gene_report_fill_column_boolean_annotation!
MetacellsGraphs.DataSources.gene_report_get_column_vector
```

## Module Regulators

```@docs
MetacellsGraphs.DataSources.gene_report_fill_module_regulators_hovers!
MetacellsGraphs.DataSources.gene_report_get_module_regulators_hovers
```

## Index

```@index
Pages = ["gene_report_data_sources.md"]
```
