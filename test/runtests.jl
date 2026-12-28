using MetacellsGraphs

using DataAxesFormats
using DataFrames
using Documenter
using NestedTests
using Random
using SomeGraphs
using SparseArrays
using Test

import SomeGraphs.Common.hover_lines_texts
import SomeGraphs.SchemaConverter.some_graphs_value

# The texts of the hovers of the schema's hover lines, as SomeGraphs shows them.
function schema_hover_lines_texts(hover_lines::AbstractVector)::AbstractArray{String}
    return hover_lines_texts(some_graphs_value(hover_lines))
end

test_prefixes(ARGS)
abort_on_first_failure(true)

Random.seed!(123456)

nested_test("doctests") do
    DocMeta.setdocmeta!(MetacellsGraphs, :DocTestSetup, :(using MetacellsGraphs); recursive = true)
    return doctest(MetacellsGraphs; manual = false)
end

include("data_sources.jl")
include("scatter_graphs.jl")
include("heatmap_graphs.jl")
include("bar_graphs.jl")
include("workloads.jl")

run_nested_tests()
