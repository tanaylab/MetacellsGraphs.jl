using MetacellsGraphs

using DataAxesFormats
using DataFrames
using Documenter
using NestedTests
using Random
using SomeGraphs
using SparseArrays
using Test

import SomeGraphs.Common.JSON
import SomeGraphs.Common.Maybe
import SomeGraphs.Common.hover_lines_texts
import SomeGraphs.SomeGraphsSchema

test_prefixes(ARGS)
abort_on_first_failure(true)

Random.seed!(123456)

nested_test("doctests") do
    DocMeta.setdocmeta!(MetacellsGraphs, :DocTestSetup, :(using MetacellsGraphs); recursive = true)
    return doctest(MetacellsGraphs; manual = false)
end

include("metacells_template.jl")
include("data_sources.jl")
include("scatter_graphs.jl")
include("heatmap_graphs.jl")
include("bar_graphs.jl")
include("workloads.jl")

run_nested_tests()
