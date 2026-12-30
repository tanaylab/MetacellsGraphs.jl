"""
Draw the figures worth looking at of a metacells repository.

This sits between [`SomeGraphs`](https://github.com/tanaylab/SomeGraphs.jl), which draws heatmaps, scatters, bars and
distributions from arrays and knows nothing of metacells, and [`Metacells`](https://github.com/tanaylab/Metacells.jl),
which computes what a metacells repository holds and draws nothing. A figure here reads a repository through
`DataAxesFormats`, names its properties as `Metacells` does, and draws with `SomeGraphs`.

It does the arithmetic a figure needs and keeps the result in the figure: means, quantiles, normalizations, a fold
factor from a median, the order a clustered heatmap is drawn in. Some figures also read a sharpened repository together
with its base repository, to show what the sharpening changed. What it does not do is produce data the repository should
have held - if a number is worth storing, it belongs in a computation in `Metacells`, and nothing here writes to a
repository.

The figures are meant to be asked for from a notebook: a call takes a repository and a few names and returns a figure,
writes no files, and needs no output directory.

The included modules are:

![](assets/modules.svg)
"""
module MetacellsGraphs

using DataAxesFormats
using Metacells
using Reexport
using SomeGraphs
using TanayLabUtilities

include("../vendored/MetacellsGraphsSchema.jl")
@reexport using .MetacellsGraphsSchema

include("data_sources.jl")
@reexport using .DataSources

include("template_bodies.jl")

include("scatter_graphs.jl")
@reexport using .ScatterGraphs

include("heatmap_graphs.jl")
@reexport using .HeatmapGraphs

include("bar_graphs.jl")
@reexport using .BarGraphs

include("workloads.jl")

end  # module
