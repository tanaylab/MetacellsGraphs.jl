# The workload cases which still compile, until the workload covers them; it shrinks to empty. A compile shows under the
# first case which needs it, so covering one may move a gap to a later case. The test fails if a case here stops
# compiling, so it must then be removed.
const KNOWN_COMPILE_GAPS = Set{String}([
    # Opening the repository compiles `open_workload_variant` itself.
    "is_marker_vector",
    # DataAxesFormats' `write_through_cache`, for a cached scalar of a read-only chain.
    "type_group_axes",
    # DataAxesFormats' `has_matrix` with `relayout`, and the construction of a `Vector{String}`.
    "gene_gene.metacell.build",
    # Base methods on a `Dict{Symbol, Any}` and on string views, from SomeGraphs' rendering.
    "gene_gene.metacell.json",
    # `length` of a `Vector{Float32}`.
    "differential_expression_report_of_UMIs.metacell",
    # `setindex!` of a row of a `Matrix{Float32}`.
    "genes_heatmap.metacell.build",
    # Broadcasts of `log2` on a `Matrix{Float32}`, and `unsafe_write` on an `IOBuffer`.
    "genes_heatmap.metacell.json",
    # Comparisons and conversions of string views.
    "gene_gene.metacell.focused_type.focused_type",
    # LoopVectorization code, some of it cached and then invalidated (`# recompile`).
    "gene_gene.metacell.focused_type.json",
])

# The packages each import order loads before `MetacellsGraphs`. A user may load `MetacellsGraphs` alone, or the
# packages of its stack first, from the lowest up. Each order loads different code before the package, so each may
# invalidate different compiled code.
const PACKAGES_LOADED_FIRST_PER_IMPORT_ORDER =
    Dict("top_first" => String[], "lowest_first" => ["TanayLabUtilities", "DataAxesFormats", "Metacells", "SomeGraphs"])

nested_test("workloads") do
    nested_test("run_workload") do
        @test MetacellsGraphs.Workloads.run_workload() === nothing
    end

    # Only the canary compiles in a fresh process, which loads the package as a user does (and the known gaps, until
    # the workload covers them).
    nested_test("compiles") do
        for (import_order, packages_loaded_first) in PACKAGES_LOADED_FIRST_PER_IMPORT_ORDER
            nested_test(import_order) do
                mktempdir() do directory
                    trace = joinpath(directory, "trace.jl")
                    julia = Base.julia_cmd().exec[1]
                    package = dirname(@__DIR__)
                    executor = joinpath(@__DIR__, "compile_executor.jl")
                    # Debug logging compiles code a user's session doesn't, so it is off, as for a user.
                    flags = `--project=$(package) --startup-file=no --threads=4 --trace-compile=$(trace)`
                    arguments = `$(directory) $(trace) $(packages_loaded_first)`
                    output = read(addenv(`$(julia) $(flags) $(executor) $(arguments)`, "JULIA_DEBUG" => ""), String)
                    raised = Set{String}(split(line)[2] for line in split(output, "\n") if startswith(line, "RAISED "))
                    new_gaps = sort!(collect(setdiff(raised, KNOWN_COMPILE_GAPS, ["canary"])))
                    covered_gaps = sort!(collect(setdiff(KNOWN_COMPILE_GAPS, raised)))
                    if !("canary" in raised) || !isempty(new_gaps)
                        print(output)
                    end
                    @test "canary" in raised
                    @test new_gaps == String[]
                    @test covered_gaps == String[]
                    return nothing
                end
            end
        end
    end
end
