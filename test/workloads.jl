# The workload cases which still compile, until the workload covers them, each with the exact `precompile(...)` lines of
# the trace it may compile. It shrinks to empty. A compile shows under the first case which needs it, so covering one
# may move a gap to a later case. The test fails if a case compiles a line which isn't listed here. It also fails if a
# listed line no longer compiles. That line must then be removed, and so must a case with no lines left.
const KNOWN_COMPILE_GAPS = Dict{String, Vector{String}}(
    # SomeGraphs' height of a legend, PlotlyBase's rendering, and SomeGraphs' conversion of the schema's values for its
    # layout.
    "gene_gene.metacell.json" => [
        "precompile(Tuple{typeof(Base.setindex!), OrderedCollections.OrderedDict{String, String}, String, String})",
        "precompile(Tuple{typeof(SomeGraphs.SchemaConverter.some_graphs_value), String})",
        "precompile(Tuple{typeof(Base.setindex!), PlotlyBase.GenericTrace{Base.Dict{Symbol, Any}}, " *
        "Array{Base.Missing, 1}, Symbol})",
        "precompile(Tuple{typeof(Base.iterate), Base.Dict{Symbol, Any}})",
        "precompile(Tuple{typeof(Base.iterate), Base.Dict{Symbol, Any}, Int64})",
        "precompile(Tuple{typeof(Base.hashindex), Symbol, Int64})",
        "precompile(Tuple{typeof(Core.kwcall), NamedTuple{(:title, :legend_configuration), " *
        "Tuple{String, SomeGraphs.Common.LegendConfiguration}}, " *
        "typeof(SomeGraphs.Utilities.legend_pixel_height), Int64})",
    ],
    # `length` of a `Vector{Float32}` and of a read-only vector, which the `DataFrame` constructor calls dynamically.
    "differential_expression_report_of_UMIs.metacell" => [
        "precompile(Tuple{typeof(Base.length), Array{Float32, 1}})",
        "precompile(Tuple{typeof(Base.length), SparseArrays.ReadOnly{UInt64, 1, Array{UInt64, 1}}})",
    ],
    # PlotlyBase's `unsafe_write` on an `IOBuffer`, and SomeGraphs' conversion of the schema's values for its layout.
    "genes_heatmap.metacell.json" => [
        "precompile(Tuple{typeof(Base.unsafe_write), Base.GenericIOBuffer{Memory{UInt8}}, Ptr{UInt8}, Int64})",
        "precompile(Tuple{typeof(Base.getindex), OrderedCollections.OrderedDict{String, String}, String})",
    ],
)

# The trace lines which each case compiled, from the `output` of the compile executor: the lines which follow its
# `RAISED <case>` line.
function compiled_lines_per_case(output::AbstractString)::Dict{String, Vector{String}}
    lines_per_case = Dict{String, Vector{String}}()
    case_lines = nothing
    for line in split(output, "\n")
        if startswith(line, "RAISED ")
            case_lines = get!(lines_per_case, String(split(line)[2]), String[])
        elseif startswith(line, "CASE ")
            case_lines = nothing
        elseif case_lines !== nothing && startswith(line, "precompile(")
            push!(case_lines, String(line))
        end
    end
    return lines_per_case
end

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
                    # Debug logging compiles code a user's session doesn't, so it is off, as for a user. The compile
                    # report of `METACELLS_TRACE_COMPILE` needs a trace with timing, which this one isn't, so it is off
                    # too.
                    flags = `--project=$(package) --startup-file=no --threads=4 --trace-compile=$(trace)`
                    arguments = `$(directory) $(trace) $(packages_loaded_first)`
                    environment = ("JULIA_DEBUG" => "", "METACELLS_TRACE_COMPILE" => nothing)
                    output = read(addenv(`$(julia) $(flags) $(executor) $(arguments)`, environment...), String)
                    lines_per_case = compiled_lines_per_case(output)
                    unlisted_lines = sort!([
                        "$(case_name): $(line)" for (case_name, lines) in lines_per_case for line in lines if
                        case_name != "canary" && !(line in get(KNOWN_COMPILE_GAPS, case_name, String[]))
                    ])
                    uncompiled_lines = sort!([
                        "$(case_name): $(line)" for (case_name, lines) in KNOWN_COMPILE_GAPS for
                        line in lines if !(line in get(lines_per_case, case_name, String[]))
                    ])
                    if !haskey(lines_per_case, "canary") || !isempty(unlisted_lines)
                        print(output)
                    end
                    @test haskey(lines_per_case, "canary")
                    @test unlisted_lines == String[]
                    @test uncompiled_lines == String[]
                    return nothing
                end
            end
        end
    end
end
