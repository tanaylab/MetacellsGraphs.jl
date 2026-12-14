# Run the compile test's cases (the workload's `WORKLOAD_CASES`, then the canary) in a fresh process, as
# `julia --project=<package> --trace-compile=<trace> test/compile_executor.jl <directory> <trace> [<package>...]`. The
# packages given after the `trace` are loaded first, in their order, and `MetacellsGraphs` after them. Each case reads
# its variant of the repository, which is written in the `directory` and opened when its first case runs. When anything
# compiles during a step (the `trace` grows), this prints `RAISED <case> <step>` (the step is `open` or `call`), then
# the new lines of the trace. It first prints `CACHE <path>`, the compiled cache of the package it loaded.

for package_name in ARGS[3:end]
    Core.eval(Main, :(using $(Symbol(package_name))))
end

using DataAxesFormats
using MetacellsGraphs

import MetacellsGraphs.Workloads.WORKLOAD_CASES
import MetacellsGraphs.Workloads.WorkloadCase
import MetacellsGraphs.Workloads.open_workload_variant
import MetacellsGraphs.Workloads.write_workload_variant

# A vector type which only this test defines, so no workload can cover it.
struct CanaryVector <: AbstractVector{Float32}
    vector::Vector{Float32}
end

function Base.size(canary::CanaryVector)::Tuple{Int}
    return size(canary.vector)
end

function Base.getindex(canary::CanaryVector, index::Int)::Float32
    return canary.vector[index]
end

# The case which must always compile: a public function given a `CanaryVector`.
const CANARY = WorkloadCase(
    "canary",
    "dense_UMIs",
    _ -> get_differential_expression_report_of_UMIs(;
        gene_names = ["A", "B", "C"],
        x_UMIs_per_gene = CanaryVector(Float32[10, 20, 30]),
        y_UMIs_per_gene = CanaryVector(Float32[30, 20, 10]),
        x_total_UMIs = 1000,
        y_total_UMIs = 1000,
        is_lateral_per_gene = [false, false, false],
    ),
)

# Apply the `call` to the `arguments`, and print what it compiled, if anything, as the `step` of the case named
# `case_name`. This isn't specialized on the `call` and the `arguments`. Otherwise, everything the call reaches without
# a dynamic dispatch would compile with this function, before the trace is measured.
function report_compiles(
    @nospecialize(call::Function),
    @nospecialize(arguments::Tuple),
    trace::AbstractString,
    case_name::AbstractString,
    step::AbstractString,
)::Any
    size_before = filesize(trace)
    result = call(arguments...)
    size_after = filesize(trace)
    if size_after > size_before
        println("RAISED $(case_name) $(step)")
        open(trace) do file
            seek(file, size_before)
            print(read(file, String))
            return nothing
        end
    end
    return result
end

function main(directory::AbstractString, trace::AbstractString)::Nothing
    # The compiled cache of the package which this process loaded, since what compiles depends on it.
    println("CACHE $(Base.pkgorigins[Base.PkgId(MetacellsGraphs)].cachepath)")

    # Compile `report_compiles` itself before the first case.
    report_compiles(identity, (nothing,), trace, "warmup", "call")

    daf_per_variant = Dict{String, DafReader}()
    for workload_case in [WORKLOAD_CASES; CANARY]
        println("CASE $(workload_case.name)")
        daf = get(daf_per_variant, workload_case.variant, nothing)
        if daf === nothing
            # Writing the data isn't what a user does here, so what it compiles is ignored. Opening it is.
            write_workload_variant(directory, workload_case.variant)
            daf = report_compiles(
                open_workload_variant,
                (directory, workload_case.variant),
                trace,
                workload_case.name,
                "open",
            )
            daf_per_variant[workload_case.variant] = daf
        end
        report_compiles(workload_case.call, (daf,), trace, workload_case.name, "call")
    end

    return nothing
end

main(ARGS[1], ARGS[2])
