include(joinpath(pkgdir(SomeGraphs), "test", "fixture_helpers.jl"))

# The function of each name of a put of the metacells template's fixture, and the names of its positional arguments
# after its sinks. Its other arguments are keywords. A constructor takes only keywords, and has no sinks.
const TEMPLATE_PUTS = Dict{String, Tuple{Function, Vector{String}}}(
    "put_size_configuration" => (put_size_configuration!, String[]),
    "put_size_values" => (put_size_values!, ["value_per_entry"]),
    "put_fixed_size_configuration" => (put_fixed_size_configuration!, String[]),
    "put_boolean_configuration" => (put_boolean_configuration!, String[]),
    "put_boolean_values" => (put_boolean_values!, ["value_per_entry"]),
    "put_correlation_configuration" => (put_correlation_configuration!, String[]),
    "put_correlation_values" => (put_correlation_values!, ["value_per_entry"]),
    "put_correlation_matrix_values" => (put_correlation_matrix_values!, ["value_per_row_per_column"]),
    "put_category_configuration" => (put_category_configuration!, ["palette"]),
    "put_category_values" => (put_category_values!, ["value_per_entry"]),
    "put_expression_level_configuration" => (put_expression_level_configuration!, String[]),
    "put_expression_level_values" => (put_expression_level_values!, ["value_per_entry"]),
    "put_expression_level_matrix_values" => (put_expression_level_matrix_values!, ["value_per_row_per_column"]),
    "put_fold_configuration" => (put_fold_configuration!, String[]),
    "put_fold_values" => (put_fold_values!, ["fold_per_entry"]),
    "put_fold_matrix_values" => (put_fold_matrix_values!, ["fold_per_row_per_column"]),
    "put_coordinates_configuration" => (put_coordinates_configuration!, String[]),
    "put_coordinates_values" => (put_coordinates_values!, ["coordinate_per_entry"]),
)

const TEMPLATE_CONSTRUCTORS = Dict{String, Function}(
    "gene_gene_graph" => gene_gene_graph,
    "umap_graph" => umap_graph,
    "differential_expression_graph" => differential_expression_graph,
    "gene_base_delta_correlations_graph" => gene_base_delta_correlations_graph,
    "genes_heatmap_graph" => genes_heatmap_graph,
    "changed_genes_graph" => changed_genes_graph,
)

# The value of MetacellsGraphs.jl of an argument of a case of the fixture. A log base is the name of its value. The
# fold ranks are integers, while the other numbers of a fixture are `Float32`.
function template_argument(name::AbstractString, json::Any)::Any
    if json === nothing
        return nothing
    elseif name == "log_base"
        return getfield(SomeGraphsSchema, Symbol(json))
    elseif name == "fold_rank_per_entry"
        return Int[element for element in json]
    elseif json isa AbstractDict
        return fixture_object(json)
    elseif json isa AbstractVector
        return fixture_array(json)
    else
        return json
    end
end

# Call the function of a case of the fixture with its `arguments`, on its `sinks` if it is a put, and return its result.
function call_template_function(function_name::AbstractString, sinks::Any, arguments::AbstractDict)::Any
    values = Dict(name => template_argument(name, value) for (name, value) in arguments)
    if haskey(TEMPLATE_CONSTRUCTORS, function_name)
        return TEMPLATE_CONSTRUCTORS[function_name](; (Symbol(name) => value for (name, value) in values)...)
    end
    called_function, positional_names = TEMPLATE_PUTS[function_name]
    keywords = (Symbol(name) => value for (name, value) in values if !(name in positional_names))
    return called_function(sinks, (values[name] for name in positional_names)...; keywords...)
end

nested_test("metacells_template") do
    nested_test("somegraphsts") do
        vendored_line = readline(joinpath(@__DIR__, "..", "vendored", "SOURCE"))
        @test startswith(vendored_line, "metacellsgraphsts ")
        metacells_somegraphsts_line = readlines(joinpath(@__DIR__, "..", "vendored", "SOURCE"))[2]
        somegraphs_somegraphsts_line = readline(joinpath(pkgdir(SomeGraphs), "vendored", "SOURCE"))
        @test metacells_somegraphsts_line == somegraphs_somegraphsts_line
    end

    fixtures_directory = joinpath(@__DIR__, "fixtures", "metacells_template")
    for file_name in readdir(fixtures_directory)
        nested_test(chop(file_name; tail = length(".json"))) do
            fixture = JSON.parse(read(joinpath(fixtures_directory, file_name), String))
            inputs = fixture["inputs"]
            function_name = inputs["function"]
            if haskey(inputs, "graph")
                graph = fixture_object(inputs["graph"])
                sinks = fixture_sinks(graph, inputs["sinks"])
            else
                graph = nothing
                sinks = nothing
            end
            if haskey(fixture, "error")
                @test fixture["error"] == "invalid"
                # A constructor takes only keywords, so it refuses a missing argument by an `UndefKeywordError`.
                @test_throws Union{ArgumentError, MethodError, TypeError, UndefKeywordError} call_template_function(
                    function_name,
                    sinks,
                    inputs["arguments"],
                )
                return nothing
            end
            expected = fixture["expected"]
            result = call_template_function(function_name, sinks, inputs["arguments"])
            if graph === nothing
                graph = result
                # Some graph types are aliases of a parametric `Graph`, so the kind names a type rather than a name.
                @test graph isa getfield(SomeGraphsSchema, Symbol(expected["kind"]))
            end
            @test is_same_fixture_value(graph.data, fixture_object(expected["data"]))
            @test is_same_fixture_value(graph.configuration, fixture_object(expected["configuration"]))
            return nothing
        end
    end
end
