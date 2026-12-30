"""
Data sources for the graphs of a metacells repository.

A data source is a function extracting data from `Daf` metacells repositories and inserting it into a `SomeGraphs`
graph. This uses the data source views (e.g. `VectorDataFields`, `MatrixDataFields`) provided for this purpose. These
allow using the data for any graph role (coordinates, bar sizes, colors, annotations, etc.).

A data source view has two halves: the `data` (what to show) and the `configuration` (how to show it). A `get_`
fetches the data from `daf`, a `put_` writes it into a `graph`, and a `fill_` composes them:

| function                               | takes                       | does                                     |
|:-------------------------------------- |:--------------------------- |:---------------------------------------- |
| `get_<something>_vector`, `..._matrix` | `daf` and what to query     | returns the data                         |
| `get_<something>_colors`, ...          | `daf` and what to query     | returns what the configuration needs     |
| `fill_<something>_data!`               | sinks, `daf`, what to query | `get_` then a generic put of the data    |
| `fill_<something>!`                    | sinks, `daf`, everything    | `get_` then the values put of its bucket |

Generic functions (e.g., `axis_names`, `axis_vector`, `axes_matrix`) only deal with data. The generic puts they use
depend on nothing but the graph, so they are in
[`SomeGraphs.SomeGraphsSchema`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema) (e.g., `put_vector_data!`,
`put_matrix_names_data!`). Specific data (e.g., `gene_expression`, `type`) is shown by the puts of its display bucket
(e.g., [`put_expression_level_values!`](@ref) and [`put_expression_level_configuration!`](@ref)), which are on [The
Template](template.md). A values put writes the data and the configuration of its bucket, and a configuration put only
the configuration.

A `get_` and a `fill_` are named after where the data comes from, so a generic one says which `daf` axes it queries
(`axis_vector` for one, `axes_matrix` for two). A generic put is named after the shape of sink it writes, and a bucket's
put after how it shows the data. Neither names a source, so the same one serves a `daf`, a `DataFrame` or any other
source of the data.

The fill and put functions take [`Sinks`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.Sinks): a single graph
struct, or a tuple or vector of them. This allows easily reusing the same data in multiple places in the graph (e.g.,
values, labels, hovers). A data function writes only the sinks which are a
[`DataSink`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.DataSink), and a configuration function only those which
are a [`ConfigurationSink`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.ConfigurationSink), so a mixed collection
is fine and either may match nothing at all.

A `fill_` takes the `entries` of the axis to fill (and a matrix one also the `genes` or `row_entries` of its rows). When
these aren't given, it uses the entries the `sinks` are already named after (see
[`get_vector_names_data`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.get_vector_names_data)). Only when the
`sinks` have no names does it use the whole axis. So when the first data source of a graph picks some entries, the
rest follow it without being told which they are. Sinks named after different entries are an error, and so are given
`entries` other than those the `sinks` are already named after.

The `entries` (and `genes` and `row_entries`) can be given by their names, by their 1-based indices, or by a Boolean
mask over the axis. In particular, any Boolean get can serve as the mask (e.g.,
`entries = daf_get_is_marker_vector(daf)`).

A put leaves alone the leaves it doesn't write (e.g., a colors-only configuration ignores an axis). A matrix sink handed
to a put of a value per entry is an error.

The `title` of a fill is data: it is written with the values, as the title of their axis or legend and in their hovers.

A repeated get returns the same array, until a write to the `daf` changes the data it read. So a graph object built
again after a change of looks only shares the old one's arrays (see "The same arrays for the same data" in
[`SomeGraphs.Sources`](@extref SomeGraphs SomeGraphs.Sources)). The gets which compute their results (e.g., the mean
ratios, or the differential expression report) keep the 128 most recently used results between them. An older result
is computed again, as a new array. The values a put computes (e.g., the strings of a Boolean) are kept the same way.

The arrays a get returns are read-only, since every caller shares them. To change one, change a copy.
"""
module DataSources

# The data sources generated from the table of each display bucket (e.g. `daf_fill_n_cells!`) are exported where they
# are defined, by `define_bucket_data_sources`.
export daf_fill_axes_matrix_data!
export daf_fill_axes_names_data!
export daf_fill_axis_names_data!
export daf_fill_axis_vector_data!
export daf_fill_boolean!
export daf_fill_category!
export gene_report_fill_column_boolean_annotation!
export gene_report_fill_column_names_data!
export gene_report_fill_column_vector_data!
export daf_fill_correlation!
export daf_fill_focused_type!
export daf_fill_gene_correlation!
export sharpened_fill_gene_correlation_change!
export daf_fill_gene_expression!
export daf_fill_genes_expression_matrix!
export daf_fill_genes_fold_matrix!
export daf_fill_global_flow_order!
export daf_fill_mean_cells_per_metacell!
export daf_fill_mean_total_UMIs_per_cell!
export daf_fill_mean_total_UMIs_per_metacell!
export gene_report_fill_module_regulators_hovers!
export daf_fill_pooled_fraction!
export daf_fill_pooled_UMIs!
export daf_fill_size!
export daf_fill_type!
export daf_fill_umap!
export daf_get_axes_matrix
export daf_get_axis_entries_vector
export daf_get_axis_vector
export daf_get_boolean_vector
export daf_get_category_colors
export daf_get_category_vector
export sharpened_get_changed_genes_report
export gene_report_get_column_vector
export daf_get_correlation_vector
export daf_get_default_type
export daf_get_differential_expression_report
export get_differential_expression_report_of_UMIs
export daf_get_focused_type_colors
export daf_get_focused_type_vector
export de_report_get_fold_rank_vector
export sharpened_get_gene_correlation_change_vector
export daf_get_gene_correlation_vector
export daf_get_gene_expression_vector
export daf_get_gene_is_correlated_vector
export daf_get_gene_markers_correlation_vector
export daf_get_genes_expression_matrix
export daf_get_genes_fold_matrix
export daf_get_global_flow_order_vector
export daf_get_is_in_categories_vector
export daf_get_is_in_environment_vector
export daf_get_is_in_neighborhood_vector
export daf_get_is_pertinent_marker_vector
export daf_get_is_significant_gene_vector
export daf_get_matrix_query
export daf_get_mean_cells_per_metacell_vector
export daf_get_mean_total_UMIs_per_cell_vector
export daf_get_mean_total_UMIs_per_metacell_vector
export gene_report_get_module_regulators_hovers
export daf_get_most_correlated_gene_indices
export daf_get_most_correlated_gene_names
export daf_get_pertinent_marker_gene_indices
export daf_get_pertinent_marker_gene_names
export daf_get_pooled_fraction_vector
export daf_get_pooled_UMIs_vector
export de_report_get_significance_vector
export daf_get_size_vector
export daf_get_skeleton_gene_indices
export daf_get_skeleton_gene_names
export daf_get_top_marker_gene_indices
export daf_get_top_marker_gene_names
export daf_get_type_axes
export daf_get_type_colors
export daf_get_type_group_axes
export daf_get_type_vector
export daf_get_umap_vector
export daf_get_vector_query

using DataAxesFormats
using DataFrames
using Metacells
using OrderedCollections
using SomeGraphs
using SparseArrays
using TanayLabUtilities
using ..MetacellsGraphsSchema

import DataAxesFormats.Registry.compute_eltwise
import SparseArrays.AbstractSparseMatrixCSC

# The keywords which every generated data source takes after its `axis`, as declarations to splice into its signature.
# A fill replaces the default of the `entries` by `FILL_ENTRIES_KEYWORD`'s.
const ENTRIES_KEYWORDS = (
    :(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    :(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)

# The `entries` keyword of a generated fill, whose default is computed from its `sinks`, so its docstring shows none.
const FILL_ENTRIES_KEYWORD = Expr(
    :kw,
    :(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
    :(sinks_entries(sinks, daf, axis)),
)

# The sentences which say what the left out `entries` of a generated get and fill are.
const GET_ENTRIES_DEFAULT_DOC = "If left out, the `entries` are the whole axis."
const FILL_ENTRIES_DEFAULT_DOC = "If left out, the `entries` are the names the sinks hold, or else the whole axis."

# Define the `daf_get_<property>_vector` and `daf_fill_<property>!` of each property in the `table` of a display bucket,
# and their names without the kind prefix as aliases (see `define_property_data_source`). The get
# calls the bucket's `get_function` with its `property`. The fill gets the values with the get and the names of the
# entries, and (for a bucket with a `palette_expression`) the palette. It then passes all of them to the bucket's
# `put_values_function`. The get takes the `axis`, the `ENTRIES_KEYWORDS` and the bucket's `get_keywords`. The fill also
# takes the `title`, the bucket's `palette_keywords` and its `put_keywords`. A table line gives the `property`, its
# default `axis`, and its `doc`. It may also give its own default `title` (by default, the `property`), and its own
# defaults for any of the bucket's keywords.
function define_bucket_data_sources(;  # NOT COMPILED
    get_function::Symbol,
    put_values_function::Symbol,
    get_keywords::Tuple,
    put_keywords::Tuple,
    palette_keywords::Tuple = (),
    palette_expression::Maybe{Expr} = nothing,
    table::Tuple,
)::Nothing
    for line in table
        get_name = Symbol("daf_get_$(line.property)_vector")
        get_arguments = Expr[
            line_keyword(line, keyword) for
            keyword in (:(axis::AbstractString = $(line.axis)), ENTRIES_KEYWORDS..., get_keywords...)
        ]
        get_names = keyword_names(get_arguments)
        define_property_data_source(;  # NOJET
            line,
            function_name = get_name,
            leading_arguments = (:(daf::DafReader),),
            keyword_arguments = get_arguments,
            result_type = :(AbstractVector),
            doc_suffix = "$(GET_ENTRIES_DEFAULT_DOC) This is directed at [`$(get_function)`](@ref).",
            body = :(return $get_function(daf; property = $(line.property), $(get_names...))),
        )

        put_arguments = Expr[
            line_keyword(line, keyword) for
            keyword in (:(title::Maybe{AbstractString} = $(get(line, :title, line.property))), put_keywords...)
        ]
        put_names = keyword_names(put_arguments)
        palette_arguments = Expr[line_keyword(line, keyword) for keyword in palette_keywords]
        fill_arguments =
            Expr[argument.args[1].args[1] == :entries ? FILL_ENTRIES_KEYWORD : argument for argument in get_arguments]
        for argument in vcat(palette_arguments, put_arguments)
            if !(argument.args[1].args[1] in keyword_names(fill_arguments))
                push!(fill_arguments, argument)
            end
        end
        if palette_expression === nothing
            palette_statement = :(nothing)
            palette_values = ()
        else
            palette_statement = :(palette = $palette_expression)
            palette_values = (:palette,)
        end
        define_property_data_source(;
            line,
            function_name = Symbol("daf_fill_$(line.property)!"),
            leading_arguments = (:(sinks::VectorDataSinks), :(daf::DafReader)),
            keyword_arguments = fill_arguments,
            result_type = :(Nothing),
            doc_suffix = "$(FILL_ENTRIES_DEFAULT_DOC) This fetches it with [`$(get_name)`](@ref), " *
                         "and shows it with [`$(put_values_function)`](@ref).",
            body = quote
                value_per_entry = $get_name(daf; $(get_names...))
                name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
                $palette_statement
                return @barrier begin
                    $put_values_function(sinks, value_per_entry; name_per_entry, $(palette_values...), $(put_names...))
                end
            end,
        )
    end
    return nothing
end

# Define and export one generated data source, with its docstring, which ends with the `doc_suffix`. Its name without
# the kind prefix is an exported alias of it, so callers which use that name keep working.
function define_property_data_source(;  # NOT COMPILED
    line::NamedTuple,
    function_name::Symbol,
    leading_arguments::Tuple,
    keyword_arguments::AbstractVector{Expr},
    result_type::Union{Symbol, Expr},
    doc_suffix::AbstractString,
    body::Expr,
)::Nothing
    signature_lines = [
        String["        $(argument)," for argument in leading_arguments[1:(end - 1)]]...,
        "        $(leading_arguments[end]);",
        String[keyword_text(keyword) for keyword in keyword_arguments]...,
    ]
    docstring = """
                    $(function_name)(
                $(join(signature_lines, "\n"))
                    )::$(result_type)

                $(strip(line.doc)) $(doc_suffix)
                """
    nospecialized_arguments = Expr[:(@nospecialize($argument)) for argument in leading_arguments]
    nospecialized_keywords = Expr[:(@nospecialize($keyword)) for keyword in keyword_arguments]
    alias_name = unprefixed_name(function_name)
    @eval begin
        @doc $docstring @documented Base.@nospecializeinfer function $function_name(
            $(nospecialized_arguments...);
            $(nospecialized_keywords...),
        )::$result_type
            return $body
        end
        export $function_name
        const $alias_name = $function_name
        export $alias_name
    end
    return nothing
end

# The name of a generated data source without its `daf_` kind prefix.
function unprefixed_name(function_name::Symbol)::Symbol  # NOT COMPILED
    return Symbol(chopprefix(String(function_name), "daf_"))
end

# The names of keyword arguments.
function keyword_names(keyword_arguments::AbstractVector{Expr})::Vector{Symbol}  # ONLY SEEMS UNTESTED
    return Symbol[keyword.args[1].args[1] for keyword in keyword_arguments]
end

# A keyword declaration as a keyword argument, with its default given by the table `line` if it gives one.
function line_keyword(line::NamedTuple, keyword::Expr)::Expr  # ONLY SEEMS UNTESTED
    declaration, default = keyword.args
    name = declaration.args[1]
    if haskey(line, name)
        default = line[name]
    end
    return Expr(:kw, declaration, default)
end

# How a keyword is written in the signature of a docstring. A default computed from the `sinks` isn't shown.
function keyword_text(keyword::Expr)::AbstractString  # ONLY SEEMS UNTESTED
    if keyword === FILL_ENTRIES_KEYWORD
        return "        $(keyword.args[1]),"
    else
        return "        $(keyword.args[1]) = $(default_text(keyword.args[2])),"
    end
end

# How a default is written in a docstring.
function default_text(default::Any)::AbstractString  # ONLY SEEMS UNTESTED
    if default isa AbstractString
        return repr(default)
    else
        return string(default)
    end
end

# The keywords of the size bucket's get and of its `put_size_values!`, other than the ones every generated data source
# takes.
const SIZE_GET_KEYWORDS = (:(empty_value::Real = 1),)
const SIZE_PUT_KEYWORDS = (
    :(show_legend::Bool = true),
    :(log_base::Maybe{LogBase} = Log10Base),
    :(hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS),
)

"""
    daf_get_size_vector(
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Real = 1,
    )::AbstractVector{<:Real}

Get the size (count) `property` of each of the `entries` of the `daf` `axis`. By default this is the direct property of
the axis entries. However, by specifying `via`, it is possible to access indirect sizes (e.g., the total UMIs of the
block of the metacell of each cell).

An entry whose `via` chain breaks gets the `empty_value`, which is a count like any other, so the log scale has
something to work with. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_size_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::Real = 1),
)::AbstractVector{<:Real}
    return daf_get_axis_vector(daf; axis, query_suffix = ": $(escape_value(property))", via, empty_value, entries)
end

"""
    daf_fill_size!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = property,
        empty_value::Real = 1,
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the size (count) `property` of each of the `entries` of the `daf` `axis` (see
[`daf_get_size_vector`](@ref)), shown by [`put_size_configuration!`](@ref), and name the entities after the `entries`.
If left out, the `entries` are the names the sinks hold, or else the whole axis.
"""
Base.@nospecializeinfer function daf_fill_size!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = property),
    @nospecialize(empty_value::Real = 1),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_size_vector(daf; axis, property, entries, via, empty_value)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_size_values!(sinks, value_per_entry; name_per_entry, title, show_legend, log_base, hover_format)
    end
    return nothing
end

define_bucket_data_sources(;
    get_function = :daf_get_size_vector,
    put_values_function = :put_size_values!,
    get_keywords = SIZE_GET_KEYWORDS,
    put_keywords = SIZE_PUT_KEYWORDS,
    table = (
        (; property = "total_UMIs", axis = "metacell", doc = "The total UMIs of each entry."),
        (;
            property = "n_cells",
            axis = "metacell",
            doc = "The number of cells of each entry. Both metacells and blocks have one.",
        ),
        (;
            property = "n_metacells",
            axis = "block",
            doc = "The number of metacells of each entry. Only blocks have one, so the default `axis` is the block.",
        ),
    ),
)

"""
    daf_get_mean_cells_per_metacell_vector(
        daf::DafReader;
        axis::AbstractString = "block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
    )::AbstractVector{<:AbstractFloat}

Get the mean number of cells per metacell of each of the `entries` of the `daf` `axis`, which is its number of cells
divided by its number of metacells. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_mean_cells_per_metacell_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "block"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)::AbstractVector{<:AbstractFloat}
    return ratio_per_entry(
        daf_get_n_cells_vector(daf; axis, entries, via),
        daf_get_n_metacells_vector(daf; axis, entries, via),
    )
end

# The ratio of each of the `numerator_per_entry` to the matching one of the `denominator_per_entry`. The same two
# vectors give the same read-only result.
Base.@nospecializeinfer function ratio_per_entry(
    @nospecialize(numerator_per_entry::AbstractVector{<:Real}),
    @nospecialize(denominator_per_entry::AbstractVector{<:Real}),
)::AbstractVector{<:AbstractFloat}
    return memoized(ratio_per_entry, (numerator_per_entry, denominator_per_entry), ()) do
        return numerator_per_entry ./ denominator_per_entry
    end
end

"""
    daf_fill_mean_cells_per_metacell!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString = "block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = "mean cells per metacell",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the mean number of cells per metacell of each of the `entries` of the `daf` `axis`, shown by
[`put_size_configuration!`](@ref), and name the entities after the `entries`. If left out, the `entries` are the names
the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_mean_cells_per_metacell!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "block"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = "mean cells per metacell"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_mean_cells_per_metacell_vector(daf; axis, entries, via)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_size_values!(sinks, value_per_entry; name_per_entry, title, show_legend, log_base, hover_format)
    end
    return nothing
end

"""
    daf_get_mean_total_UMIs_per_metacell_vector(
        daf::DafReader;
        axis::AbstractString = "block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
    )::AbstractVector{<:AbstractFloat}

Get the mean total UMIs per metacell of each of the `entries` of the `daf` `axis`, which is its total UMIs divided by
its number of metacells. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_mean_total_UMIs_per_metacell_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "block"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)::AbstractVector{<:AbstractFloat}
    return ratio_per_entry(
        daf_get_total_UMIs_vector(daf; axis, entries, via),
        daf_get_n_metacells_vector(daf; axis, entries, via),
    )
end

"""
    daf_fill_mean_total_UMIs_per_metacell!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString = "block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = "mean UMIs per metacell",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the mean total UMIs per metacell of each of the `entries` of the `daf` `axis`, shown by
[`put_size_configuration!`](@ref), and name the entities after the `entries`. If left out, the `entries` are the names
the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_mean_total_UMIs_per_metacell!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "block"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = "mean UMIs per metacell"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_mean_total_UMIs_per_metacell_vector(daf; axis, entries, via)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_size_values!(sinks, value_per_entry; name_per_entry, title, show_legend, log_base, hover_format)
    end
    return nothing
end

"""
    daf_get_mean_total_UMIs_per_cell_vector(
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
    )::AbstractVector{<:AbstractFloat}

Get the mean total UMIs per cell of each of the `entries` of the `daf` `axis`, which is its total UMIs divided by its
number of cells. Both metacells and blocks have both. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_mean_total_UMIs_per_cell_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)::AbstractVector{<:AbstractFloat}
    return ratio_per_entry(
        daf_get_total_UMIs_vector(daf; axis, entries, via),
        daf_get_n_cells_vector(daf; axis, entries, via),
    )
end

"""
    daf_fill_mean_total_UMIs_per_cell!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = "mean UMIs per cell",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the mean total UMIs per cell of each of the `entries` of the `daf` `axis`, shown by
[`put_size_configuration!`](@ref), and name the entities after the `entries`. If left out, the `entries` are the names
the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_mean_total_UMIs_per_cell!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = "mean UMIs per cell"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = MEAN_SIZE_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_mean_total_UMIs_per_cell_vector(daf; axis, entries, via)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_size_values!(sinks, value_per_entry; name_per_entry, title, show_legend, log_base, hover_format)
    end
    return nothing
end

"""
    daf_get_pooled_UMIs_vector(
        daf::DafReader;
        pooled_axis::AbstractString = "metacell",
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} =
            axis_vector(daf, pooled_axis),
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene"),
    )::AbstractVector{UInt64}

Get the UMIs of each of the `entries` of the `daf` `gene` axis, pooled over the `pooled_entries` of the `pooled_axis`.
The pooled UMIs of a gene are the sum of its `UMIs` in these entries. Each of the `entries` and the `pooled_entries` is
given by names, indices or a mask. If left out, the `entries` are the whole axis, and the `pooled_entries` are the whole
pooled axis. For example, the genes of a
[`daf_differential_expression_graph`](@ref MetacellsGraphs.ScatterGraphs.daf_differential_expression_graph) have
their UMIs pooled over both of its groups.

Pooled over all the entries of the `pooled_axis`, this is a cached query. A repeated get of all the genes returns the
same vector until a write changes the `UMIs`.
"""
Base.@nospecializeinfer function daf_get_pooled_UMIs_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(pooled_axis::AbstractString = "metacell"),
    @nospecialize(
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(
            daf,
            pooled_axis,
        )
    ),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene")
    ),
)::AbstractVector{UInt64}
    if query_indices(daf, pooled_axis, pooled_entries) === nothing
        query = "@ $(escape_value(pooled_axis)) @ gene :: UMIs >- Sum type UInt64"
        indices = query_indices(daf, "gene", entries)
        return (@barrier begin
            query_vector(daf, query, indices)
        end)::AbstractVector{UInt64}
    else
        stored_UMIs_per_gene_per_entry = get_matrix(daf, "gene", pooled_axis, "UMIs")
        pooled_indices = memoized_indices(entries_index_vector(daf, pooled_axis, pooled_entries))
        gene_indices = query_indices(daf, "gene", entries)
        return (@barrier begin
            UMIs_per_gene_per_entry = stored_UMIs_per_gene_per_entry.array
            memoized(
                daf_get_pooled_UMIs_vector,
                (UMIs_per_gene_per_entry,),
                (pooled_indices, memoized_indices(gene_indices)),
            ) do
                UMIs_per_gene = group_UMIs_per_gene(UMIs_per_gene_per_entry, pooled_indices)
                gene_indices === nothing ? UMIs_per_gene : UMIs_per_gene[gene_indices]
            end
        end)::AbstractVector{UInt64}
    end
end

"""
    daf_fill_pooled_UMIs!(
        sinks::VectorDataSinks,
        daf::DafReader;
        pooled_axis::AbstractString = "metacell",
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} =
            axis_vector(daf, pooled_axis),
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = "pooled UMIs",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the UMIs of each of the `entries` of the `daf` `gene` axis, pooled over the `pooled_entries` of
the `pooled_axis` (see [`daf_get_pooled_UMIs_vector`](@ref)), shown by [`put_size_configuration!`](@ref), and name the
entities after the `entries`. If left out, the `entries` are the names the sinks hold, or else the whole axis, and the
`pooled_entries` are the whole pooled axis.
"""
@documented Base.@nospecializeinfer function daf_fill_pooled_UMIs!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(pooled_axis::AbstractString = "metacell"),
    @nospecialize(
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(
            daf,
            pooled_axis,
        )
    ),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, "gene")
    ),
    @nospecialize(title::Maybe{AbstractString} = "pooled UMIs"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_pooled_UMIs_vector(daf; pooled_axis, pooled_entries, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis = "gene", entries)
    @barrier begin
        put_size_values!(sinks, value_per_entry; name_per_entry, title, show_legend, log_base, hover_format)
    end
    return nothing
end

"""
    daf_get_pooled_fraction_vector(
        daf::DafReader;
        pooled_axis::AbstractString = "metacell",
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} =
            axis_vector(daf, pooled_axis),
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene"),
    )::AbstractVector{Float32}

Get the expression level (linear fraction) of each of the `entries` of the `daf` `gene` axis, pooled over the
`pooled_entries` of the `pooled_axis`. This is its pooled UMIs (see [`daf_get_pooled_UMIs_vector`](@ref)) divided by the
sum of the `total_UMIs` of these entries. If left out, the `entries` are the whole axis, and the `pooled_entries` are
the whole pooled axis.
"""
Base.@nospecializeinfer function daf_get_pooled_fraction_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(pooled_axis::AbstractString = "metacell"),
    @nospecialize(
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(
            daf,
            pooled_axis,
        )
    ),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene")
    ),
)::AbstractVector{Float32}
    pooled_UMIs_per_gene = daf_get_pooled_UMIs_vector(daf; pooled_axis, pooled_entries, entries)
    total_UMIs_per_entry =
        daf_get_axis_vector(daf; axis = pooled_axis, query_suffix = ": total_UMIs", entries = pooled_entries)
    return (@barrier begin
        memoized(
            daf_get_pooled_fraction_vector,
            (pooled_UMIs_per_gene, total_UMIs_per_entry),
            (),
        ) do
            Float32.(pooled_UMIs_per_gene ./ sum(UInt64, total_UMIs_per_entry))
        end
    end)::AbstractVector{Float32}
end

"""
    daf_fill_pooled_fraction!(
        sinks::VectorDataSinks,
        daf::DafReader;
        pooled_axis::AbstractString = "metacell",
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} =
            axis_vector(daf, pooled_axis),
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
        percent::Bool = true,
        title::Maybe{AbstractString} = percent ? "pooled percent" : "pooled fraction",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = percent ? EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS :
                                        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the expression level (linear fraction) of each of the `entries` of the `daf` `gene` axis, pooled
over the `pooled_entries` of the `pooled_axis` (see [`daf_get_pooled_fraction_vector`](@ref)), and name the entities
after the `entries`, by [`put_expression_level_values!`](@ref). If left out, the `entries` are the names the sinks hold,
or else the whole axis, and the `pooled_entries` are the whole pooled axis.
"""
@documented Base.@nospecializeinfer function daf_fill_pooled_fraction!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(pooled_axis::AbstractString = "metacell"),
    @nospecialize(
        pooled_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(
            daf,
            pooled_axis,
        )
    ),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, "gene")
    ),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    percent::Bool = true,
    @nospecialize(title::Maybe{AbstractString} = percent ? "pooled percent" : "pooled fraction"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    @nospecialize(hover_format::Maybe{HoverFormat} = if percent
        EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS  # ONLY SEEMS UNTESTED
    else
        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS
    end),
)::Nothing
    value_per_entry = daf_get_pooled_fraction_vector(daf; pooled_axis, pooled_entries, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis = "gene", entries)
    @barrier begin
        put_expression_level_values!(
            sinks,
            value_per_entry;
            name_per_entry,
            title,
            gene_fraction_regularization,
            percent,
            show_legend,
            log_base,
            hover_format,
        )
    end
    return nothing
end

"""
    daf_get_top_marker_gene_indices(daf::DafReader; markers_count::Integer)::Vector{UInt32}

Get the indices of the `markers_count` best marker genes of a `daf` repository, to pass as the `genes` of another data
source.

A rank of 1 is the gene which best distinguishes between the cell states, and a non-marker gene is ranked above any
count that can be asked for, so this is simply the genes ranked that high; a repository with fewer markers than that
gives all of them.

This is a cached query, so a repeated get returns the same vector until a write changes the ranks.
"""
Base.@nospecializeinfer function daf_get_top_marker_gene_indices(
    @nospecialize(daf::DafReader);
    markers_count::Integer,
)::Vector{UInt32}
    @assert markers_count > 0
    return daf_get_vector_query(daf; query = "@ gene [ marker_rank <= $(markers_count) ] : index")
end

"""
    daf_get_top_marker_gene_names(daf::DafReader; markers_count::Integer)::AbstractVector{<:AbstractString}

Get the names of the `markers_count` best marker genes of a `daf` repository, to pass as the `genes` of another data
source. These are the genes of [`daf_get_top_marker_gene_indices`](@ref), in the same order.

This is a cached query, so a repeated get returns the same vector until a write changes the ranks.
"""
Base.@nospecializeinfer function daf_get_top_marker_gene_names(
    @nospecialize(daf::DafReader);
    markers_count::Integer,
)::AbstractVector{<:AbstractString}
    @assert markers_count > 0
    return daf_get_vector_query(daf; query = "@ gene [ marker_rank <= $(markers_count) ] : name")
end

"""
    daf_get_skeleton_gene_indices(daf::DafReader)::Vector{UInt32}

Get the indices of the skeleton genes of a `daf` repository, to pass as the `genes` of another data source.

Unlike the markers these are not ranked, and there are few enough of them to show them all. They are the genes the
blocks were computed from, so they show what the blocks were told apart by.

This is a cached query, so a repeated get returns the same vector until a write changes the skeleton genes.
"""
Base.@nospecializeinfer function daf_get_skeleton_gene_indices(@nospecialize(daf::DafReader))::Vector{UInt32}
    return daf_get_vector_query(daf; query = "@ gene [ is_skeleton ] : index")
end

"""
    daf_get_skeleton_gene_names(daf::DafReader)::AbstractVector{<:AbstractString}

Get the names of the skeleton genes of a `daf` repository, to pass as the `genes` of another data source. These are the
genes of [`daf_get_skeleton_gene_indices`](@ref), in the same order.

This is a cached query, so a repeated get returns the same vector until a write changes the skeleton genes.
"""
Base.@nospecializeinfer function daf_get_skeleton_gene_names(
    @nospecialize(daf::DafReader),
)::AbstractVector{<:AbstractString}
    return daf_get_vector_query(daf; query = "@ gene [ is_skeleton ] : name")
end

"""
    daf_get_pertinent_marker_gene_indices(daf::DafReader)::Vector{UInt32}

Get the indices of the pertinent marker genes of a `daf` repository (see [`daf_get_is_pertinent_marker_vector`](@ref)),
to pass as the `genes` of another data source.

This is a cached query, so a repeated get returns the same vector until a write changes the markers or the lateral
genes.
"""
Base.@nospecializeinfer function daf_get_pertinent_marker_gene_indices(@nospecialize(daf::DafReader))::Vector{UInt32}
    return daf_get_vector_query(daf; query = "@ gene [ is_marker & ! is_lateral ] : index")
end

"""
    daf_get_pertinent_marker_gene_names(daf::DafReader)::AbstractVector{<:AbstractString}

Get the names of the pertinent marker genes of a `daf` repository, to pass as the `genes` of another data source. These
are the genes of [`daf_get_pertinent_marker_gene_indices`](@ref), in the same order.

This is a cached query, so a repeated get returns the same vector until a write changes the markers or the lateral
genes.
"""
Base.@nospecializeinfer function daf_get_pertinent_marker_gene_names(
    @nospecialize(daf::DafReader),
)::AbstractVector{<:AbstractString}
    return daf_get_vector_query(daf; query = "@ gene [ is_marker & ! is_lateral ] : name")
end

"""
    daf_get_gene_markers_correlation_vector(daf::DafReader; gene::AbstractString)::AbstractVector{<:AbstractFloat}

Get the correlation between the log expression of the `gene` and of each gene across the metacells of a `daf`
repository. This is only computed between marker genes, so it is zero for a non-marker gene (and for every gene if the
`gene` isn't a marker).
"""
Base.@nospecializeinfer function daf_get_gene_markers_correlation_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
)::AbstractVector{<:AbstractFloat}
    return daf_get_axis_vector(
        daf;
        axis = "gene",
        query_suffix = ":: correlation_between_markers @ gene = $(escape_value(gene))",
    )
end

"""
    daf_get_most_correlated_gene_indices(
        daf::DafReader;
        gene::AbstractString,
        genes_count::Integer,
        is_anti_correlated::Bool = false,
    )::Vector{Int}

Get the indices of the `genes_count` genes most correlated with the `gene` (see
[`daf_get_gene_markers_correlation_vector`](@ref)), strongest first. If `is_anti_correlated`, these are the genes with
the most negative correlation instead. Only genes whose correlation has the requested sign are included, so there may be
fewer of them (none if the `gene` isn't a marker). The `gene` itself is never included.
"""
Base.@nospecializeinfer function daf_get_most_correlated_gene_indices(
    @nospecialize(daf::DafReader);
    gene::AbstractString,
    genes_count::Integer,
    is_anti_correlated::Bool = false,
)::Vector{Int}
    @assert genes_count > 0
    correlation_per_gene = daf_get_gene_markers_correlation_vector(daf; gene)
    stored_gene_indices = axis_indices(daf, "gene", [gene])
    return @barrier begin
        if is_anti_correlated
            strength_per_gene = .-correlation_per_gene
        else
            strength_per_gene = copy(correlation_per_gene)
        end
        strength_per_gene[stored_gene_indices] .= 0
        candidate_gene_indices = findall(strength_per_gene .> 0)
        candidate_gene_indices = candidate_gene_indices[sortperm(strength_per_gene[candidate_gene_indices]; rev = true)]
        first(candidate_gene_indices, genes_count)
    end
end

"""
    daf_get_most_correlated_gene_names(
        daf::DafReader;
        gene::AbstractString,
        genes_count::Integer,
        is_anti_correlated::Bool = false,
    )::AbstractVector{<:AbstractString}

Get the names of the `genes_count` genes most correlated with the `gene`, strongest first. These are the genes of
[`daf_get_most_correlated_gene_indices`](@ref), in the same order.
"""
Base.@nospecializeinfer function daf_get_most_correlated_gene_names(
    @nospecialize(daf::DafReader);
    gene::AbstractString,
    genes_count::Integer,
    is_anti_correlated::Bool = false,
)::AbstractVector{<:AbstractString}
    gene_indices = daf_get_most_correlated_gene_indices(daf; gene, genes_count, is_anti_correlated)
    gene_names = axis_vector(daf, "gene")
    return @barrier begin
        gene_names[gene_indices]
    end
end

"""
    daf_get_is_in_categories_vector(
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        categories::AbstractVector{<:AbstractString},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::AbstractString = "",
    )::Union{AbstractVector{Bool}, BitVector}

Get whether the category `property` of each entry of the `daf` `axis` (see [`daf_get_category_vector`](@ref)) is one of
the `categories` (e.g., which metacells are of some types). Each of the `categories` must be an entry of the axis named
`property` (e.g., the `type` axis).

This covers the whole axis, so it can be passed as the `entries` of another data source, or combined with other such
masks (e.g., by `.&`).
"""
Base.@nospecializeinfer function daf_get_is_in_categories_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(categories::AbstractVector{<:AbstractString}),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::AbstractString = ""),
)::Union{AbstractVector{Bool}, BitVector}
    stored_known_categories = axis_vector(daf, property)
    @barrier begin
        known_categories = Set(stored_known_categories)
        for category in categories
            if !(category in known_categories)
                throw(ArgumentError("unknown $(property): $(category)\nof the daf data: $(daf.name)"))
            end
        end
    end
    category_per_entry = daf_get_category_vector(daf; axis, property, via, empty_value)
    return @barrier begin
        in.(category_per_entry, Ref(Set(categories)))
    end
end

"""
    daf_get_is_in_neighborhood_vector(
        daf::DafReader;
        axis::AbstractString = "metacell",
        block::AbstractString,
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
    )::Union{AbstractVector{Bool}, BitVector}

Get whether each entry of the `daf` `axis` is in the neighborhood of the `block`. On the `block` axis, this is whether
each block is in it. On any other axis, this is whether the block of each entry is in it (see
[`daf_get_block_vector`](@ref), which takes the `via`).

This covers the whole axis, so it can be passed as the `entries` of another data source, or combined with other such
masks (e.g., by `.&`).
"""
Base.@nospecializeinfer function daf_get_is_in_neighborhood_vector(
    @nospecialize(daf::DafReader);
    axis::AbstractString = "metacell",
    block::AbstractString,
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)::Union{AbstractVector{Bool}, BitVector}
    is_in_neighborhood_matrix = daf_get_axes_matrix(
        daf;
        rows_axis = "block",
        columns_axis = "block",
        query_suffix = ":: is_in_neighborhood",
        column_entries = [block],
    )
    if axis == "block"
        return Core.invokelatest(column_vector, is_in_neighborhood_matrix)
    else
        return Core.invokelatest(
            is_in_selected_names,
            daf_get_block_vector(daf; axis, via),
            axis_vector(daf, "block"),
            is_in_neighborhood_matrix,
        )::BitVector
    end
end

"""
    daf_get_is_in_environment_vector(
        daf::DafReader;
        axis::AbstractString = "metacell",
        block::AbstractString,
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
    )::Union{AbstractVector{Bool}, BitVector}

Get whether each entry of the `daf` `axis` is in the environment of the `block`. An environment is a set of metacells,
so on the `metacell` axis this is whether each metacell is in it. On an axis below the metacells (e.g., `cell`), this is
whether the `metacell` of each entry is in it. The `via` is the chain to walk before reading the `metacell`, as in
[`daf_get_axis_vector`](@ref) (none for a cell, which has it directly). It is an error on the `block` axis, whose blocks
may be only partly in the environment.

This covers the whole axis, so it can be passed as the `entries` of another data source, or combined with other such
masks (e.g., by `.&`).
"""
Base.@nospecializeinfer function daf_get_is_in_environment_vector(
    @nospecialize(daf::DafReader);
    axis::AbstractString = "metacell",
    block::AbstractString,
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
)::Union{AbstractVector{Bool}, BitVector}
    if axis == "block"
        throw(
            ArgumentError(
                "an environment is a set of metacells, not of blocks\n" *
                "for the block: $(block)\n" *
                "of the daf data: $(daf.name)",
            ),
        )
    end
    is_in_environment_matrix = daf_get_axes_matrix(
        daf;
        rows_axis = "metacell",
        columns_axis = "block",
        query_suffix = ":: is_in_environment",
        column_entries = [block],
    )
    if axis == "metacell"
        return Core.invokelatest(column_vector, is_in_environment_matrix)
    else
        return Core.invokelatest(
            is_in_selected_names,
            daf_get_axis_vector(daf; axis, query_suffix = ": metacell", via),
            axis_vector(daf, "metacell"),
            is_in_environment_matrix,
        )::BitVector
    end
end

# The only column of a single-column `matrix`, as a vector. A function barrier for its type.
function column_vector(matrix::AbstractMatrix)::AbstractVector
    return vec(matrix)
end

# Whether the name of each entry (in the `name_per_entry`) is one of the `names` which the only column of the
# `is_selected_matrix` selects.
function is_in_selected_names(
    name_per_entry::AbstractVector{<:AbstractString},
    names::AbstractVector{<:AbstractString},
    is_selected_matrix::AbstractMatrix{Bool},
)::BitVector
    selected_names = Set(names[vec(is_selected_matrix)])
    return in.(name_per_entry, Ref(selected_names))
end

"""
    daf_get_global_flow_order_vector(
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        type_property::AbstractString = daf_get_default_type(daf),
        empty_value::Real = 0,
    )::AbstractVector{<:Real}

Get the global flow order of the type of each of the `entries` of the `daf` `axis`. The type is the `type_property`, by
default the default type axis (see [`daf_get_default_type`](@ref)), which has the `global_flow_order` vector. An entry
with no type gets the `empty_value`, so it forms a group of its own at that end of the order.

The order is a property of the type, so all the entries of a type get the same number. Grouping an axis by it
therefore groups the entries by their type, and lays the groups out in the flow order, so that every graph shows the
types in the same order. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_global_flow_order_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(type_property::AbstractString = daf_get_default_type(daf)),
    @nospecialize(empty_value::Real = 0),
)::AbstractVector{<:Real}
    return daf_get_axis_vector(
        daf;
        axis,
        query_suffix = ": global_flow_order",
        via = (type_property,),
        empty_value,
        entries,
    )
end

"""
    daf_fill_global_flow_order!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        type_property::AbstractString = daf_get_default_type(daf),
        empty_value::Real = 0,
    )::Nothing

Fill the `sinks` with the global flow order of the type of each of the `entries` of the `daf` `axis`, and name the
entities after the `entries`. If left out, the `entries` are the names the sinks hold, or else the whole axis. The flow
order only arranges the entries, so it adds no hover line.
"""
Base.@nospecializeinfer function daf_fill_global_flow_order!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(type_property::AbstractString = daf_get_default_type(daf)),
    @nospecialize(empty_value::Real = 0),
)::Nothing
    global_flow_order_per_entry = daf_get_global_flow_order_vector(daf; axis, entries, type_property, empty_value)
    @barrier begin
        put_vector_data!(sinks, global_flow_order_per_entry; is_hovered = false)
    end
    daf_fill_axis_names_data!(sinks, daf; axis, entries)
    return nothing
end

# The keywords of the Boolean bucket's get and of its `put_boolean_values!`, other than the ones every generated data
# source takes.
const BOOLEAN_GET_KEYWORDS = (:(empty_value::Bool = false),)
const BOOLEAN_PUT_KEYWORDS = (:(show_legend::Bool = false),)

"""
    daf_get_boolean_vector(
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Bool = false,
    )::Union{AbstractVector{Bool}, BitVector}

Get the Boolean `property` of each of the `entries` of the `daf` `axis`. This can be shown as colors (see
[`put_boolean_values!`](@ref)) or used as a mask, as it is. By specifying `via`, it is possible to access an indirect
property (e.g., whether the anchor gene of each module is a marker). An entry whose `via` chain breaks gets the
`empty_value`. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_boolean_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    empty_value::Bool = false,
)::Union{AbstractVector{Bool}, BitVector}
    return daf_get_axis_vector(daf; axis, query_suffix = ": $(escape_value(property))", via, empty_value, entries)
end

"""
    daf_fill_boolean!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = property,
        empty_value::Bool = false,
        show_legend::Bool = false,
    )::Nothing

Fill the `sinks` with the Boolean `property` of each of the `entries` of the `daf` `axis` (see
[`daf_get_boolean_vector`](@ref)), shown by [`put_boolean_configuration!`](@ref), and name the entities after the
`entries`. If left out, the `entries` are the names the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_boolean!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = property),
    empty_value::Bool = false,
    show_legend::Bool = false,
)::Nothing
    value_per_entry = daf_get_boolean_vector(daf; axis, property, entries, via, empty_value)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_boolean_values!(sinks, value_per_entry; name_per_entry, title, show_legend)
    end
    return nothing
end

define_bucket_data_sources(;
    get_function = :daf_get_boolean_vector,
    put_values_function = :put_boolean_values!,
    get_keywords = BOOLEAN_GET_KEYWORDS,
    put_keywords = BOOLEAN_PUT_KEYWORDS,
    table = (
        (; property = "is_lateral", axis = "gene", doc = "Whether each gene is lateral."),
        (; property = "is_marker", axis = "gene", doc = "Whether each gene is a marker gene."),
        (;
            property = "is_transcription_factor",
            axis = "gene",
            doc = "Whether each gene is a transcription factor (binds to DNA).",
        ),
        (;
            property = "is_regulator",
            axis = "gene",
            doc = "Whether each gene regulates the expression of other genes.",
        ),
        (; property = "is_forbidden", axis = "gene", doc = "Whether each gene is forbidden."),
        (; property = "is_skeleton", axis = "gene", doc = "Whether each gene is a skeleton gene."),
        (;
            property = "is_correlated_with_skeleton",
            axis = "gene",
            doc = "Whether each gene is correlated with some skeleton gene.",
        ),
        (; property = "is_mitochondrial", axis = "gene", doc = "Whether each gene is mitochondrial."),
        (; property = "is_ribosomal", axis = "gene", doc = "Whether each gene is ribosomal."),
        (; property = "is_excluded", axis = "gene", doc = "Whether each gene is excluded."),
    ),
)

"""
    daf_get_is_pertinent_marker_vector(
        daf::DafReader;
        axis::AbstractString = "gene",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Bool = false,
    )::Union{AbstractVector{Bool}, BitVector}

Whether each gene is a pertinent marker: a marker gene (see [`daf_get_is_marker_vector`](@ref)) which isn't lateral (see
[`daf_get_is_lateral_vector`](@ref)). The keywords are as theirs. An entry whose `via` chain breaks gets the
`empty_value`. If left out, the `entries` are the whole axis.
"""
@documented Base.@nospecializeinfer function daf_get_is_pertinent_marker_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "gene"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    empty_value::Bool = false,
)::Union{AbstractVector{Bool}, BitVector}
    is_marker_per_entry = daf_get_is_marker_vector(daf; axis, entries, via, empty_value)
    # A broken chain gives the opposite to the lateral flag, so the result gives it the `empty_value`.
    is_lateral_per_entry = daf_get_is_lateral_vector(daf; axis, entries, via, empty_value = !empty_value)
    return @barrier begin
        is_marker_per_entry .& .!is_lateral_per_entry
    end
end

"""
    daf_fill_gene_expression!(
        sinks::VectorDataSinks,
        daf::DafReader;
        gene::AbstractString,
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
        percent::Bool = true,
        title::Maybe{AbstractString} = percent ? "\$(gene) percent" : "\$(gene) fraction",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = percent ? EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS :
                                        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the `gene` expression level (linear fraction) per each of the `entries` of some `daf` `axis`, and
name the entities after the `entries`, by [`put_expression_level_values!`](@ref).
"""
@documented Base.@nospecializeinfer function daf_fill_gene_expression!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    percent::Bool = true,
    @nospecialize(title::Maybe{AbstractString} = percent ? "$(gene) percent" : "$(gene) fraction"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    hover_format::Maybe{HoverFormat} = if percent
        EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS  # ONLY SEEMS UNTESTED
    else
        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS
    end,
)::Nothing
    expression_per_entry = daf_get_gene_expression_vector(daf; gene, axis, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_expression_level_values!(
            sinks,
            expression_per_entry;
            name_per_entry,
            title,
            gene_fraction_regularization,
            percent,
            show_legend,
            log_base,
            hover_format,
        )
    end
    return nothing
end

"""
    daf_get_gene_expression_vector(
        daf::DafReader;
        gene::AbstractString,
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:AbstractFloat}

Get the vector of the `gene` expression level (linear fraction) per each of the `entries` of some `daf` `axis`. If
left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_gene_expression_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:AbstractFloat}
    return daf_get_axis_vector(daf; axis, query_suffix = ":: linear_fraction @ gene = $(escape_value(gene))", entries)
end

"""
    daf_get_gene_correlation_vector(
        daf::DafReader;
        gene::AbstractString,
        axis::AbstractString = "base_block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:AbstractFloat}

Get the correlation of the `gene` between the cells of the neighborhood of each of the `entries` of some `daf` `axis`
and their punctuated metacells. A zero is the gene saying nothing about that entry, rather than a correlation which
happens to be zero. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_gene_correlation_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "base_block"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:AbstractFloat}
    return daf_get_axis_vector(
        daf;
        axis,
        query_suffix = ":: correlation_between_base_neighborhood_cells_and_punctuated_metacells " *
                       "@ gene = $(escape_value(gene))",
        entries,
    )
end

"""
    daf_get_gene_is_correlated_vector(
        daf::DafReader;
        gene::AbstractString,
        axis::AbstractString = "base_block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::Union{AbstractVector{Bool}, BitVector}

Get whether the `gene` correlates (see [`daf_get_gene_correlation_vector`](@ref)) in each of the `entries` of some `daf`
`axis`. A zero correlation is the gene saying nothing about the entry, so such an entry is not correlated. A gene which
correlates in no entry has nothing to show, which is an error. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_gene_is_correlated_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "base_block"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::Union{AbstractVector{Bool}, BitVector}
    correlation_per_entry = daf_get_gene_correlation_vector(daf; gene, axis, entries)
    return @barrier begin
        is_correlated_per_entry = correlation_per_entry .!= 0
        if !any(is_correlated_per_entry)
            throw(ArgumentError("no $(axis) correlates the gene: $(gene)\nof the daf data: $(daf.name)"))
        end
        is_correlated_per_entry
    end
end

"""
    daf_fill_gene_correlation!(
        sinks::VectorDataSinks,
        daf::DafReader;
        gene::AbstractString,
        axis::AbstractString = "base_block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = "correlation",
        show_legend::Bool = true,
        hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the correlation of the `gene` per each of the `entries` of some `daf` `axis`, shown by
[`put_correlation_configuration!`](@ref), and name the entities after the `entries`. If left out, the `entries` are the
names the sinks hold, or else the whole axis.
"""
Base.@nospecializeinfer function daf_fill_gene_correlation!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "base_block"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(title::Maybe{AbstractString} = "correlation"),
    show_legend::Bool = true,
    @nospecialize(hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_gene_correlation_vector(daf; gene, axis, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_correlation_values!(sinks, value_per_entry; name_per_entry, title, show_legend, hover_format)
    end
    return nothing
end

"""
    sharpened_get_changed_genes_report(;
        daf::DafReader,
        base_daf::DafReader,
        regulators_count::Integer = 5,
        genes_count::Integer = 30,
        by_improved::Bool,
    )::DataFrame

Get the rows of the gene report (see
[`compute_gene_report`](@extref Metacells Metacells.AnalyzeGenes.compute_gene_report)) of the `genes_count` genes whose
correlation with their cells the `daf` metacells changed in the most of the base blocks of the `base_daf`. The change
is improved if `by_improved`, and degraded otherwise. The report lists the `regulators_count` regulators each gene is
most often in a module with.

The rows are in ascending order of the change, so the most changed gene is the last. Genes which changed in equally
many base blocks are in the order of the report, which is their marker rank.
"""
Base.@nospecializeinfer function sharpened_get_changed_genes_report(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(regulators_count::Integer = 5),
    @nospecialize(genes_count::Integer = 30),
    by_improved::Bool,
)::DataFrame
    @assert genes_count > 0
    @assert regulators_count >= 0
    report = compute_gene_report(; daf, base_daf, regulators_count)  # NOJET
    return get_top_changed_genes_report(report; genes_count, by_improved)
end

# The `genes_count` genes of the `report` which changed in the most base blocks, on the improved or the degraded side.
# They are in ascending order, because the bars of a horizontal graph run from the bottom up, and the gene the graph is
# named for belongs at its top. A stable sort of a report which arrives in marker rank order means genes which moved in
# equally many base blocks are ranked by how good a marker they are, rather than by whatever the sort happens to do.
Base.@nospecializeinfer function get_top_changed_genes_report(
    report::DataFrame;
    @nospecialize(genes_count::Integer),
    by_improved::Bool,
)::DataFrame
    sorted_report = sort(report, by_improved ? "imp_f" : "deg_f"; alg = MergeSort)
    return last(sorted_report, genes_count)
end

"""
    sharpened_get_gene_correlation_change_vector(;
        daf::DafReader,
        base_daf::DafReader,
        gene::AbstractString,
        axis::AbstractString = "base_block",
        base_axis::AbstractString = "base_block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:AbstractFloat}

Get how much the correlation of the `gene` changed between the `base_daf` and the `daf`, per each of the `entries`. A
value above zero is an entry whose metacells describe the gene better than the base does.

The same entries are the `axis` of the `daf` and the `base_axis` of the `base_daf`. They must therefore list the same
names in the same order. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function sharpened_get_gene_correlation_change_vector(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "base_block"),
    @nospecialize(base_axis::AbstractString = "base_block"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:AbstractFloat}
    stored_entries = axis_vector(daf, axis)
    stored_base_entries = axis_vector(base_daf, base_axis)
    @assert @barrier begin
        stored_entries == stored_base_entries
    end
    correlation_per_entry = daf_get_gene_correlation_vector(daf; gene, axis, entries)
    base_correlation_per_entry = daf_get_gene_correlation_vector(base_daf; gene, axis = base_axis, entries)
    return @barrier begin
        correlation_per_entry .- base_correlation_per_entry
    end
end

# The keywords of the correlation bucket's get and of its `put_correlation_values!`, other than the ones every
# generated data source takes.
const CORRELATION_GET_KEYWORDS = (:(empty_value::Real = 0),)
const CORRELATION_PUT_KEYWORDS =
    (:(show_legend::Bool = true), :(hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS))

"""
    daf_get_correlation_vector(
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Real = 0,
    )::AbstractVector{<:Real}

Get the correlation `property` of each of the `entries` of the `daf` `axis`. By specifying `via`, it is possible to
access an indirect correlation. An entry whose `via` chain breaks gets the `empty_value`, which by default means no
correlation. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_correlation_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::Real = 0),
)::AbstractVector{<:Real}
    return daf_get_axis_vector(daf; axis, query_suffix = ": $(escape_value(property))", via, empty_value, entries)
end

"""
    daf_fill_correlation!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = property,
        empty_value::Real = 0,
        show_legend::Bool = true,
        hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the correlation `property` of each of the `entries` of the `daf` `axis` (see
[`daf_get_correlation_vector`](@ref)), shown by [`put_correlation_configuration!`](@ref), and name the entities after
the `entries`. If left out, the `entries` are the names the sinks hold, or else the whole axis.
"""
Base.@nospecializeinfer function daf_fill_correlation!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = property),
    @nospecialize(empty_value::Real = 0),
    show_legend::Bool = true,
    @nospecialize(hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = daf_get_correlation_vector(daf; axis, property, entries, via, empty_value)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_correlation_values!(sinks, value_per_entry; name_per_entry, title, show_legend, hover_format)
    end
    return nothing
end

define_bucket_data_sources(;
    get_function = :daf_get_correlation_vector,
    put_values_function = :put_correlation_values!,
    get_keywords = CORRELATION_GET_KEYWORDS,
    put_keywords = CORRELATION_PUT_KEYWORDS,
    table = (
        (;
            property = "correlation_between_cells_and_punctuated_metacells",
            axis = "gene",
            title = "cells correlation",
            doc = "The correlation of each gene between the cells and their punctuated metacells.",
        ),
        (;
            property = "correlation_between_cells_and_projected_punctuated_metacells",
            axis = "gene",
            title = "projected cells correlation",
            doc = "The correlation of each gene between the cells and their projected punctuated metacells.",
        ),
        (;
            property = "correlation_between_cells_and_projected_metacells",
            axis = "gene",
            title = "projection correlation",
            doc = "The correlation of each gene between the query cells and their projected atlas metacells.",
        ),
    ),
)

"""
    sharpened_fill_gene_correlation_change!(
        sinks::VectorDataSinks;
        daf::DafReader,
        base_daf::DafReader,
        gene::AbstractString,
        axis::AbstractString = "base_block",
        base_axis::AbstractString = "base_block",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = "correlation change",
        show_legend::Bool = true,
        hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with how much the correlation of the `gene` changed between the `base_daf` and the `daf`, per each of
the `entries`, and name the entities after them. If left out, the `entries` are the names the sinks hold, or else the
whole axis.
"""
Base.@nospecializeinfer function sharpened_fill_gene_correlation_change!(
    @nospecialize(sinks::VectorDataSinks);
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    @nospecialize(gene::AbstractString),
    @nospecialize(axis::AbstractString = "base_block"),
    @nospecialize(base_axis::AbstractString = "base_block"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(title::Maybe{AbstractString} = "correlation change"),
    show_legend::Bool = true,
    @nospecialize(hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS),
)::Nothing
    value_per_entry = sharpened_get_gene_correlation_change_vector(; daf, base_daf, gene, axis, base_axis, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_correlation_values!(sinks, value_per_entry; name_per_entry, title, show_legend, hover_format)
    end
    return nothing
end

"""
    daf_fill_genes_expression_matrix!(
        sinks::MatrixDataSinks,
        daf::DafReader;
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
        percent::Bool = true,
        title::Maybe{AbstractString} = percent ? "percent" : "fraction",
        show_legend::Bool = true,
        log_base::Maybe{LogBase} = Log10Base,
        hover_format::Maybe{HoverFormat} = percent ? EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS :
                                        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the `genes` expression level (linear fraction) per each of the `entries` of some `daf` `axis`,
shown by [`put_expression_level_configuration!`](@ref), and name the rows and the columns. The `genes` are the rows
and the `entries` are the columns. The hovers show each value by the `hover_format`, followed by its exponent in the
`log_base` (if any), by `SomeGraphs`' `log_hover_format`. If left out, the `genes` are the row names the sinks hold, or
else all the genes, and the `entries` are the names the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_genes_expression_matrix!(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_row_entries(
            sinks,
            daf,
            "gene",
        )
    ),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_column_entries(
            sinks,
            daf,
            axis,
        )
    ),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    percent::Bool = true,
    @nospecialize(title::Maybe{AbstractString} = percent ? "percent" : "fraction"),
    show_legend::Bool = true,
    @nospecialize(log_base::Maybe{LogBase} = Log10Base),
    hover_format::Maybe{HoverFormat} = if percent
        EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS  # ONLY SEEMS UNTESTED
    else
        EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS
    end,
)::Nothing
    expression_per_gene_per_entry = daf_get_genes_expression_matrix(daf; genes, axis, entries)
    @barrier begin
        put_expression_level_matrix_values!(
            sinks,
            expression_per_gene_per_entry;
            title,
            gene_fraction_regularization,
            percent,
            show_legend,
            log_base,
            hover_format,
        )
    end
    daf_fill_axes_names_data!(
        sinks,
        daf;
        rows_axis = "gene",
        columns_axis = axis,
        row_entries = genes,
        column_entries = entries,
    )
    return nothing
end

"""
    daf_get_genes_expression_matrix(
        daf::DafReader;
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene"),
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractMatrix{<:AbstractFloat}

Get the matrix of the `genes` expression level (linear fraction) per each of the `entries` of some `daf` `axis`. The
`genes` are the rows and the `entries` are the columns. If left out, the `genes` are all the genes, and the `entries`
are the whole axis.
"""
Base.@nospecializeinfer function daf_get_genes_expression_matrix(
    @nospecialize(daf::DafReader);
    @nospecialize(genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene")),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractMatrix{<:AbstractFloat}
    return daf_get_axes_matrix(
        daf;
        rows_axis = "gene",
        columns_axis = axis,
        query_suffix = ":: linear_fraction",
        row_entries = genes,
        column_entries = entries,
    )
end

"""
    daf_fill_umap!(
        sinks::VectorDataSinks,
        daf::DafReader;
        coordinate::AbstractString,
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = "umap_\$(coordinate)",
    )::Nothing

Fill the `sinks` with the UMAP `coordinate` per each of the `entries` of some `daf` `axis`, and name the entities after
the `entries`, by [`put_coordinates_values!`](@ref). If left out, the `entries` are the names the sinks hold, or else
the whole axis.
"""
Base.@nospecializeinfer function daf_fill_umap!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(coordinate::AbstractString),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(title::Maybe{AbstractString} = "umap_$(coordinate)"),
)::Nothing
    umap_per_entry = daf_get_umap_vector(daf; coordinate, axis, entries)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_coordinates_values!(sinks, umap_per_entry; name_per_entry, title)
    end
    return nothing
end

"""
    daf_get_umap_vector(
        daf::DafReader;
        coordinate::AbstractString,
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:AbstractFloat}

Get the vector of the UMAP `coordinate` per each of the `entries` of some `daf` `axis`. If left out, the `entries` are
the whole axis.
"""
Base.@nospecializeinfer function daf_get_umap_vector(
    @nospecialize(daf::DafReader);
    coordinate::AbstractString,
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:AbstractFloat}
    return daf_get_axis_vector(daf; axis, query_suffix = ": $(escape_value("umap_$(coordinate)"))", entries)
end

"""
    daf_fill_genes_fold_matrix!(
        sinks::MatrixDataSinks,
        daf::DafReader;
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        max_fold::Real = MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS,
        significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS,
        minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS,
        title::Maybe{AbstractString} = "fold from median",
        show_legend::Bool = true,
        hover_format::Maybe{HoverFormat} = FOLD_HOVER_FORMAT_FOR_GRAPHS,
    )::Nothing

Fill the `sinks` with the `genes` fold (log base-2 minus the median) per each of the `entries` of some `daf` `axis`, by
[`put_fold_matrix_values!`](@ref), and name the rows and the columns. The `genes` are the rows and the `entries` are the
columns. This is based on the `log_linear_fraction` per gene per `axis`, which is already a log, so there's no
regularization to apply here. The folds are pruned by the `significant_fold` and the `minimal_fold` (see
[`daf_get_genes_fold_matrix`](@ref)). If left out, the `genes` are the row names the sinks hold, or else all the genes,
and the `entries` are the names the sinks hold, or else the whole axis.
"""
Base.@nospecializeinfer function daf_fill_genes_fold_matrix!(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_row_entries(
            sinks,
            daf,
            "gene",
        )
    ),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_column_entries(
            sinks,
            daf,
            axis,
        )
    ),
    @nospecialize(max_fold::Real = MAX_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS),
    @nospecialize(title::Maybe{AbstractString} = "fold from median"),
    show_legend::Bool = true,
    hover_format::Maybe{HoverFormat} = FOLD_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    fold_per_gene_per_entry = daf_get_genes_fold_matrix(daf; genes, axis, entries, significant_fold, minimal_fold)
    @barrier begin
        put_fold_matrix_values!(sinks, fold_per_gene_per_entry; title, max_fold, show_legend, hover_format)
    end
    daf_fill_axes_names_data!(
        sinks,
        daf;
        rows_axis = "gene",
        columns_axis = axis,
        row_entries = genes,
        column_entries = entries,
    )
    return nothing
end

"""
    daf_get_genes_fold_matrix(
        daf::DafReader;
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene"),
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS,
        minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS,
    )::AbstractMatrix{<:AbstractFloat}

Get the matrix of the `genes` fold (log base-2 minus the median) per each of the `entries` of some `daf` `axis`. The
`genes` are the rows and the `entries` are the columns. This is based on the `log_linear_fraction` per gene per `axis`.
The median of each gene is taken across the `entries`, by `DataAxesFormats`' `Centered`. If left out, the `genes` are
all the genes, and the `entries` are the whole axis.

Unless the `significant_fold` is `nothing`, the folds are pruned by `DataAxesFormats`' `Significant`, gene by gene. All
the folds of a gene with no fold whose absolute value is at least the `significant_fold` are 0. In any other gene, the
folds whose absolute value is below the `minimal_fold` are 0. A `minimal_fold` above the `significant_fold` is an error.

For all the entries of the `axis`, this is a cached query. Without the `significant_fold`, a repeated get returns the
same folds until a write changes the `log_linear_fraction`.
"""
Base.@nospecializeinfer function daf_get_genes_fold_matrix(
    @nospecialize(daf::DafReader);
    @nospecialize(genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene")),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS,
    minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS,
)::AbstractMatrix{<:AbstractFloat}
    if significant_fold !== nothing && minimal_fold > significant_fold
        throw(ArgumentError("minimal_fold: $(minimal_fold) is above the significant_fold: $(significant_fold)"))
    end
    # `Centered` and `Significant` work on each column, so the genes are the columns until the final transpose.
    if query_indices(daf, axis, entries) === nothing
        query_suffix = ":: log_linear_fraction % Centered"
        if significant_fold !== nothing
            query_suffix *= " % Significant high $(Float64(significant_fold)) low $(Float64(minimal_fold))"
        end
        fold_per_entry_per_gene =
            daf_get_axes_matrix(daf; rows_axis = axis, columns_axis = "gene", query_suffix, column_entries = genes)
    else
        log_linear_fraction_per_entry_per_gene = daf_get_axes_matrix(
            daf;
            rows_axis = axis,
            columns_axis = "gene",
            query_suffix = ":: log_linear_fraction",
            row_entries = entries,
            column_entries = genes,
        )
        arguments = (significant_fold, minimal_fold)
        fold_per_entry_per_gene = (@barrier begin
            memoized(
                daf_get_genes_fold_matrix,
                (log_linear_fraction_per_entry_per_gene,),
                arguments,
            ) do
                return columns_folds(log_linear_fraction_per_entry_per_gene, arguments...)
            end
        end)::AbstractMatrix{<:AbstractFloat}
    end
    return @barrier begin
        transpose(fold_per_entry_per_gene)
    end
end

# The fold of each column of the `log_linear_fraction_per_row_per_column`, as the query of `daf_get_genes_fold_matrix`
# computes it for the whole axis. A function barrier for the type of the matrix.
function columns_folds(
    log_linear_fraction_per_row_per_column::AbstractMatrix{<:AbstractFloat},
    significant_fold::Maybe{Real},
    minimal_fold::Real,
)::AbstractMatrix{<:AbstractFloat}
    fold_per_row_per_column = compute_eltwise(Centered(), log_linear_fraction_per_row_per_column)  # NOJET
    if significant_fold === nothing
        return fold_per_row_per_column
    else
        return compute_eltwise(Significant(; high = significant_fold, low = minimal_fold), fold_per_row_per_column)
    end
end

"""
    daf_get_is_significant_gene_vector(
        daf::DafReader;
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene"),
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        significant_fold::Real = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS,
        minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS,
    )::AbstractVector{Bool}

Get whether each of the `genes` has a fold (see [`daf_get_genes_fold_matrix`](@ref)) whose absolute value is at least
the `significant_fold`, in any of the `entries` of the `daf` `axis`. This is a mask of the rows of the genes' fold
matrix, which hides the genes with nothing to show. It is an error if no gene has such a fold, since the mask would then
hide every row, and if the `significant_fold` is negative.

The `minimal_fold` doesn't change the mask. It is given so the get asks for the same folds as a fill of the matrix
with the same keywords, and so shares their cached query. If left out, the `genes` are all the genes, and the `entries`
are the whole axis.
"""
Base.@nospecializeinfer function daf_get_is_significant_gene_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, "gene")),
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    significant_fold::Real = SIGNIFICANT_FOLD_FROM_MEDIAN_FOR_GRAPHS,
    minimal_fold::Real = MINIMAL_FOLD_FROM_MEDIAN_FOR_GRAPHS,
)::AbstractVector{Bool}
    if significant_fold < 0
        throw(ArgumentError("negative significant_fold: $(significant_fold)"))
    end
    fold_per_gene_per_entry = daf_get_genes_fold_matrix(daf; genes, axis, entries, significant_fold, minimal_fold)
    return (@barrier begin
        is_significant_per_gene = is_nonzero_per_row(fold_per_gene_per_entry)
        if !any(is_significant_per_gene)
            throw(
                ArgumentError("no gene has a fold of at least the significant_fold: $(significant_fold)"),
            )
        end
        is_significant_per_gene
    end)::AbstractVector{Bool}
end

# Whether each row of a matrix of pruned folds has a fold other than 0. The pruning sets every fold of a gene with no
# significant fold to 0, and keeps the significant folds of any other gene, so this is whether the gene has a
# significant fold. The same matrix gives the same read-only mask.
function is_nonzero_per_row(fold_per_row_per_column::AbstractMatrix)::AbstractVector{Bool}
    is_nonzero_per_matrix_row = memoized(is_nonzero_per_row, (fold_per_row_per_column,), ()) do
        return vec(any(!=(0), fold_per_row_per_column; dims = 2))
    end
    return is_nonzero_per_matrix_row::AbstractVector{Bool}
end

"""
    daf_get_differential_expression_report(
        daf::DafReader;
        axis::AbstractString = "metacell",
        x_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        y_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = daf_get_is_marker_vector(daf),
        gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
        min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    )::DataFrame

Compare the expression of the `genes` between two groups of entries of the `daf` `axis`: the `x_entries` and the
`y_entries`. Each of these is given by names, indices or a mask, like the `genes`. Neither group may be empty, and they
may not share an entry. If left out, the `genes` are the marker genes.

Each group pools its entries. The UMIs of a gene in a group are the sum of its `UMIs` in the group's entries. Its
fraction in the group is these UMIs divided by the sum of the entries' `total_UMIs`. The fold of a gene is the log base
2 of its fraction in Y over its fraction in X, each regularized by the `gene_fraction_regularization`. The q value of a
gene is the false discovery rate of a chi-squared test of its UMIs in the two groups (by `TanayLabUtilities`'
`chi_squared`). It is corrected over all the genes of the `daf`, not only the `genes`.

The test treats the UMIs of each group as one sample. So a q value says whether the gene differs between these exact
entries, not between the populations they were taken from. With many UMIs even a small difference is significant, so in
large groups most genes are. The fold says how large the difference is.

The report has a row for each of the `genes` whose UMIs in the two groups add up to at least
`min_significant_gene_UMIs`. Its columns are `gene` (the name), `x_UMIs`, `y_UMIs`, `x_fraction`, `y_fraction`,
`fold`, `q_value` and `is_lateral`.
"""
@documented Base.@nospecializeinfer function daf_get_differential_expression_report(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(x_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
    @nospecialize(y_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
    @nospecialize(
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = daf_get_is_marker_vector(daf)
    ),
    @nospecialize(gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS),
    @nospecialize(min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS),
)::DataFrame
    x_indices = entries_index_vector(daf, axis, x_entries)
    y_indices = entries_index_vector(daf, axis, y_entries)
    for (group, indices) in (("X", x_indices), ("Y", y_indices))
        if isempty(indices)
            throw(ArgumentError("the $(group) entries of the $(axis) are empty\nof the daf data: $(daf.name)"))
        end
    end
    shared_indices = intersect(x_indices, y_indices)
    if !isempty(shared_indices)
        stored_names = axis_vector(daf, axis)
        shared_names = (@barrier begin
            join(stored_names[shared_indices], ", ")
        end)::String
        throw(ArgumentError("the X and Y entries share the $(axis): $(shared_names)\nof the daf data: $(daf.name)"))
    end

    stored_UMIs_per_gene_per_entry = get_matrix(daf, "gene", axis, "UMIs")
    stored_gene_names = axis_vector(daf, "gene")
    total_UMIs_per_entry = daf_get_axis_vector(daf; axis, query_suffix = ": total_UMIs")
    is_lateral_per_gene = daf_get_is_lateral_vector(daf)
    is_marker_per_gene = daf_get_is_marker_vector(daf)
    gene_indices = entries_index_vector(daf, "gene", genes)
    arguments = (
        memoized_indices(x_indices),
        memoized_indices(y_indices),
        memoized_indices(gene_indices),
        gene_fraction_regularization,
        min_significant_gene_UMIs,
    )
    return (@barrier begin
        UMIs_per_gene_per_entry = stored_UMIs_per_gene_per_entry.array
        inputs = (
            UMIs_per_gene_per_entry,
            stored_gene_names,
            total_UMIs_per_entry,
            is_lateral_per_gene,
            is_marker_per_gene,
        )
        memoized(daf_get_differential_expression_report, inputs, arguments) do
            get_differential_expression_report_of_UMIs(;
                gene_names = stored_gene_names,
                x_UMIs_per_gene = group_UMIs_per_gene(UMIs_per_gene_per_entry, x_indices),
                y_UMIs_per_gene = group_UMIs_per_gene(UMIs_per_gene_per_entry, y_indices),
                x_total_UMIs = sum(total_UMIs_per_entry[x_indices]),
                y_total_UMIs = sum(total_UMIs_per_entry[y_indices]),
                is_lateral_per_gene,
                is_marker_per_gene,
                genes = gene_indices,
                gene_fraction_regularization,
                min_significant_gene_UMIs,
            )
        end
    end)::DataFrame
end

"""
    get_differential_expression_report_of_UMIs(;
        gene_names::AbstractVector{<:AbstractString},
        x_UMIs_per_gene::AbstractVector{<:Real},
        y_UMIs_per_gene::AbstractVector{<:Real},
        x_total_UMIs::Real,
        y_total_UMIs::Real,
        is_lateral_per_gene::AbstractVector{Bool},
        is_marker_per_gene::AbstractVector{Bool},
        genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = is_marker_per_gene,
        gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
        min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    )::DataFrame

Compare the expression of the `genes` between two groups, given the UMIs each group holds. The `x_UMIs_per_gene` and
the `y_UMIs_per_gene` are the UMIs of each of the `gene_names` in each group. The `x_total_UMIs` and the `y_total_UMIs`
are the total UMIs of each group. The `is_lateral_per_gene` says which of the genes are lateral, and the
`is_marker_per_gene` says which are markers. The `genes` are given by names, indices or a mask. If left out, the `genes`
are the marker genes (`is_marker_per_gene`).

This computes the report described in [`daf_get_differential_expression_report`](@ref), which calls it after pooling the
UMIs of two groups of entries of a `daf`. The q values are corrected over all the `gene_names`, so the vectors cover
all the genes, not only the `genes`.
"""
@documented Base.@nospecializeinfer function get_differential_expression_report_of_UMIs(;
    gene_names::AbstractVector{<:AbstractString},
    x_UMIs_per_gene::AbstractVector{<:Real},
    y_UMIs_per_gene::AbstractVector{<:Real},
    x_total_UMIs::Real,
    y_total_UMIs::Real,
    is_lateral_per_gene::AbstractVector{Bool},
    is_marker_per_gene::AbstractVector{Bool},
    @nospecialize(genes::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = is_marker_per_gene),
    gene_fraction_regularization::Real = GENE_FRACTION_REGULARIZATION_FOR_GRAPHS,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
)::DataFrame
    n_genes = length(gene_names)
    @assert length(x_UMIs_per_gene) == n_genes
    @assert length(y_UMIs_per_gene) == n_genes
    @assert length(is_lateral_per_gene) == n_genes
    @assert length(is_marker_per_gene) == n_genes
    @assert x_total_UMIs > 0
    @assert y_total_UMIs > 0

    q_value_per_gene = chi_squared(x_UMIs_per_gene, y_UMIs_per_gene)[:, 3]
    # `names_index_vector` loops over the `genes`, so it specializes on them.
    selected_gene_indices = Core.invokelatest(names_index_vector, gene_names, genes)::Vector{Int}  # NOFLOSS
    gene_indices = Int[
        gene_index for gene_index in selected_gene_indices if
        x_UMIs_per_gene[gene_index] + y_UMIs_per_gene[gene_index] >= min_significant_gene_UMIs
    ]
    x_UMIs = x_UMIs_per_gene[gene_indices]
    y_UMIs = y_UMIs_per_gene[gene_indices]
    x_fraction = Float32.(x_UMIs ./ x_total_UMIs)
    y_fraction = Float32.(y_UMIs ./ y_total_UMIs)
    regularization = Float32(gene_fraction_regularization)
    fold = log2.((y_fraction .+ regularization) ./ (x_fraction .+ regularization))
    return DataFrame(;
        gene = gene_names[gene_indices],
        x_UMIs,
        y_UMIs,
        x_fraction,
        y_fraction,
        fold,
        q_value = q_value_per_gene[gene_indices],
        is_lateral = is_lateral_per_gene[gene_indices],
    )
end

"""
    de_report_get_significance_vector(
        report::DataFrame;
        max_q_value::Real = 0.05,
        significant_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
    )::AbstractVector{<:AbstractString}

Get the significance of each gene of a differential expression `report` (see
[`daf_get_differential_expression_report`](@ref)). A gene is significant if its q value is below the `max_q_value` and
the absolute value of its fold is at least the `significant_fold` (log base 2), or by its q value alone if the
`significant_fold` is `nothing`. A gene which isn't significant is `not significant`. A significant gene is
`significant (lateral)` if it is lateral, and `significant (pertinent)` otherwise. If none of the genes is lateral, the
significant genes are just `significant`.

It is an error if the `max_q_value` isn't positive, or if the `significant_fold` is negative.
"""
Base.@nospecializeinfer function de_report_get_significance_vector(
    @nospecialize(report::DataFrame);
    @nospecialize(max_q_value::Real = 0.05),
    @nospecialize(significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
)::AbstractVector{<:AbstractString}
    check_significance_rule(max_q_value, significant_fold)
    return significance_per_gene(
        report[!, "fold"],
        report[!, "q_value"],
        report[!, "is_lateral"],
        Float64(max_q_value),
        significant_fold === nothing ? nothing : Float64(significant_fold),
    )
end

"""
    de_report_get_fold_rank_vector(
        report::DataFrame;
        max_q_value::Real = 0.05,
        significant_fold::Maybe{Real} = $(SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
    )::AbstractVector{<:Integer}

Get the fold rank of each gene of a differential expression `report` (see
[`daf_get_differential_expression_report`](@ref)): its position among the significant genes sorted by their folds,
counted from the nearer end, so the genes with the lowest and the highest folds are both 1. A gene which isn't
significant (see [`de_report_get_significance_vector`](@ref)) is 0. Genes of equal folds keep their order in the report.

It is an error if the `max_q_value` isn't positive, or if the `significant_fold` is negative.
"""
Base.@nospecializeinfer function de_report_get_fold_rank_vector(
    @nospecialize(report::DataFrame);
    @nospecialize(max_q_value::Real = 0.05),
    @nospecialize(significant_fold::Maybe{Real} = SIGNIFICANT_FOLD_BETWEEN_GROUPS_FOR_GRAPHS),
)::AbstractVector{<:Integer}
    check_significance_rule(max_q_value, significant_fold)
    return fold_rank_per_gene(
        report[!, "fold"],
        report[!, "q_value"],
        Float64(max_q_value),
        significant_fold === nothing ? nothing : Float64(significant_fold),
    )
end

# Refuse a significance rule whose `max_q_value` isn't positive, or whose `significant_fold` is negative.
Base.@nospecializeinfer function check_significance_rule(
    @nospecialize(max_q_value::Real),
    @nospecialize(significant_fold::Maybe{Real}),
)::Nothing
    if max_q_value <= 0
        throw(ArgumentError("non-positive max_q_value: $(max_q_value)"))
    end
    if significant_fold !== nothing && significant_fold < 0
        throw(ArgumentError("negative significant_fold: $(significant_fold)"))
    end
    return nothing
end

# Whether each gene of a differential expression report is significant (see `de_report_get_significance_vector`).
function is_significant_per_gene(
    fold_per_gene::AbstractVector{<:Real},
    q_value_per_gene::AbstractVector{<:Real},
    max_q_value::Float64,
    significant_fold::Maybe{Float64},
)::AbstractVector{Bool}
    if significant_fold === nothing
        return q_value_per_gene .< max_q_value
    else
        return (q_value_per_gene .< max_q_value) .& (abs.(fold_per_gene) .>= significant_fold)
    end
end

# The significance of each gene of a differential expression report (see `de_report_get_significance_vector`). The
# same columns give the same read-only vector.
function significance_per_gene(
    fold_per_gene::AbstractVector{<:Real},
    q_value_per_gene::AbstractVector{<:Real},
    is_lateral_per_gene::AbstractVector{Bool},
    max_q_value::Float64,
    significant_fold::Maybe{Float64},
)::AbstractVector{<:AbstractString}
    inputs = (fold_per_gene, q_value_per_gene, is_lateral_per_gene)
    significance_per_report_gene = memoized(significance_per_gene, inputs, (max_q_value, significant_fold)) do
        is_significant_per_report_gene =
            is_significant_per_gene(fold_per_gene, q_value_per_gene, max_q_value, significant_fold)
        pertinent = any(is_lateral_per_gene) ? "significant (pertinent)" : "significant"
        return String[
            if !is_significant
                "not significant"
            elseif is_lateral
                "significant (lateral)"
            else
                pertinent
            end for (is_significant, is_lateral) in zip(is_significant_per_report_gene, is_lateral_per_gene)
        ]
    end
    return significance_per_report_gene::AbstractVector{<:AbstractString}
end

# The fold rank of each gene of a differential expression report (see `de_report_get_fold_rank_vector`). The same
# columns give the same read-only vector. The ranks are `Int32`, as the template's integers are, so a constructor takes
# them as they are, rather than a copy.
function fold_rank_per_gene(
    fold_per_gene::AbstractVector{<:Real},
    q_value_per_gene::AbstractVector{<:Real},
    max_q_value::Float64,
    significant_fold::Maybe{Float64},
)::AbstractVector{<:Integer}
    inputs = (fold_per_gene, q_value_per_gene)
    fold_rank_per_report_gene = memoized(fold_rank_per_gene, inputs, (max_q_value, significant_fold)) do
        significant_indices =
            findall(is_significant_per_gene(fold_per_gene, q_value_per_gene, max_q_value, significant_fold))
        n_significant = length(significant_indices)
        fold_order = sortperm(fold_per_gene[significant_indices]; alg = MergeSort)
        rank_per_report_gene = zeros(Int32, length(fold_per_gene))
        for (position, order_index) in enumerate(fold_order)
            rank_per_report_gene[significant_indices[order_index]] = min(position, n_significant - position + 1)
        end
        return rank_per_report_gene
    end
    return fold_rank_per_report_gene::AbstractVector{<:Integer}
end

# The indices of the `entries` among the `names`, given by their names, their indices or a mask, as a vector of
# indices.
function names_index_vector(
    names::AbstractVector{<:AbstractString},
    entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
)::Vector{Int}
    if eltype(entries) == Bool
        @assert length(entries) == length(names)
        return findall(entries)
    elseif eltype(entries) <: Integer
        return collect(Int, entries)
    else
        index_per_name = Dict{String, Int}(String(name) => index for (index, name) in enumerate(names))
        return Int[index_per_name[String(name)] for name in entries]
    end
end

# The UMIs of each gene in a group of entries: the sum of its `UMIs_per_gene_per_entry` in the entries of the
# `indices`. The sums are 64-bit, since a gene's UMIs in a large group may pass 2^32. A sparse matrix (e.g. of cells)
# is summed over its nonzeros, and never made dense.
function group_UMIs_per_gene(
    UMIs_per_gene_per_entry::AbstractMatrix{<:Real},
    indices::AbstractVector{<:Integer},
)::Vector{UInt64}
    return vec(sum(UInt64, view(UMIs_per_gene_per_entry, :, indices); dims = 2))
end

function group_UMIs_per_gene(
    UMIs_per_gene_per_entry::AbstractSparseMatrixCSC{<:Real},
    indices::AbstractVector{<:Integer},
)::Vector{UInt64}
    UMIs_per_gene = zeros(UInt64, size(UMIs_per_gene_per_entry, 1))
    gene_index_per_position = rowvals(UMIs_per_gene_per_entry)
    UMIs_per_position = nonzeros(UMIs_per_gene_per_entry)
    for entry_index in indices
        for position in nzrange(UMIs_per_gene_per_entry, entry_index)
            UMIs_per_gene[gene_index_per_position[position]] += UMIs_per_position[position]
        end
    end
    return UMIs_per_gene
end

function group_UMIs_per_gene(UMIs_per_gene_per_entry::ReadOnlyArray, indices::AbstractVector{<:Integer})::Vector{UInt64}
    return group_UMIs_per_gene(parent(UMIs_per_gene_per_entry), indices)
end

# The indices of the `entries` of an `axis`, given by their names, their indices or a mask, as a vector of indices.
Base.@nospecializeinfer function entries_index_vector(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
)::Vector{Int}
    indices = entries_indices(daf, axis, entries)
    return (@barrier begin
        if eltype(indices) == Bool
            Int[index for (index, is_selected) in enumerate(indices) if is_selected]
        else
            collect(Int, indices)
        end
    end)::Vector{Int}
end

"""
    daf_fill_axis_names_data!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
    )::Nothing

Name the entities of the `sinks` after each of the `entries` of the `daf` `axis`. If left out, the `entries` are the
names the sinks hold, or else the whole axis.

This fetches the names with [`daf_get_axis_entries_vector`](@ref), then hands them to
[`put_vector_names_data!`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.put_vector_names_data!).
"""
Base.@nospecializeinfer function daf_fill_axis_names_data!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
)::Nothing
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    @barrier begin
        put_vector_names_data!(sinks, name_per_entry)
    end
    return nothing
end

"""
    daf_get_axis_vector(
        daf::DafReader;
        axis::AbstractString,
        query_suffix::AbstractString,
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Maybe{StorageScalarBase} = nothing,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:StorageScalarBase}

Get the result of the query `@ axis via query_suffix` for each of the `entries` of the `daf` `axis`.

The `via` is a chain of axes to walk before asking anything, so that a property of something an entry belongs to can be
asked for (e.g., the block of the metacell of each cell). An `empty_value` is what an entry whose chain breaks gets; a
`nothing` leaves the query without a default, so such an entry is an error.

The `query_suffix` is whatever a vector query says at the end of that walk, e.g. `": block"` for a property or
`":: linear_fraction @ gene = FOXA1"` for a slice of a matrix. It is written by the caller, so it is used as it is;
everything else is escaped. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_axis_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    query_suffix::AbstractString,
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::Maybe{StorageScalarBase} = nothing),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:StorageScalarBase}
    # `via_query` loops over the `via` and writes the `empty_value`, so it specializes on both.
    via_suffix = via === nothing ? "" : Core.invokelatest(via_query, via, empty_value)::AbstractString  # NOFLOSS
    query = "@ $(escape_value(axis))$(via_suffix) $(query_suffix)"
    indices = query_indices(daf, axis, entries)
    return @barrier begin
        query_vector(daf, query, indices)
    end
end

# The part of a query which walks `via` a chain of axes, giving an entry whose chain breaks the `empty_value`.
function via_query(
    via::Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}},
    empty_value::Maybe{StorageScalarBase},
)::AbstractString
    return join(String[" : $(escape_value(via_axis))$(empty_query(empty_value))" for via_axis in via])
end

function empty_query(::Nothing)::AbstractString
    return ""
end

function empty_query(empty_value::AbstractString)::AbstractString
    return " ?? $(escape_value(empty_value))"
end

function empty_query(empty_value::StorageScalarBase)::AbstractString
    return " ?? $(empty_value)"
end

"""
    daf_fill_axes_names_data!(
        sinks::MatrixDataSinks,
        daf::DafReader;
        rows_axis::AbstractString,
        columns_axis::AbstractString,
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
    )::Nothing

Name the rows of the `sinks` after the `row_entries` of the `daf` `rows_axis`, and their columns after the
`column_entries` of its `columns_axis`. If left out, the `row_entries` are the row names the sinks hold, or else the
whole rows axis, and the `column_entries` are the column names the sinks hold, or else the whole columns axis.

This fetches the names with [`daf_get_axis_entries_vector`](@ref), then hands them to
[`put_matrix_names_data!`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.put_matrix_names_data!).
"""
Base.@nospecializeinfer function daf_fill_axes_names_data!(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(rows_axis::AbstractString),
    @nospecialize(columns_axis::AbstractString),
    @nospecialize(
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_row_entries(
            sinks,
            daf,
            rows_axis,
        )
    ),
    @nospecialize(
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_column_entries(
            sinks,
            daf,
            columns_axis,
        )
    ),
)::Nothing
    name_per_row = daf_get_axis_entries_vector(daf; axis = rows_axis, entries = row_entries)
    name_per_column = daf_get_axis_entries_vector(daf; axis = columns_axis, entries = column_entries)
    @barrier begin
        put_matrix_names_data!(sinks; name_per_row, name_per_column)
    end
    return nothing
end

"""
    daf_get_axes_matrix(
        daf::DafReader;
        rows_axis::AbstractString,
        columns_axis::AbstractString,
        query_suffix::AbstractString,
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, rows_axis),
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} =
            axis_vector(daf, columns_axis),
    )::AbstractMatrix{<:StorageScalarBase}

Get the result of the query `@ rows_axis @ columns_axis query_suffix` for each of the `row_entries` and
`column_entries` of the two `daf` axes. The matrix twin of [`daf_get_axis_vector`](@ref). If left out, the
`row_entries` are the whole rows axis, and the `column_entries` are the whole columns axis.
"""
Base.@nospecializeinfer function daf_get_axes_matrix(
    @nospecialize(daf::DafReader);
    @nospecialize(rows_axis::AbstractString),
    @nospecialize(columns_axis::AbstractString),
    query_suffix::AbstractString,
    @nospecialize(
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, rows_axis)
    ),
    @nospecialize(
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(
            daf,
            columns_axis,
        )
    ),
)::AbstractMatrix{<:StorageScalarBase}
    query = "@ $(escape_value(rows_axis)) @ $(escape_value(columns_axis)) $(query_suffix)"
    row_indices = query_indices(daf, rows_axis, row_entries)
    column_indices = query_indices(daf, columns_axis, column_entries)
    return @barrier begin
        query_matrix(daf, query, row_indices, column_indices)
    end
end

"""
    daf_fill_axes_matrix_data!(
        sinks::MatrixDataSinks,
        daf::DafReader;
        rows_axis::AbstractString,
        columns_axis::AbstractString,
        query_suffix::AbstractString,
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = nothing,
        hover_format::Maybe{HoverFormat} = nothing,
    )::Nothing

Fill the `sinks` with the result of the query `@ rows_axis @ columns_axis query_suffix`, and name the rows and the
columns. The matrix twin of [`daf_fill_axis_vector_data!`](@ref), including the `hover_format`. If left out, the
`row_entries` are the row names the sinks hold, or else the whole rows axis, and the `column_entries` are the column
names the sinks hold, or else the whole columns axis.
"""
Base.@nospecializeinfer function daf_fill_axes_matrix_data!(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(rows_axis::AbstractString),
    @nospecialize(columns_axis::AbstractString),
    @nospecialize(query_suffix::AbstractString),
    @nospecialize(
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_row_entries(
            sinks,
            daf,
            rows_axis,
        )
    ),
    @nospecialize(
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_column_entries(
            sinks,
            daf,
            columns_axis,
        )
    ),
    @nospecialize(title::Maybe{AbstractString} = nothing),
    @nospecialize(hover_format::Maybe{HoverFormat} = nothing),
)::Nothing
    value_per_row_per_column =
        daf_get_axes_matrix(daf; rows_axis, columns_axis, query_suffix, row_entries, column_entries)
    @barrier begin
        put_matrix_data!(sinks, value_per_row_per_column; title, hover_format)
    end
    daf_fill_axes_names_data!(sinks, daf; rows_axis, columns_axis, row_entries, column_entries)
    return nothing
end

"""
    daf_fill_axis_vector_data!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        query_suffix::AbstractString,
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::Maybe{StorageScalarBase} = nothing,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        title::Maybe{AbstractString} = nothing,
        hover_format::Maybe{HoverFormat} = nothing,
    )::Nothing

Fill the `sinks` with the result of the query `@ axis via query_suffix` for each of the `entries` of the `daf` `axis`,
and name the entities after the `entries`. If left out, the `entries` are the names the sinks hold, or else the whole
axis.

This fetches the data with [`daf_get_axis_vector`](@ref), then hands it to
[`put_vector_data!`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.put_vector_data!), with the `title` and the
`hover_format`.
The `via` and the `empty_value` are as in [`daf_get_axis_vector`](@ref).
"""
Base.@nospecializeinfer function daf_fill_axis_vector_data!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(query_suffix::AbstractString),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::Maybe{StorageScalarBase} = nothing),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(title::Maybe{AbstractString} = nothing),
    @nospecialize(hover_format::Maybe{HoverFormat} = nothing),
)::Nothing
    value_per_entry = daf_get_axis_vector(daf; axis, query_suffix, via, empty_value, entries)
    @barrier begin
        put_vector_data!(sinks, value_per_entry; title, hover_format)
    end
    daf_fill_axis_names_data!(sinks, daf; axis, entries)
    return nothing
end

"""
    gene_report_get_column_vector(frame::DataFrame; column::AbstractString)::AbstractVector{<:StorageScalarBase}

Get the `column` of a `frame`, one value per row. This is the `DataFrame` twin of [`daf_get_axis_vector`](@ref), for the
graphs whose data is a report computed by `Metacells` rather than a property of a `daf` repository.
"""
function gene_report_get_column_vector(frame::DataFrame; column::AbstractString)::AbstractVector{<:StorageScalarBase}
    return frame[!, column]
end

"""
    gene_report_fill_column_vector_data!(
        sinks::VectorDataSinks,
        frame::DataFrame;
        column::AbstractString,
        title::Maybe{AbstractString} = nothing,
        hover_format::Maybe{HoverFormat} = nothing,
    )::Nothing

Fill the `sinks` with the `column` of a `frame`, one value per row, with the `title` and the `hover_format` of
[`put_vector_data!`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.put_vector_data!).

The entities are not named here, unlike [`daf_fill_axis_vector_data!`](@ref); a frame has no one column which identifies
its rows, so say which one does with [`gene_report_fill_column_names_data!`](@ref).
"""
Base.@nospecializeinfer function gene_report_fill_column_vector_data!(
    @nospecialize(sinks::VectorDataSinks),
    frame::DataFrame;
    @nospecialize(column::AbstractString),
    @nospecialize(title::Maybe{AbstractString} = nothing),
    @nospecialize(hover_format::Maybe{HoverFormat} = nothing),
)::Nothing
    value_per_row = gene_report_get_column_vector(frame; column)
    @barrier begin
        put_vector_data!(sinks, value_per_row; title, hover_format)
    end
    return nothing
end

"""
    gene_report_fill_column_names_data!(sinks::VectorDataSinks, frame::DataFrame; column::AbstractString)::Nothing

Name the entities of the `sinks` after the `column` of a `frame`, one name per row.
"""
Base.@nospecializeinfer function gene_report_fill_column_names_data!(
    @nospecialize(sinks::VectorDataSinks),
    frame::DataFrame;
    @nospecialize(column::AbstractString),
)::Nothing
    name_per_row = gene_report_get_column_vector(frame; column)
    @barrier begin
        put_vector_names_data!(sinks, string.(name_per_row))
    end
    return nothing
end

"""
    gene_report_fill_column_boolean_annotation!(
        sinks::VectorDataSinks,
        frame::DataFrame;
        column::AbstractString,
        title::Maybe{AbstractString} = column,
        show_legend::Bool = false,
    )::Nothing

Fill the `sinks` with the Boolean `column` of a `frame`, shown as `true` in black and `false` in light grey. The
`DataFrame` twin of [`daf_fill_boolean!`](@ref).
"""
Base.@nospecializeinfer function gene_report_fill_column_boolean_annotation!(
    @nospecialize(sinks::VectorDataSinks),
    frame::DataFrame;
    @nospecialize(column::AbstractString),
    @nospecialize(title::Maybe{AbstractString} = column),
    show_legend::Bool = false,
)::Nothing
    value_per_row = gene_report_get_column_vector(frame; column)
    @barrier begin
        put_boolean_values!(sinks, value_per_row; title, show_legend)
    end
    return nothing
end

"""
    gene_report_get_module_regulators_hovers(
        frame::DataFrame;
        prefix::AbstractString,
        side_name::AbstractString,
        regulators_count::Integer,
    )::AbstractVector{<:AbstractString}

Get a hover per row of a gene report `frame`, saying how often the gene is in no module at all in the base blocks of
one side, and which regulators it is most often in a module with there. The `prefix` picks that side's columns (`imp`
or `deg`), and the `side_name` names it in the text.

The report pads a side which gives a gene fewer regulators than the `regulators_count` asked for with empty names,
which are the regulators there is nothing to say about, and which are left out.
"""
Base.@nospecializeinfer function gene_report_get_module_regulators_hovers(
    frame::DataFrame;
    prefix::AbstractString,
    @nospecialize(side_name::AbstractString),
    regulators_count::Integer,
)::AbstractVector{<:AbstractString}
    @assert regulators_count >= 0
    no_module_fraction_per_row = gene_report_get_column_vector(frame; column = "$(prefix)_no_mod_f")
    lines_per_row = (@barrier begin
        Vector{String}[
            String["$(side_name) cells in no module: $(percent_text(no_module_fraction))"] for
            no_module_fraction in no_module_fraction_per_row
        ]
    end)::Vector{Vector{String}}
    for rank in 1:regulators_count
        add_regulator_lines!(
            lines_per_row,
            gene_report_get_column_vector(frame; column = "$(prefix)_reg$(rank)"),
            gene_report_get_column_vector(frame; column = "$(prefix)_reg$(rank)_f");
            side_name,
        )
    end
    return String[join(lines, "<br>") for lines in lines_per_row]
end

# Add to the lines of each gene's hover a line for one regulator, with the fraction of the cells in which the gene is in
# a module with it. A gene with an empty regulator name gets no line.
function add_regulator_lines!(
    lines_per_row::Vector{Vector{String}},
    regulator_name_per_row::AbstractVector{<:AbstractString},
    regulator_fraction_per_row::AbstractVector{<:AbstractFloat};
    side_name::AbstractString,
)::Nothing
    for (lines, regulator_name, regulator_fraction) in
        zip(lines_per_row, regulator_name_per_row, regulator_fraction_per_row)
        if !isempty(regulator_name)
            push!(lines, "$(side_name) cells in module with $(regulator_name): $(percent_text(regulator_fraction))")
        end
    end
    return nothing
end

# A fraction in the units the value axis shows, so that a hover and the bars are read the same way. This is not
# `TanayLabUtilities.percent`, which rounds to whole percentages and says `<1%` and `>99%` at the extremes.
function percent_text(fraction::AbstractFloat)::String
    return "$(round(100 * fraction; digits = 1))%"
end

"""
    gene_report_fill_module_regulators_hovers!(
        sinks::VectorDataSinks,
        frame::DataFrame;
        prefix::AbstractString,
        side_name::AbstractString,
        regulators_count::Integer,
    )::Nothing

Add a hover per row of a gene report `frame` to the `sinks`, saying which regulators the gene is in a module with in
the base blocks of one side. The lines carry their own labels, so nothing is prefixed to them. This writes only a line
of the hover of the entities: a part of the `sinks` which holds values is left as it is.
"""
Base.@nospecializeinfer function gene_report_fill_module_regulators_hovers!(
    @nospecialize(sinks::VectorDataSinks),
    frame::DataFrame;
    @nospecialize(prefix::AbstractString),
    @nospecialize(side_name::AbstractString),
    @nospecialize(regulators_count::Integer),
)::Nothing
    put_hovers_data!(sinks, gene_report_get_module_regulators_hovers(frame; prefix, side_name, regulators_count))
    return nothing
end

# Put a hover text per entry into the `sinks`, as a line of the hover of their entities, and nothing else. The parts of
# the `sinks` which hold values (of a role, or the arrangement of a heatmap side) are left as they are.
Base.@nospecializeinfer function put_hovers_data!(
    @nospecialize(sinks::Union{AnyContainer, ConfigurationLeaf, Tuple, AbstractVector}),
    @nospecialize(hover_per_entry::AbstractVector{<:AbstractString}),
)::Nothing
    visit_data_sinks(sinks) do sink
        return put_hovers_data!(sink, hover_per_entry)
    end
    return nothing
end

Base.@nospecializeinfer function put_hovers_data!(
    entities::VectorEntitiesData,
    @nospecialize(hover_per_entry::AbstractVector{<:AbstractString}),
)::Nothing
    add_hovers!(entities, hover_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_hovers_data!(
    @nospecialize(_sink::Union{VectorTitledData, VectorOnlyData, ArrangementData}),  # NOLINT
    @nospecialize(_hover_per_entry::AbstractVector{<:AbstractString}),  # NOLINT
)::Nothing
    return nothing
end

Base.@nospecializeinfer function put_hovers_data!(
    @nospecialize(leaf::MatrixDataLeaf),
    @nospecialize(_hover_per_entry::AbstractVector{<:AbstractString}),  # NOLINT
)::Nothing
    return throw(matrix_sink_error(leaf))
end

"""
    daf_get_category_colors(
        daf::DafReader;
        axis::AbstractString,
        empty_value::AbstractString = "",
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
    )::Palette

Get the palette giving each entry of the `daf` `axis` of a category (e.g. the types or the blocks) its color, with an
additional `empty_color` for the `empty_value` of entries with no value. If the `axis` has a `color` vector (as the
types usually do), this is the [`CategoricalPalette`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.CategoricalPalette)
of these colors, in the order of the axis. Otherwise, it is the
[`categorical_palette`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.categorical_palette) of the entries, whose colors
spread them over the cyclical `HSV` palette when the graph is drawn. Either way, the palette covers all the entries of
the axis, so each value has the same color in every graph, whichever entries the graph shows.

A `nothing` `empty_color` leaves the `empty_value` out of the palette, which says you expect every entry to have a
value. An entry which doesn't is then rejected, because its value isn't one of the palette's categories.
"""
Base.@nospecializeinfer function daf_get_category_colors(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    empty_value::AbstractString = "",
    empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
)::Palette
    if has_vector(daf, axis, "color")
        stored_color_per_entry = get_vector(daf, axis, "color")
        color_per_category = (@barrier begin
            OrderedDict{AbstractString, AbstractString}(
                zip(names(stored_color_per_entry)[1], stored_color_per_entry),
            )
        end)::OrderedDict{AbstractString, AbstractString}
        if empty_color !== nothing
            color_per_category[empty_value] = empty_color
        end
        return CategoricalPalette(;
            categories = collect(keys(color_per_category)),
            colors = collect(values(color_per_category)),
        )
    end

    stored_names = axis_vector(daf, axis)
    return (@barrier begin
        if empty_color === nothing
            categorical_palette(stored_names; empty_color = nothing)
        elseif isempty(empty_value)
            categorical_palette([stored_names; ""]; empty_color)
        else
            # The computed palette colors only the empty category `""` by its `empty_color`.
            CombinedCategoricalPalette(;
                palettes = SingleCategoricalPalette[
                    categorical_palette(stored_names; empty_color = nothing),
                    CategoricalPalette(; categories = [empty_value], colors = [empty_color]),
                ],
            )
        end
    end)::Palette
end

# Define and export the `daf_get_<property>_colors` of each line of the category `table`, which gets the palette of the
# line's `colors_axis` (see `daf_get_category_colors`), and its name without the kind prefix as an alias.
function define_category_colors(table::Tuple)::Nothing  # NOT COMPILED
    for line in table
        function_name = Symbol("daf_get_$(line.property)_colors")
        alias_name = unprefixed_name(function_name)
        docstring = """
                        $(function_name)(
                            daf::DafReader;
                            empty_value::AbstractString = "",
                            empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
                        )::Palette

                    The palette of the `$(line.colors_axis)` axis, which shows the `$(line.property)`. This is directed
                    at [`daf_get_category_colors`](@ref).
                    """
        @eval begin
            @doc $docstring Base.@nospecializeinfer function $function_name(
                @nospecialize(daf::DafReader);
                @nospecialize(empty_value::AbstractString = ""),
                @nospecialize(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR),
            )::Palette
                return daf_get_category_colors(daf; axis = $(line.colors_axis), empty_value, empty_color)
            end
            export $function_name
            const $alias_name = $function_name
            export $alias_name
        end
    end
    return nothing
end

# The keywords of the category bucket's get, of the get of its palette, and of its `put_category_values!`, other than
# the ones every generated data source takes. Each line of the table gives its own `colors_axis`, since its default (the
# property) isn't known to the generated function.
const CATEGORY_GET_KEYWORDS = (:(empty_value::AbstractString = ""),)
const CATEGORY_PALETTE_KEYWORDS =
    (:(colors_axis::AbstractString = ""), :(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR))
const CATEGORY_PUT_KEYWORDS = (:(show_legend::Bool = true),)

"""
    daf_get_category_vector(
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::AbstractString = "",
    )::AbstractVector{<:AbstractString}

Get the category `property` (e.g. the type) of each of the `entries` of the `daf` `axis`. By default this is the direct
property of the axis entries. However, by specifying `via`, it is possible to access indirect values (e.g., the type of
the block of the metacell of each cell). An entry whose `via` chain breaks gets the `empty_value`, which names no value.
If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_category_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::AbstractString = ""),
)::AbstractVector{<:AbstractString}
    return daf_get_axis_vector(daf; axis, query_suffix = ": $(escape_value(property))", via, empty_value, entries)
end

"""
    daf_fill_category!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        property::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = property,
        empty_value::AbstractString = "",
        colors_axis::AbstractString = property,
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
        show_legend::Bool = true,
    )::Nothing

Fill the `sinks` with the category `property` of each of the `entries` of the `daf` `axis` (see
[`daf_get_category_vector`](@ref)), shown by [`put_category_configuration!`](@ref), and name the entities after the
`entries`. If left out, the `entries` are the names the sinks hold, or else the whole axis. The palette covers the
`colors_axis` (see [`daf_get_category_colors`](@ref)).
"""
@documented Base.@nospecializeinfer function daf_fill_category!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(property::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = property),
    @nospecialize(empty_value::AbstractString = ""),
    @nospecialize(colors_axis::AbstractString = property),
    @nospecialize(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR),
    show_legend::Bool = true,
)::Nothing
    value_per_entry = daf_get_category_vector(daf; axis, property, entries, via, empty_value)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    palette = daf_get_category_colors(daf; axis = colors_axis, empty_value, empty_color)
    @barrier begin
        put_category_values!(sinks, value_per_entry; palette, name_per_entry, title, show_legend)
    end
    return nothing
end

# The properties shown as categories.
const CATEGORY_PROPERTIES = ((;
    property = "block",
    axis = "metacell",
    colors_axis = "block",
    show_legend = false,
    doc = """
          The block of each entry. Blocks are shown as a grouping of an axis, as colors, as a hover, or any of
          these. There are too many blocks for a legend to help, so `show_legend` is off.
          """,
),)

define_bucket_data_sources(;
    get_function = :daf_get_category_vector,
    put_values_function = :put_category_values!,
    get_keywords = CATEGORY_GET_KEYWORDS,
    put_keywords = CATEGORY_PUT_KEYWORDS,
    palette_keywords = CATEGORY_PALETTE_KEYWORDS,
    palette_expression = :(daf_get_category_colors(daf; axis = colors_axis, empty_value, empty_color)),
    table = CATEGORY_PROPERTIES,
)

define_category_colors(CATEGORY_PROPERTIES)

"""
    daf_get_default_type(daf::DafReader)::String

Get the name of the default type axis of the `daf`. This is the `String` scalar `default_type`, or `type` if the `daf`
doesn't have it. The type data sources show this axis unless told otherwise, and it is a type axis unless the `daf`
says it isn't (see [`daf_get_type_axes`](@ref)).
"""
Base.@nospecializeinfer function daf_get_default_type(@nospecialize(daf::DafReader))::String
    stored_value = get_scalar(daf, "default_type"; default = "type")
    return (@barrier begin
        if !(stored_value isa AbstractString)
            throw(
                ArgumentError(
                    "the scalar: default_type is not a String: $(stored_value)\nof the daf data: $(daf.name)",
                ),
            )
        end
        String(stored_value)
    end)::String
end

"""
    daf_get_type_vector(
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        type_property::AbstractString = daf_get_default_type(daf),
        empty_value::AbstractString = "",
    )::AbstractVector{<:AbstractString}

Get the type of each of the `entries` of the `daf` `axis`, which is its `type_property`. By default this is the default
type axis (see [`daf_get_default_type`](@ref)). This is directed at [`daf_get_category_vector`](@ref). If left out, the
`entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_type_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(type_property::AbstractString = daf_get_default_type(daf)),
    @nospecialize(empty_value::AbstractString = ""),
)::AbstractVector{<:AbstractString}
    return daf_get_category_vector(daf; axis, property = type_property, entries, via, empty_value)
end

"""
    daf_fill_type!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString = "metacell",
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        type_property::AbstractString = daf_get_default_type(daf),
        empty_value::AbstractString = "",
        colors_axis::AbstractString = type_property,
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
        title::Maybe{AbstractString} = type_property,
        show_legend::Bool = true,
    )::Nothing

Fill the `sinks` with the type of each of the `entries` of the `daf` `axis` (see [`daf_get_type_vector`](@ref)), shown
in the `color` of each type, and name the entities after the `entries`. If left out, the `entries` are the names the
sinks hold, or else the whole axis. This is directed at [`daf_fill_category!`](@ref).
"""
@documented Base.@nospecializeinfer function daf_fill_type!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString = "metacell"),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(type_property::AbstractString = daf_get_default_type(daf)),
    @nospecialize(empty_value::AbstractString = ""),
    @nospecialize(colors_axis::AbstractString = type_property),
    @nospecialize(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR),
    @nospecialize(title::Maybe{AbstractString} = type_property),
    show_legend::Bool = true,
)::Nothing
    daf_fill_category!(
        sinks,
        daf;
        axis,
        property = type_property,
        entries,
        via,
        title,
        empty_value,
        colors_axis,
        empty_color,
        show_legend,
    )
    return nothing
end

"""
    daf_get_type_colors(
        daf::DafReader;
        type_property::AbstractString = daf_get_default_type(daf),
        empty_value::AbstractString = "",
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
    )::Palette

The palette of the `type_property` axis, by default the default type axis (see [`daf_get_default_type`](@ref)). This is
directed at [`daf_get_category_colors`](@ref).
"""
Base.@nospecializeinfer function daf_get_type_colors(
    @nospecialize(daf::DafReader);
    @nospecialize(type_property::AbstractString = daf_get_default_type(daf)),
    @nospecialize(empty_value::AbstractString = ""),
    @nospecialize(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR),
)::Palette
    return daf_get_category_colors(daf; axis = type_property, empty_value, empty_color)
end

"""
    daf_get_type_axes(daf::DafReader; axis::AbstractString)::Vector{String}

Get the names of the type axes of the entries of the `daf` `axis`, sorted by name. An axis `X` is a type axis if the
`daf` has a `Bool` scalar `X_is_type` which is `true`. The default type axis (see [`daf_get_default_type`](@ref)) is a
type axis without such a scalar, unless its scalar is `false`. The entries have the types of a type axis `X` if the
`axis` has a vector named `X`.

Showing the type `X` of each entry is [`daf_fill_type!`](@ref) with `type_property = X`. Its palette uses the `color`
vector of the type axis, if it has one (see [`daf_get_category_colors`](@ref)).
"""
Base.@nospecializeinfer function daf_get_type_axes(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
)::Vector{String}
    default_type = daf_get_default_type(daf)
    return sort!(
        String[
            type_axis for type_axis in axes_set(daf) if
            get_flag_scalar(daf, "$(type_axis)_is_type"; default = type_axis == default_type) &&
                has_vector(daf, axis, type_axis)
        ],
    )
end

"""
    daf_get_type_group_axes(daf::DafReader; type_axis::AbstractString)::Vector{String}

Get the names of the axes which group the types of the `daf` `type_axis`, sorted by name. An axis `Y` groups types if
the `daf` has a `Bool` scalar `Y_is_type_group` which is `true`. It groups the types of the `type_axis` if the
`type_axis` has a vector named `Y`.

Showing the group `Y` of the type `X` of each entry is [`daf_fill_category!`](@ref) with `property = Y` and `via = [X]`.
Its palette uses the `color` vector of the group axis, if it has one (see [`daf_get_category_colors`](@ref)).

A type with the name of another group (not its own) gets a warning. Focusing on its group (see
[`daf_get_focused_type_vector`](@ref)) can't tell the two apart, so they share a value and a color.
"""
Base.@nospecializeinfer function daf_get_type_group_axes(
    @nospecialize(daf::DafReader);
    @nospecialize(type_axis::AbstractString),
)::Vector{String}
    group_axes = sort!(
        String[
            group_axis for
            group_axis in axes_set(daf) if get_flag_scalar(daf, "$(group_axis)_is_type_group"; default = false) &&
                has_vector(daf, type_axis, group_axis)
        ],
    )
    for group_axis in group_axes
        warn_ambiguous_type_names(daf; type_axis_name = type_axis, group_axis)
    end
    return group_axes
end

# Warn (once per session) about each type of the `daf` `type_axis_name` with the name of a group of the `group_axis`
# other than its own. A type in no group is never shown by its name when focusing, so it can't be confused. The
# parameter isn't named `type_axis`, since that name is bound in the module, so `@barrier` wouldn't pass it.
Base.@nospecializeinfer function warn_ambiguous_type_names(
    @nospecialize(daf::DafReader);
    @nospecialize(type_axis_name::AbstractString),
    @nospecialize(group_axis::AbstractString),
)::Nothing
    stored_group_names = axis_vector(daf, group_axis)
    stored_type_names = axis_vector(daf, type_axis_name)
    stored_group_per_type = get_vector(daf, type_axis_name, group_axis)
    @barrier begin
        group_names = Set(stored_group_names)
        for (type_name, type_group) in zip(stored_type_names, stored_group_per_type)
            if !isempty(type_group) && type_name != type_group && type_name in group_names
                @warn (
                    "the $(type_axis_name): $(type_name) of the $(group_axis): $(type_group)\n" *
                    "has the same name as another $(group_axis)\n" *
                    "of the daf data: $(daf.name)"
                ) _id = (daf.name, type_axis_name, group_axis, type_name) maxlog = 1
            end
        end
    end
    return nothing
end

"""
    daf_get_focused_type_vector(
        daf::DafReader;
        axis::AbstractString,
        type_axis::AbstractString,
        group_axis::AbstractString,
        group::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        empty_value::AbstractString = "",
    )::AbstractVector{<:AbstractString}

Get the type of each of the `entries` of the `daf` `axis`, focused on one `group` of the `group_axis` which groups the
`type_axis` (see [`daf_get_type_group_axes`](@ref)). An entry whose type is in the `group` gets its type. Any other
entry gets the group of its type. An entry with no type gets the `empty_value`. The type is reached `via` a chain of
axes, as in [`daf_get_category_vector`](@ref).

A `group` which the `group_axis` doesn't have is an error. A type of the `group` with the name of another group shares
its value with that group (see [`daf_get_type_group_axes`](@ref), which warns about it). If left out, the `entries` are
the whole axis.
"""
Base.@nospecializeinfer function daf_get_focused_type_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    type_axis::AbstractString,
    @nospecialize(group_axis::AbstractString),
    @nospecialize(group::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(empty_value::AbstractString = ""),
)::AbstractVector{<:AbstractString}
    focused_group_types(daf; type_axis, group_axis, group)
    type_per_entry = daf_get_category_vector(daf; axis, property = type_axis, entries, via, empty_value)
    group_via = via === nothing ? String[type_axis] : String[via..., type_axis]
    group_per_entry = daf_get_category_vector(daf; axis, property = group_axis, entries, via = group_via, empty_value)
    return (@barrier begin
        memoized(
            daf_get_focused_type_vector,
            (type_per_entry, group_per_entry),
            (group,),
        ) do
            return String[
                entry_group == group ? entry_type : entry_group for
                (entry_type, entry_group) in zip(type_per_entry, group_per_entry)
            ]
        end
    end)::AbstractVector{<:AbstractString}
end

"""
    daf_get_focused_type_colors(
        daf::DafReader;
        type_axis::AbstractString,
        group_axis::AbstractString,
        group::AbstractString,
        color_other_groups::Bool = false,
        empty_value::AbstractString = "",
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
    )::CombinedCategoricalPalette

Get the palette of the values of [`daf_get_focused_type_vector`](@ref). It is a
[`CombinedCategoricalPalette`](@extref SomeGraphs SomeGraphs.SomeGraphsSchema.CombinedCategoricalPalette) of the other
groups, then the types, then the `empty_value`. The other groups are grey (`SomeGraphs`' `EMPTY_CATEGORY_COLOR`),
unless `color_other_groups`, which gives each its color (see [`daf_get_category_colors`](@ref)). The types of the
`group` get their colors. A type with the name of a group is placed among the types, with its color. The `empty_value`
gets the `empty_color`, as in [`daf_get_category_colors`](@ref).
"""
Base.@nospecializeinfer function daf_get_focused_type_colors(
    @nospecialize(daf::DafReader);
    @nospecialize(type_axis::AbstractString),
    @nospecialize(group_axis::AbstractString),
    @nospecialize(group::AbstractString),
    color_other_groups::Bool = false,
    empty_value::AbstractString = "",
    empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
)::CombinedCategoricalPalette
    focused_group_types(daf; type_axis, group_axis, group)
    if color_other_groups
        groups_palette = daf_get_category_colors(daf; axis = group_axis, empty_color = nothing)
    else
        stored_group_names = axis_vector(daf, group_axis)
        other_group_names = (@barrier begin
            String[group_name for group_name in stored_group_names if group_name != group]
        end)::Vector{String}
        groups_palette = CategoricalPalette(;
            categories = other_group_names,
            colors = fill(EMPTY_CATEGORY_COLOR, length(other_group_names)),
        )
    end
    types_palette = daf_get_category_colors(daf; axis = type_axis, empty_color = nothing)
    return (@barrier begin
        palettes = SingleCategoricalPalette[groups_palette, types_palette]
        if empty_color !== nothing
            push!(
                palettes,
                CategoricalPalette(; categories = [empty_value], colors = [empty_color]),
            )
        end
        CombinedCategoricalPalette(; palettes)
    end)::CombinedCategoricalPalette
end

"""
    daf_fill_focused_type!(
        sinks::VectorDataSinks,
        daf::DafReader;
        axis::AbstractString,
        type_axis::AbstractString,
        group_axis::AbstractString,
        group::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}},
        via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing,
        title::Maybe{AbstractString} = type_axis,
        empty_value::AbstractString = "",
        color_other_groups::Bool = false,
        empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR,
        show_legend::Bool = true,
    )::Nothing

Fill the `sinks` with the type of each of the `entries` of the `daf` `axis`, focused on one `group` (see
[`daf_get_focused_type_vector`](@ref)), shown by [`put_category_configuration!`](@ref) using the palette of
[`daf_get_focused_type_colors`](@ref), and name the entities after the `entries`. If left out, the `entries` are the
names the sinks hold, or else the whole axis.
"""
@documented Base.@nospecializeinfer function daf_fill_focused_type!(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(type_axis::AbstractString),
    @nospecialize(group_axis::AbstractString),
    @nospecialize(group::AbstractString),
    @nospecialize(
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = sinks_entries(sinks, daf, axis)
    ),
    @nospecialize(via::Maybe{Union{Tuple{Vararg{AbstractString}}, AbstractVector{<:AbstractString}}} = nothing),
    @nospecialize(title::Maybe{AbstractString} = type_axis),
    @nospecialize(empty_value::AbstractString = ""),
    color_other_groups::Bool = false,
    @nospecialize(empty_color::Maybe{AbstractString} = EMPTY_CATEGORY_COLOR),
    show_legend::Bool = true,
)::Nothing
    value_per_entry = daf_get_focused_type_vector(daf; axis, type_axis, group_axis, group, entries, via, empty_value)
    name_per_entry = daf_get_axis_entries_vector(daf; axis, entries)
    palette =
        daf_get_focused_type_colors(daf; type_axis, group_axis, group, color_other_groups, empty_value, empty_color)
    @barrier begin
        put_category_values!(sinks, value_per_entry; palette, name_per_entry, title, show_legend)
    end
    return nothing
end

# The names of the types of the `daf` `type_axis` which are in the `group` of the `group_axis`. A `group` which the
# `group_axis` doesn't have is an error.
Base.@nospecializeinfer function focused_group_types(
    @nospecialize(daf::DafReader);
    @nospecialize(type_axis::AbstractString),
    @nospecialize(group_axis::AbstractString),
    @nospecialize(group::AbstractString),
)::Vector{String}
    stored_group_names = axis_vector(daf, group_axis)
    stored_type_names = axis_vector(daf, type_axis)
    stored_group_per_type = get_vector(daf, type_axis, group_axis)
    return (@barrier begin
        if !(group in stored_group_names)
            throw(ArgumentError("unknown $(group_axis): $(group)\nof the daf data: $(daf.name)"))
        end
        String[
            type_name for
            (type_name, type_group) in zip(stored_type_names, stored_group_per_type) if type_group == group
        ]
    end)::Vector{String}
end

# The `Bool` scalar `name` of the `daf`, or the `default` if the `daf` doesn't have it.
Base.@nospecializeinfer function get_flag_scalar(
    @nospecialize(daf::DafReader),
    @nospecialize(name::AbstractString);
    default::Bool,
)::Bool
    stored_value = get_scalar(daf, name; default)
    return (@barrier begin
        if !(stored_value isa Bool)
            throw(
                ArgumentError("the scalar: $(name) is not a Bool: $(stored_value)\nof the daf data: $(daf.name)"),
            )
        end
        stored_value
    end)::Bool
end

"""
    daf_get_axis_entries_vector(
        daf::DafReader;
        axis::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis),
    )::AbstractVector{<:AbstractString}

Get the name for each of the `entries` of the `daf` `axis`. If left out, the `entries` are the whole axis.
"""
Base.@nospecializeinfer function daf_get_axis_entries_vector(
    @nospecialize(daf::DafReader);
    @nospecialize(axis::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}} = axis_vector(daf, axis)),
)::AbstractVector{<:AbstractString}
    return entries_names(daf, axis, entries)
end

"""
    daf_get_vector_query(
        daf::DafReader;
        query::AbstractString,
        entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}},
    )::AbstractVector{<:StorageScalarBase}

Execute a vector `query` on a `daf` repository and optionally access specific `entries` of its result. The `entries`
are names of the result's entries (for a grouped query, the group values), or a selection: one Boolean per entry, in
order. If left out, the `entries` are the whole result. This always returns a dense vector. With `entries`, or for a
sparse result, this is a read-only copy of the data, not a view. Entries which are all of the result, in order, give
the result itself.

The query is cached (see `get_query`). A repeated get with the same `entries` returns the same vector, until a write
changes the data the query reads.
"""
Base.@nospecializeinfer function daf_get_vector_query(
    @nospecialize(daf::DafReader);
    @nospecialize(query::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}} = query_names(daf, query, 1)),
)::AbstractVector{<:StorageScalarBase}
    stored_data = get_query(daf, query)
    return @barrier begin
        # The indices are of an abstract type (e.g., the caller's own selection), so this specializes on them.
        Core.invokelatest(vector_at_indices, stored_data.array, result_indices(stored_data, 1, entries, query))
    end
end

# The vector of the result of a vector `query` of the `daf`, at the `indices` of its entries (all of them for
# `nothing`). This is what [`daf_get_vector_query`](@ref) gets for the entries at these indices.
Base.@nospecializeinfer function query_vector(
    @nospecialize(daf::DafReader),
    @nospecialize(query::AbstractString),
    @nospecialize(indices::Maybe{AbstractVector{<:Integer}}),
)::AbstractVector{<:StorageScalarBase}
    stored_data = get_query(daf, query)
    return @barrier begin
        vector_at_indices(stored_data.array, indices)
    end
end

# The dense `data` of a vector query's result, at the `indices` of its entries (all of them for `nothing`). The same
# `data` and `indices` give the same vector.
function vector_at_indices(
    data::AbstractVector,
    indices::Maybe{AbstractVector{<:Integer}},
)::AbstractVector{<:StorageScalarBase}
    if indices === nothing && !issparse(data)
        return data
    else
        return memoized(daf_get_vector_query, (data,), (memoized_indices(indices),)) do
            return densify(indices === nothing ? data : data[indices])
        end
    end
end

"""
    daf_get_matrix_query(
        daf::DafReader;
        query::AbstractString,
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}},
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}},
    )::AbstractMatrix{<:StorageScalarBase}

Execute a matrix `query` on a `daf` repository and optionally access specific `row_entries` and/or `column_entries` of
its result. Each is as the `entries` of [`daf_get_vector_query`](@ref), for the rows or the columns of the result. If
left out, the `row_entries` are all the rows of the result, and the `column_entries` are all the columns of the result.
This always returns a dense matrix. With entries, or for a sparse result, this is a read-only copy of the data, not a
view.

The query is cached (see `get_query`). A repeated get with the same entries returns the same matrix, until a write
changes the data the query reads.
"""
Base.@nospecializeinfer function daf_get_matrix_query(
    @nospecialize(daf::DafReader);
    @nospecialize(query::AbstractString),
    @nospecialize(
        row_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}} = query_names(daf, query, 1)
    ),
    @nospecialize(
        column_entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}} = query_names(daf, query, 2)
    ),
)::AbstractMatrix{<:StorageScalarBase}
    stored_data = get_query(daf, query)
    return @barrier begin
        # The indices are of an abstract type (e.g., the caller's own selection), so this specializes on them.
        Core.invokelatest(
            matrix_at_indices,
            stored_data.array,
            result_indices(stored_data, 1, row_entries, query),
            result_indices(stored_data, 2, column_entries, query),
        )
    end
end

# The matrix of the result of a matrix `query` of the `daf`, at the `row_indices` and `column_indices` of its entries
# (all of them for `nothing`). This is what [`daf_get_matrix_query`](@ref) gets for the entries at these indices.
Base.@nospecializeinfer function query_matrix(
    @nospecialize(daf::DafReader),
    @nospecialize(query::AbstractString),
    @nospecialize(row_indices::Maybe{AbstractVector{<:Integer}}),
    @nospecialize(column_indices::Maybe{AbstractVector{<:Integer}}),
)::AbstractMatrix{<:StorageScalarBase}
    stored_data = get_query(daf, query)
    return @barrier begin
        matrix_at_indices(stored_data.array, row_indices, column_indices)
    end
end

# The dense `data` of a matrix query's result, at the `row_indices` and `column_indices` of its entries (all of them for
# `nothing`). The same `data` and indices give the same matrix.
function matrix_at_indices(
    data::AbstractMatrix,
    row_indices::Maybe{AbstractVector{<:Integer}},
    column_indices::Maybe{AbstractVector{<:Integer}},
)::AbstractMatrix{<:StorageScalarBase}
    if row_indices === nothing && column_indices === nothing && !issparse(data)
        return densify(data)
    else
        arguments = (memoized_indices(row_indices), memoized_indices(column_indices))
        return memoized(daf_get_matrix_query, (data,), arguments) do
            selected_data = data
            is_view = false
            if column_indices !== nothing
                selected_data = @view selected_data[:, column_indices]
                is_view = true
            end
            if row_indices !== nothing
                selected_data = @view selected_data[row_indices, :]
                is_view = true
            end
            return is_view ? Matrix(selected_data) : densify(selected_data)
        end
    end
end

# The `indices` as an argument of `memoized`: a copy, so a later change to the caller's vector can't change the key.
function memoized_indices(::Nothing)::Nothing
    return nothing
end

function memoized_indices(indices::AbstractVector{<:Integer})::Vector{<:Integer}
    return collect(indices)
end

# The names of the `entries` of an `axis`, given by their names, their indices or a mask. The same indices or mask give
# the same read-only vector.
Base.@nospecializeinfer function entries_names(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
    @nospecialize(entries::AbstractVector{<:Integer}),
)::AbstractVector{<:AbstractString}
    stored_names = axis_vector(daf, axis)
    return @barrier begin
        memoized(entries_names, (stored_names,), (memoized_indices(entries),)) do
            return stored_names[entries]
        end
    end
end

Base.@nospecializeinfer function entries_names(
    @nospecialize(_daf::DafReader),  # NOLINT
    @nospecialize(_axis::AbstractString),  # NOLINT
    @nospecialize(entries::AbstractVector{<:AbstractString}),
)::AbstractVector{<:AbstractString}
    return entries
end

# The indices of the `entries` of an `axis`, given by their names, their indices or a mask. A mask is returned as is,
# since Julia indexes with it directly.
Base.@nospecializeinfer function entries_indices(
    @nospecialize(_daf::DafReader),  # NOLINT
    @nospecialize(_axis::AbstractString),  # NOLINT
    @nospecialize(entries::AbstractVector{<:Integer}),
)::AbstractVector{<:Integer}
    return entries
end

Base.@nospecializeinfer function entries_indices(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
    @nospecialize(entries::AbstractVector{<:AbstractString}),
)::AbstractVector{<:Integer}
    return axis_indices(daf, axis, entries)
end

# The indices a get takes for the `entries` of an `axis`. A `nothing` means all of them, in order, so the get returns
# the query's own array instead of a copy.
Base.@nospecializeinfer function query_indices(
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{<:Integer}}),
)::Maybe{AbstractVector{<:Integer}}
    if entries === axis_vector(daf, axis)
        return nothing
    end
    indices = entries_indices(daf, axis, entries)
    return unless_all_indices(indices, axis_length(daf, axis))
end

# The indices a query get takes for the `entries` of one `dimension` of the query's result, given by their names or a
# selection. A `nothing` means all of them, in order, so the get returns the query's own array instead of a copy. It
# specializes on the `stored_data`, the `NamedArray` of the query's result, whose names it reads.
Base.@nospecializeinfer function result_indices(
    stored_data::AbstractArray,
    dimension::Integer,
    @nospecialize(entries::Union{AbstractVector{<:AbstractString}, AbstractVector{Bool}}),
    @nospecialize(query::AbstractString),
)::Maybe{AbstractVector{<:Integer}}
    if entries === result_names(stored_data, dimension)
        return nothing
    end
    n_entries = size(stored_data, dimension)
    if entries isa AbstractVector{Bool}
        if length(entries) != n_entries
            error(
                "the selection of: $(length(entries)) entries\n" *
                "doesn't match the: $(n_entries) entries\n" *
                "of the query: $(query)",
            )
        end
        indices = entries
    else
        name_per_entry = names(stored_data, dimension)  # NOLINT
        indices = @barrier begin
            index_per_name = Dict(name => index for (index, name) in enumerate(name_per_entry))
            Int[result_index(index_per_name, name, query) for name in entries]
        end
    end
    return unless_all_indices(indices, n_entries)
end

# The names of the entries of one `dimension` of the result of a `query`: the default `entries` of the query gets.
Base.@nospecializeinfer function query_names(
    @nospecialize(daf::DafReader),
    @nospecialize(query::AbstractString),
    dimension::Integer,
)::ReadOnlyArray{String, 1, Vector{String}}
    stored_data = get_query(daf, query)
    return (@barrier begin
        result_names(stored_data, dimension)
    end)::ReadOnlyArray{String, 1, Vector{String}}
end

# The names of the entries of one `dimension` of a query's result, the `NamedArray` `stored_data`. The same result gives
# the same vector, so a query get tells its default `entries` from given ones.
function result_names(stored_data::AbstractArray, dimension::Integer)::ReadOnlyArray{String, 1, Vector{String}}
    return (memoized(result_names, (stored_data,), (dimension,)) do
        return String[name for name in names(stored_data, dimension)]  # NOLINT
    end)::ReadOnlyArray{String, 1, Vector{String}}
end

# The index of the entry `name` of a query's result.
function result_index(index_per_name::AbstractDict, name::AbstractString, query::AbstractString)::Int
    index = get(index_per_name, name, nothing)
    if index === nothing
        error("the entry: $(name)\nisn't in the result of the query: $(query)")
    end
    return index
end

# The `indices`, or `nothing` if they are all the `n_entries`, in order.
Base.@nospecializeinfer function unless_all_indices(
    @nospecialize(indices::AbstractVector{<:Integer}),
    n_entries::Integer,
)::Maybe{AbstractVector{<:Integer}}
    is_all = @barrier begin
        if eltype(indices) == Bool
            length(indices) == n_entries && all(indices)
        else
            length(indices) == n_entries && all(indices[position] == position for position in 1:n_entries)
        end
    end
    if is_all
        return nothing
    else
        return indices
    end
end

# The `entries` a vector fill uses when they are left out: the names its `sinks` hold, or else the whole `axis`.
Base.@nospecializeinfer function sinks_entries(
    @nospecialize(sinks::VectorDataSinks),
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
)::AbstractVector{<:AbstractString}
    return names_or_axis(get_vector_names_data(sinks), daf, axis)
end

# The `row_entries` a matrix fill uses when they are left out: the row names its `sinks` hold, or else the whole
# `rows_axis`.
Base.@nospecializeinfer function sinks_row_entries(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader),
    @nospecialize(rows_axis::AbstractString),
)::AbstractVector{<:AbstractString}
    return names_or_axis(get_matrix_names_data(sinks).name_per_row, daf, rows_axis)
end

# The `column_entries` a matrix fill uses when they are left out: the column names its `sinks` hold, or else the whole
# `columns_axis`.
Base.@nospecializeinfer function sinks_column_entries(
    @nospecialize(sinks::MatrixDataSinks),
    @nospecialize(daf::DafReader),
    @nospecialize(columns_axis::AbstractString),
)::AbstractVector{<:AbstractString}
    return names_or_axis(get_matrix_names_data(sinks).name_per_column, daf, columns_axis)
end

# The `keywords` which aren't `nothing`. An analysis graph builder which takes `nothing` for a left out keyword passes
# its keywords on through this, so the data source it calls applies its own default.
function given_keywords(; keywords...)::NamedTuple
    return (; (name => value for (name, value) in pairs(keywords) if value !== nothing)...)
end

# The `names` the sinks hold, or else the whole `axis`.
Base.@nospecializeinfer function names_or_axis(
    @nospecialize(names::Maybe{AbstractVector{<:AbstractString}}),
    @nospecialize(daf::DafReader),
    @nospecialize(axis::AbstractString),
)::AbstractVector{<:AbstractString}
    if names === nothing
        return axis_vector(daf, axis)
    else
        return names
    end
end

# The most results `memoized` holds.
const MEMOIZED_COUNT = 128

# A global lock to hold when accessing the `MEMOIZED_RESULTS`.
const MEMOIZED_LOCK = ReentrantLock()

# The key of a result of `memoized`: its get, the identity of each of its inputs, and the hash of its plain arguments.
# The type is concrete, so each operation on the `MEMOIZED_RESULTS` compiles once, whatever the get and its arguments
# are.
struct MemoizedKey
    get_function::Function
    input_ids::Vector{UInt}
    arguments_hash::UInt
end

function Base.isequal(left::MemoizedKey, right::MemoizedKey)::Bool
    return left.get_function === right.get_function &&
           left.input_ids == right.input_ids &&
           left.arguments_hash == right.arguments_hash
end

function Base.hash(key::MemoizedKey, seed::UInt)::UInt
    return hash(key.input_ids, hash(key.arguments_hash, hash(objectid(key.get_function), seed)))
end

# A result of `memoized`, with a reference to each of its inputs (see `memoized_reference`), and its plain arguments.
# The type is concrete, so each operation on the `MEMOIZED_RESULTS` compiles once, whatever the arguments and the result
# are.
struct MemoizedResult
    references::Vector{Any}
    arguments::Tuple
    result::Any
end

# The results of `memoized`, by their key, from the least to the most recently used.
const MEMOIZED_RESULTS = OrderedDict{MemoizedKey, MemoizedResult}()

# The result of the `compute` of the `get_function`. It is the same object for the same `inputs` and `arguments`. The
# `inputs` are the objects it reads (e.g., the array of a query), compared by identity. The `arguments` are compared by
# value. The result is dropped once one of its inputs is collected, or when more than `MEMOIZED_COUNT` results are held
# and it is the least recently used. An array result is read-only, as is each column of a data frame result and each
# element of a tuple result, since every caller shares it.
Base.@nospecializeinfer function memoized(
    compute::Function,
    @nospecialize(get_function::Function),
    inputs::Tuple,
    arguments::Tuple,
)::Any
    key = MemoizedKey(get_function, UInt[objectid(input) for input in inputs], hash(arguments))
    objects = map(memoized_object, inputs)
    held_result = lock(MEMOIZED_LOCK) do
        return memoized_held_result(key, objects, arguments)
    end
    if held_result !== nothing
        return held_result
    end

    computed_result = read_only_result(compute())
    return lock(MEMOIZED_LOCK) do
        concurrent_result = memoized_held_result(key, objects, arguments)
        if concurrent_result !== nothing
            return concurrent_result  # UNTESTED
        end
        MEMOIZED_RESULTS[key] =
            MemoizedResult(Any[memoized_reference(object) for object in objects], arguments, computed_result)
        if length(MEMOIZED_RESULTS) > MEMOIZED_COUNT
            delete!(MEMOIZED_RESULTS, first(keys(MEMOIZED_RESULTS)))
        end
        return computed_result
    end
end

# The result held for the `key`, if any, which becomes the most recently used. This first drops the results whose
# inputs were collected. The `objects` are those of the inputs, which the held references must still refer to. The
# held arguments must be equal to the `arguments`, since only their hash is in the `key`. They are compared as the type
# of the `arguments`, so the comparison isn't dispatched at run time.
function memoized_held_result(key::MemoizedKey, objects::Tuple, arguments::Tuple)::Any
    collected_keys = MemoizedKey[
        held_key for (held_key, held) in MEMOIZED_RESULTS if
        any(referred_object(held_reference) === nothing for held_reference in held.references)
    ]
    for collected_key in collected_keys
        delete!(MEMOIZED_RESULTS, collected_key)
    end

    held = get(MEMOIZED_RESULTS, key, nothing)
    if held === nothing
        return nothing
    end
    held_arguments = held.arguments
    if !all(referred_object(held_reference) === object for (held_reference, object) in zip(held.references, objects)) ||
       !(held_arguments isa typeof(arguments) && isequal(held_arguments, arguments))
        return nothing  # UNTESTED
    end
    delete!(MEMOIZED_RESULTS, key)
    MEMOIZED_RESULTS[key] = held
    return held.result
end

# The object which an input of `memoized` refers to. A weak reference can only hold a mutable object, so an immutable
# wrapper (e.g., a `ReadOnlyArray`) gives the array it wraps. An immutable array which wraps nothing (e.g., a Python
# array) gives itself.
function memoized_object(input::AbstractArray)::AbstractArray
    wrapped = parent(input)
    if ismutable(input) || wrapped === input
        return input
    else
        return memoized_object(wrapped)
    end
end

# The reference a result of `memoized` holds to an `object` of its inputs. A mutable object is held weakly, so the
# result is dropped once the object is collected. An immutable one is held as is, until the result is dropped.
function memoized_reference(object::Any)::Any
    if ismutable(object)
        return WeakRef(object)
    else
        return object
    end
end

# The object a `held_reference` of `memoized` refers to, or `nothing` if it was collected.
function referred_object(held_reference::Any)::Any
    if held_reference isa WeakRef
        return held_reference.value
    else
        return held_reference
    end
end

# A sparse array is immutable, so this is its vector of stored values.
function memoized_object(input::AbstractSparseArray)::AbstractVector
    return nonzeros(input)
end

# The `result` of a `compute` of `memoized` as every caller shares it: read-only.
function read_only_result(result::AbstractArray)::AbstractArray
    if is_read_only_array(result)
        return result
    else
        return ReadOnlyArray(result)
    end
end

function read_only_result(result::DataFrame)::DataFrame
    columns = AbstractVector[read_only_result(column) for column in eachcol(result)]
    return DataFrame(columns, names(result); copycols = false)
end

# The names of the gets and fills without their kind prefixes. Callers which use them keep working.
export fill_axes_matrix_data!
export fill_axes_names_data!
export fill_axis_names_data!
export fill_axis_vector_data!
export fill_boolean!
export fill_category!
export fill_column_boolean_annotation!
export fill_column_names_data!
export fill_column_vector_data!
export fill_correlation!
export fill_focused_type!
export fill_gene_correlation!
export fill_gene_correlation_change!
export fill_gene_expression!
export fill_genes_expression_matrix!
export fill_genes_fold_matrix!
export fill_global_flow_order!
export fill_mean_cells_per_metacell!
export fill_mean_total_UMIs_per_cell!
export fill_mean_total_UMIs_per_metacell!
export fill_module_regulators_hovers!
export fill_pooled_fraction!
export fill_pooled_UMIs!
export fill_size!
export fill_type!
export fill_umap!
export get_axes_matrix
export get_axis_entries_vector
export get_axis_vector
export get_boolean_vector
export get_category_colors
export get_category_vector
export get_column_vector
export get_correlation_vector
export get_differential_expression_report
export get_focused_type_colors
export get_focused_type_vector
export get_gene_correlation_change_vector
export get_gene_correlation_vector
export get_gene_expression_vector
export get_gene_is_correlated_vector
export get_gene_markers_correlation_vector
export get_genes_expression_matrix
export get_genes_fold_matrix
export get_global_flow_order_vector
export get_is_in_categories_vector
export get_is_in_environment_vector
export get_is_in_neighborhood_vector
export get_is_pertinent_marker_vector
export get_matrix_query
export get_mean_cells_per_metacell_vector
export get_mean_total_UMIs_per_cell_vector
export get_mean_total_UMIs_per_metacell_vector
export get_module_regulators_hovers
export get_most_correlated_gene_indices
export get_pertinent_marker_gene_indices
export get_pooled_fraction_vector
export get_pooled_UMIs_vector
export get_size_vector
export get_skeleton_gene_indices
export get_top_marker_gene_indices
export get_type_axes
export get_type_colors
export get_type_group_axes
export get_type_vector
export get_umap_vector
export get_vector_query

const fill_axes_matrix_data! = daf_fill_axes_matrix_data!
const fill_axes_names_data! = daf_fill_axes_names_data!
const fill_axis_names_data! = daf_fill_axis_names_data!
const fill_axis_vector_data! = daf_fill_axis_vector_data!
const fill_boolean! = daf_fill_boolean!
const fill_category! = daf_fill_category!
const fill_column_boolean_annotation! = gene_report_fill_column_boolean_annotation!
const fill_column_names_data! = gene_report_fill_column_names_data!
const fill_column_vector_data! = gene_report_fill_column_vector_data!
const fill_correlation! = daf_fill_correlation!
const fill_focused_type! = daf_fill_focused_type!
const fill_gene_correlation! = daf_fill_gene_correlation!
const fill_gene_correlation_change! = sharpened_fill_gene_correlation_change!
const fill_gene_expression! = daf_fill_gene_expression!
const fill_genes_expression_matrix! = daf_fill_genes_expression_matrix!
const fill_genes_fold_matrix! = daf_fill_genes_fold_matrix!
const fill_global_flow_order! = daf_fill_global_flow_order!
const fill_mean_cells_per_metacell! = daf_fill_mean_cells_per_metacell!
const fill_mean_total_UMIs_per_cell! = daf_fill_mean_total_UMIs_per_cell!
const fill_mean_total_UMIs_per_metacell! = daf_fill_mean_total_UMIs_per_metacell!
const fill_module_regulators_hovers! = gene_report_fill_module_regulators_hovers!
const fill_pooled_fraction! = daf_fill_pooled_fraction!
const fill_pooled_UMIs! = daf_fill_pooled_UMIs!
const fill_size! = daf_fill_size!
const fill_type! = daf_fill_type!
const fill_umap! = daf_fill_umap!
const get_axes_matrix = daf_get_axes_matrix
const get_axis_entries_vector = daf_get_axis_entries_vector
const get_axis_vector = daf_get_axis_vector
const get_boolean_vector = daf_get_boolean_vector
const get_category_colors = daf_get_category_colors
const get_category_vector = daf_get_category_vector
const get_column_vector = gene_report_get_column_vector
const get_correlation_vector = daf_get_correlation_vector
const get_differential_expression_report = daf_get_differential_expression_report
const get_focused_type_colors = daf_get_focused_type_colors
const get_focused_type_vector = daf_get_focused_type_vector
const get_gene_correlation_change_vector = sharpened_get_gene_correlation_change_vector
const get_gene_correlation_vector = daf_get_gene_correlation_vector
const get_gene_expression_vector = daf_get_gene_expression_vector
const get_gene_is_correlated_vector = daf_get_gene_is_correlated_vector
const get_gene_markers_correlation_vector = daf_get_gene_markers_correlation_vector
const get_genes_expression_matrix = daf_get_genes_expression_matrix
const get_genes_fold_matrix = daf_get_genes_fold_matrix
const get_global_flow_order_vector = daf_get_global_flow_order_vector
const get_is_in_categories_vector = daf_get_is_in_categories_vector
const get_is_in_environment_vector = daf_get_is_in_environment_vector
const get_is_in_neighborhood_vector = daf_get_is_in_neighborhood_vector
const get_is_pertinent_marker_vector = daf_get_is_pertinent_marker_vector
const get_matrix_query = daf_get_matrix_query
const get_mean_cells_per_metacell_vector = daf_get_mean_cells_per_metacell_vector
const get_mean_total_UMIs_per_cell_vector = daf_get_mean_total_UMIs_per_cell_vector
const get_mean_total_UMIs_per_metacell_vector = daf_get_mean_total_UMIs_per_metacell_vector
const get_module_regulators_hovers = gene_report_get_module_regulators_hovers
const get_most_correlated_gene_indices = daf_get_most_correlated_gene_indices
const get_pertinent_marker_gene_indices = daf_get_pertinent_marker_gene_indices
const get_pooled_fraction_vector = daf_get_pooled_fraction_vector
const get_pooled_UMIs_vector = daf_get_pooled_UMIs_vector
const get_size_vector = daf_get_size_vector
const get_skeleton_gene_indices = daf_get_skeleton_gene_indices
const get_top_marker_gene_indices = daf_get_top_marker_gene_indices
const get_type_axes = daf_get_type_axes
const get_type_colors = daf_get_type_colors
const get_type_group_axes = daf_get_type_group_axes
const get_type_vector = daf_get_type_vector
const get_umap_vector = daf_get_umap_vector
const get_vector_query = daf_get_vector_query

# The names of the sharpened gets and fills with the `daf_` prefix they had first. Callers which use them keep working.
export daf_fill_gene_correlation_change!
export daf_get_gene_correlation_change_vector
const daf_fill_gene_correlation_change! = sharpened_fill_gene_correlation_change!
const daf_get_gene_correlation_change_vector = sharpened_get_gene_correlation_change_vector

end  # module
