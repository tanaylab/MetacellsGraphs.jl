# The bodies of the generated fronts of the metacells template (`MetacellsGraphsSchema`): each display bucket's
# configuration put and values put, and the constructor of each analysis graph. They port the TS bodies of
# metacellsgraphsts (`ts/src/bodies.ts`) one to one, so both languages pass the template's fixture.
module TemplateBodies

using SomeGraphs
using TanayLabUtilities
using ..MetacellsGraphsSchema

import ..DataSources.memoized
import ..MetacellsGraphsSchema.changed_genes_graph_body
import ..MetacellsGraphsSchema.differential_expression_graph_body
import ..MetacellsGraphsSchema.gene_base_delta_correlations_graph_body
import ..MetacellsGraphsSchema.gene_gene_graph_body
import ..MetacellsGraphsSchema.genes_heatmap_graph_body
import ..MetacellsGraphsSchema.put_boolean_configuration_body!
import ..MetacellsGraphsSchema.put_boolean_values_body!
import ..MetacellsGraphsSchema.put_category_configuration_body!
import ..MetacellsGraphsSchema.put_category_values_body!
import ..MetacellsGraphsSchema.put_coordinates_configuration_body!
import ..MetacellsGraphsSchema.put_coordinates_values_body!
import ..MetacellsGraphsSchema.put_correlation_configuration_body!
import ..MetacellsGraphsSchema.put_correlation_matrix_values_body!
import ..MetacellsGraphsSchema.put_correlation_values_body!
import ..MetacellsGraphsSchema.put_expression_level_configuration_body!
import ..MetacellsGraphsSchema.put_expression_level_matrix_values_body!
import ..MetacellsGraphsSchema.put_expression_level_values_body!
import ..MetacellsGraphsSchema.put_fixed_size_configuration_body!
import ..MetacellsGraphsSchema.put_fold_configuration_body!
import ..MetacellsGraphsSchema.put_fold_matrix_values_body!
import ..MetacellsGraphsSchema.put_fold_values_body!
import ..MetacellsGraphsSchema.put_size_configuration_body!
import ..MetacellsGraphsSchema.put_size_values_body!
import ..MetacellsGraphsSchema.umap_graph_body

# The colors of a correlation: its negative end, zero, and its positive end.
const NEGATIVE_CORRELATION_COLOR = "rgb(5,10,172)"
const ZERO_CORRELATION_COLOR = "rgb(255,255,255)"
const POSITIVE_CORRELATION_COLOR = "rgb(178,10,28)"

# The significance of a gene of a differential expression report.
const NOT_SIGNIFICANT = "not significant"
const SIGNIFICANT_LATERAL = "significant (lateral)"
const SIGNIFICANT_PERTINENT = "significant (pertinent)"
const SIGNIFICANT = "significant"

# Put the names of the entries of a vector, if given. Otherwise the entities keep the names they have.
Base.@nospecializeinfer function put_vector_names_if_given!(
    @nospecialize(sinks::VectorDataSinks),
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
)::Nothing
    if name_per_entry !== nothing
        put_vector_names_data!(sinks, name_per_entry)
    end
    return nothing
end

# Put the names of the rows and of the columns of a matrix, each if given; one left out keeps the names the sinks have.
Base.@nospecializeinfer function put_matrix_names_if_given!(
    @nospecialize(sinks::MatrixDataSinks),
    name_per_row::Maybe{AbstractVector{<:AbstractString}},
    name_per_column::Maybe{AbstractVector{<:AbstractString}},
    where::AbstractString,
)::Nothing
    if name_per_row === nothing && name_per_column === nothing
        return nothing
    end
    kept = get_matrix_names_data(sinks)
    rows = name_per_row === nothing ? kept.name_per_row : name_per_row
    columns = name_per_column === nothing ? kept.name_per_column : name_per_column
    if rows === nothing || columns === nothing
        missing_side = rows === nothing ? "rows" : "columns"
        throw(ArgumentError("$(where): the $(missing_side) have no names to keep beside the given ones"))
    end
    put_matrix_names_data!(sinks; name_per_row = rows, name_per_column = columns)
    return nothing
end

# A log scale of the `log_base` (or a linear one), regularized by the `log_regularization` if it is a log scale.
function put_log_scale!(scale::ScaleConfiguration, log_base::Maybe{LogBase}, log_regularization::Real)::Nothing
    scale.log_base = log_base
    scale.log_regularization = log_base === nothing ? 0 : log_regularization
    return nothing
end

# The sizes of a count, on a log scale regularized by 1.
function configure_size!(leaf::Any, show_legend::Bool, log_base::Maybe{LogBase})::Nothing
    if leaf isa ScaleConfiguration
        put_log_scale!(leaf, log_base, 1)
    elseif leaf isa ColorsConfiguration
        leaf.palette = "YlOrRd_r"
        leaf.legend.show = show_legend
        put_log_scale!(leaf.scale, log_base, 1)
    elseif leaf isa SizesConfiguration
        leaf.legend.show = show_legend
        put_log_scale!(leaf.scale, log_base, 1)
    else
        put_log_scale!(leaf.scale, log_base, 1)
    end
    return nothing
end

# Booleans are shown only as colors: an axis, a scale and sizes are left as they are.
function configure_boolean!(leaf::Any, show_legend::Bool)::Nothing
    if leaf isa ColorsConfiguration
        leaf.palette = CategoricalPalette(; categories = ["true", "false"], colors = ["black", "lightgrey"])
        leaf.legend.show = show_legend
    end
    return nothing
end

# Correlations are never sizes, and an axis of them is linear: only colors are configured, by the range of the values.
function configure_correlation!(leaf::Any, values::AbstractArray{<:Real}, show_legend::Bool)::Nothing
    if leaf isa ColorsConfiguration
        minimum_value = 0.0
        maximum_value = 0.0
        for value in values
            if isfinite(value)
                minimum_value = min(minimum_value, Float64(value))
                maximum_value = max(maximum_value, Float64(value))
            end
        end
        if minimum_value == maximum_value
            minimum_value = -1.0
            maximum_value = 1.0
        end
        color_scale = Tuple{Float64, String}[]
        if minimum_value < 0
            push!(color_scale, (minimum_value, NEGATIVE_CORRELATION_COLOR))
        end
        push!(color_scale, (0.0, ZERO_CORRELATION_COLOR))
        if maximum_value > 0
            push!(color_scale, (maximum_value, POSITIVE_CORRELATION_COLOR))
        end
        leaf.palette = color_scale
        leaf.scale.minimum = minimum_value
        leaf.scale.maximum = maximum_value
        leaf.legend.show = show_legend
    end
    return nothing
end

# Categories are shown only as colors: an axis, a scale and sizes are left as they are.
function configure_category!(leaf::Any, palette::Any, show_legend::Bool)::Nothing
    if leaf isa ColorsConfiguration
        leaf.palette = palette
        leaf.legend.show = show_legend
    end
    return nothing
end

# An expression level's scale: a log scale regularized by the gene fraction regularization, in percents or fractions.
# The regularization puts the bottom of a percents log scale at 0.001%, so 3 digits label its powers of 10 alike; the
# ticks of a log2 scale are powers of 2, which these digits don't apply to.
function configure_expression_level_scale!(
    scale::ScaleConfiguration;
    gene_fraction_regularization::Real,
    percent::Bool,
    log_base::Maybe{LogBase},
)::Nothing
    put_log_scale!(scale, log_base, gene_fraction_regularization)
    scale.percent = percent
    scale.ticks_digits = percent && log_base !== Log2Base ? 3 : nothing
    return nothing
end

# Expression levels are never sizes: sizes are left as they are.
function configure_expression_level!(
    leaf::Any;
    gene_fraction_regularization::Real,
    percent::Bool,
    show_legend::Bool,
    log_base::Maybe{LogBase},
)::Nothing
    if leaf isa ScaleConfiguration
        configure_expression_level_scale!(leaf; gene_fraction_regularization, percent, log_base)
    elseif leaf isa AxisConfiguration
        configure_expression_level_scale!(leaf.scale; gene_fraction_regularization, percent, log_base)
    elseif leaf isa ColorsConfiguration
        configure_expression_level_scale!(leaf.scale; gene_fraction_regularization, percent, log_base)
        leaf.palette = "WtYlOrRdDm"
        leaf.scale.minimum = 0
        leaf.legend.show = show_legend
    end
    return nothing
end

# Folds are shown only as colors: an axis, a scale and sizes are left as they are.
function configure_fold!(leaf::Any, max_fold::Real, show_legend::Bool)::Nothing
    if leaf isa ColorsConfiguration
        leaf.palette = "BuWtRd"
        leaf.legend.show = show_legend
        leaf.scale.log_base = Log2Base
        leaf.scale.log_regularization = 0
        leaf.scale.minimum = 2.0^-Float64(max_fold)
        leaf.scale.maximum = 2.0^Float64(max_fold)
    end
    return nothing
end

# Coordinates are shown only along an axis: at its edge, with no ticks and no grid.
function configure_coordinates!(leaf::Any)::Nothing
    if leaf isa AxisConfiguration
        leaf.position = EdgePosition
        leaf.show_ticks = false
        leaf.show_grid = false
    end
    return nothing
end

# Fail unless a fold range is positive.
function check_max_fold(max_fold::Real, where::AbstractString)::Nothing
    if !(max_fold > 0)
        throw(ArgumentError("$(where).max_fold: must be positive, got: $(max_fold)"))
    end
    return nothing
end

# Fail unless a regularization isn't negative.
function check_regularization(gene_fraction_regularization::Real, where::AbstractString)::Nothing
    if !(gene_fraction_regularization >= 0)
        throw(
            ArgumentError(
                "$(where).gene_fraction_regularization: must not be negative, got: $(gene_fraction_regularization)",
            ),
        )
    end
    return nothing
end

# The ratios (2 to the power of each fold) of some folds, in single precision, as a fold's precision is enough for its
# ratio. A ratio is never 0, so the ratios are dense even when the folds are sparse. The same folds give the same array.
function ratios(fold_per_element::AbstractArray{<:Real})::AbstractArray{Float32}
    return memoized(ratios, (fold_per_element,), ()) do
        ratio_per_element = Array{Float32}(undef, size(fold_per_element))
        ratio_per_element .= Float32.(2.0 .^ Float64.(fold_per_element))
        return ratio_per_element
    end
end

# The hover format of an expression level: the given (or computed) one, as a percent if `percent`, followed by the
# exponent in the `log_base` (if any).
function expression_level_hover_format(
    hover_format::Maybe{HoverFormat};
    percent::Bool,
    log_base::Maybe{LogBase},
)::HoverFormat
    return log_hover_format(something(hover_format, DEFAULT_HOVER_FORMAT); log_base, percent)
end

# The hover format of a ratio of a fold: the given (or computed) one, followed by the fold (its exponent in base 2).
function fold_hover_format(hover_format::Maybe{HoverFormat})::HoverFormat
    return log_hover_format(something(hover_format, DEFAULT_HOVER_FORMAT); log_base = Log2Base)
end

# The default expression level hover format, by whether it is shown as a `percent`.
function default_expression_level_hover_format(percent::Bool)::HoverFormat
    return percent ? EXPRESSION_LEVEL_PERCENT_HOVER_FORMAT_FOR_GRAPHS : EXPRESSION_LEVEL_HOVER_FORMAT_FOR_GRAPHS
end

# The rule of the significance of a gene: its q value is below the `max_q_value`, and its absolute fold is at least the
# `significant_fold` (if any), whose ratio is written with up to 3 significant digits (`q < 0.05, fold >= 8x`). The
# numbers are written as JavaScript writes them.
function significance_rule(max_q_value::Real, significant_fold::Maybe{Real})::String
    if significant_fold === nothing
        return fill_template(
            "q < {max_q_value}";
            parameters = Dict("max_q_value" => Float64(max_q_value)),
            purpose = TitlePurpose,
        )
    else
        ratio = round(2.0^Float64(significant_fold); sigdigits = 3)
        return fill_template(
            "q < {max_q_value}, fold >= {ratio}x";
            parameters = Dict("max_q_value" => Float64(max_q_value), "ratio" => ratio),
            purpose = TitlePurpose,
        )
    end
end

# The direction of the label of each entry: away from the rising diagonal if its fold rank is from 1 to the
# `labels_count`, and `nothing` (no label) otherwise. The same ranks give the same read-only vector.
function label_direction_per_entry(
    fold_rank_per_entry::AbstractVector{<:Integer},
    labels_count::Integer,
)::AbstractVector{Maybe{LabelDirection}}
    label_direction_per_ranked_entry = memoized(label_direction_per_entry, (fold_rank_per_entry,), (labels_count,)) do
        return Maybe{LabelDirection}[
            1 <= rank <= labels_count ? AwayFromRisingDiagonalDirection : nothing for rank in fold_rank_per_entry
        ]
    end
    return label_direction_per_ranked_entry::AbstractVector{Maybe{LabelDirection}}
end

# The categories of the significance of the genes of a differential expression report, by whether any of them is
# lateral. A pertinent gene is told apart from a lateral one only when there are laterals.
function significance_categories(has_laterals::Bool)::Vector{String}
    if has_laterals
        return [NOT_SIGNIFICANT, SIGNIFICANT_LATERAL, SIGNIFICANT_PERTINENT]
    else
        return [NOT_SIGNIFICANT, SIGNIFICANT]
    end
end

# The palette of the significance of the genes of a differential expression report, by whether any of them is lateral.
# somegraphsts draws the categories in the order of the palette, so the last ones are drawn on top.
function significance_palette(has_laterals::Bool)::CategoricalPalette
    return CategoricalPalette(;
        categories = significance_categories(has_laterals),
        colors = has_laterals ? ["grey", "blue", "red"] : ["grey", "red"],
    )
end

Base.@nospecializeinfer function put_size_configuration_body!(
    @nospecialize(sinks::Sinks);
    show_legend::Bool,
    log_base::Maybe{LogBase},
)::Nothing
    visit_configuration_sinks(sinks) do leaf
        return configure_size!(leaf, show_legend, log_base)
    end
    return nothing
end

Base.@nospecializeinfer function put_size_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    value_per_entry::AbstractVector{<:Real};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    show_legend::Bool,
    log_base::Maybe{LogBase},
    hover_format::Maybe{HoverFormat} = SIZE_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    values_hover_format = log_hover_format(something(hover_format, DEFAULT_HOVER_FORMAT); log_base)
    put_vector_data!(sinks, value_per_entry; title, hover_format = values_hover_format)  # NOJET
    put_size_configuration_body!(sinks; show_legend, log_base)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_fixed_size_configuration_body!(@nospecialize(sinks::Sinks); size::Real)::Nothing
    visit_configuration_sinks(sinks) do leaf
        if !(leaf isa SizesConfiguration)
            throw(
                ArgumentError(
                    "put_fixed_size_configuration: a fixed size applies only to sizes, not to: $(nameof(typeof(leaf)))",
                ),
            )
        end
        leaf.fixed = size
        return nothing
    end
    return nothing
end

Base.@nospecializeinfer function put_boolean_configuration_body!(
    @nospecialize(sinks::Sinks);
    show_legend::Bool,
)::Nothing
    visit_configuration_sinks(sinks) do leaf
        return configure_boolean!(leaf, show_legend)
    end
    return nothing
end

Base.@nospecializeinfer function put_boolean_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    value_per_entry::AbstractVector{<:Bool};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    show_legend::Bool,
)::Nothing
    # The values are the strings `true` and `false`, as a categorical palette is keyed by strings. They are dense even
    # if the values are sparse, since `SparseArrays` doesn't hold strings. The same values give the same strings.
    string_per_entry = memoized(put_boolean_values_body!, (value_per_entry,), ()) do
        return String[string(value) for value in value_per_entry]
    end
    put_vector_data!(sinks, string_per_entry::AbstractVector{String}; title)
    put_boolean_configuration_body!(sinks; show_legend)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_correlation_configuration_body!(
    @nospecialize(sinks::Sinks);
    values::AbstractArray{<:Real},
    show_legend::Bool,
)::Nothing
    visit_configuration_sinks(sinks) do leaf
        return configure_correlation!(leaf, values, show_legend)
    end
    return nothing
end

Base.@nospecializeinfer function put_correlation_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    value_per_entry::AbstractVector{<:Real};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    show_legend::Bool,
    hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    put_vector_data!(sinks, value_per_entry; title, hover_format = something(hover_format, DEFAULT_HOVER_FORMAT))
    put_correlation_configuration_body!(sinks; values = value_per_entry, show_legend)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_correlation_matrix_values_body!(
    @nospecialize(sinks::MatrixDataSinks),
    value_per_row_per_column::AbstractMatrix{<:Real};
    name_per_row::Maybe{AbstractVector{<:AbstractString}},
    name_per_column::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    show_legend::Bool,
    hover_format::Maybe{HoverFormat} = CORRELATION_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    put_matrix_data!(
        sinks,
        value_per_row_per_column;
        title,
        hover_format = something(hover_format, DEFAULT_HOVER_FORMAT),
    )
    put_correlation_configuration_body!(sinks; values = value_per_row_per_column, show_legend)
    put_matrix_names_if_given!(sinks, name_per_row, name_per_column, "put_correlation_matrix_values")
    return nothing
end

Base.@nospecializeinfer function put_category_configuration_body!(
    @nospecialize(sinks::Sinks),
    palette::Any;
    show_legend::Bool,
)::Nothing
    visit_configuration_sinks(sinks) do leaf
        return configure_category!(leaf, palette, show_legend)
    end
    return nothing
end

Base.@nospecializeinfer function put_category_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    value_per_entry::AbstractVector{<:AbstractString};
    palette::Any,
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    show_legend::Bool,
)::Nothing
    put_vector_data!(sinks, value_per_entry; title)
    put_category_configuration_body!(sinks, palette; show_legend)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_expression_level_configuration_body!(
    @nospecialize(sinks::Sinks);
    gene_fraction_regularization::Real,
    percent::Bool,
    show_legend::Bool,
    log_base::Maybe{LogBase},
)::Nothing
    check_regularization(gene_fraction_regularization, "put_expression_level_configuration")
    visit_configuration_sinks(sinks) do leaf
        return configure_expression_level!(leaf; gene_fraction_regularization, percent, show_legend, log_base)
    end
    return nothing
end

Base.@nospecializeinfer function put_expression_level_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    value_per_entry::AbstractVector{<:Real};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    gene_fraction_regularization::Real,
    percent::Bool,
    show_legend::Bool,
    log_base::Maybe{LogBase},
    hover_format::Maybe{HoverFormat} = default_expression_level_hover_format(percent),
)::Nothing
    check_regularization(gene_fraction_regularization, "put_expression_level_values")
    values_hover_format = expression_level_hover_format(hover_format; percent, log_base)
    put_vector_data!(sinks, value_per_entry; title, hover_format = values_hover_format)
    put_expression_level_configuration_body!(sinks; gene_fraction_regularization, percent, show_legend, log_base)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_expression_level_matrix_values_body!(
    @nospecialize(sinks::MatrixDataSinks),
    value_per_row_per_column::AbstractMatrix{<:Real};
    name_per_row::Maybe{AbstractVector{<:AbstractString}},
    name_per_column::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    gene_fraction_regularization::Real,
    percent::Bool,
    show_legend::Bool,
    log_base::Maybe{LogBase},
    hover_format::Maybe{HoverFormat} = default_expression_level_hover_format(percent),
)::Nothing
    check_regularization(gene_fraction_regularization, "put_expression_level_matrix_values")
    values_hover_format = expression_level_hover_format(hover_format; percent, log_base)
    put_matrix_data!(sinks, value_per_row_per_column; title, hover_format = values_hover_format)
    put_expression_level_configuration_body!(sinks; gene_fraction_regularization, percent, show_legend, log_base)
    put_matrix_names_if_given!(sinks, name_per_row, name_per_column, "put_expression_level_matrix_values")
    return nothing
end

Base.@nospecializeinfer function put_fold_configuration_body!(
    @nospecialize(sinks::Sinks);
    max_fold::Real,
    show_legend::Bool,
)::Nothing
    check_max_fold(max_fold, "put_fold_configuration")
    visit_configuration_sinks(sinks) do leaf
        return configure_fold!(leaf, max_fold, show_legend)
    end
    return nothing
end

Base.@nospecializeinfer function put_fold_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    fold_per_entry::AbstractVector{<:Real};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    max_fold::Real,
    show_legend::Bool,
    hover_format::Maybe{HoverFormat} = FOLD_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    check_max_fold(max_fold, "put_fold_values")
    put_vector_data!(sinks, ratios(fold_per_entry); title, hover_format = fold_hover_format(hover_format))
    put_fold_configuration_body!(sinks; max_fold, show_legend)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

Base.@nospecializeinfer function put_fold_matrix_values_body!(
    @nospecialize(sinks::MatrixDataSinks),
    fold_per_row_per_column::AbstractMatrix{<:Real};
    name_per_row::Maybe{AbstractVector{<:AbstractString}},
    name_per_column::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
    max_fold::Real,
    show_legend::Bool,
    hover_format::Maybe{HoverFormat} = FOLD_HOVER_FORMAT_FOR_GRAPHS,
)::Nothing
    check_max_fold(max_fold, "put_fold_matrix_values")
    put_matrix_data!(sinks, ratios(fold_per_row_per_column); title, hover_format = fold_hover_format(hover_format))
    put_fold_configuration_body!(sinks; max_fold, show_legend)
    put_matrix_names_if_given!(sinks, name_per_row, name_per_column, "put_fold_matrix_values")
    return nothing
end

Base.@nospecializeinfer function put_coordinates_configuration_body!(@nospecialize(sinks::Sinks))::Nothing
    visit_configuration_sinks(sinks) do leaf
        return configure_coordinates!(leaf)
    end
    return nothing
end

# A coordinate is the arbitrary output of a projection, so there is nothing worth saying about one in a hover, nor is
# it something a heatmap side is arranged by: only the values are put.
Base.@nospecializeinfer function put_coordinates_values_body!(
    @nospecialize(sinks::VectorDataSinks),
    coordinate_per_entry::AbstractVector{<:Real};
    name_per_entry::Maybe{AbstractVector{<:AbstractString}},
    title::Maybe{AbstractString},
)::Nothing
    visit_data_sinks(sinks) do leaf
        if leaf isa VectorTitledData
            leaf.vector = coordinate_per_entry
            leaf.title = title
        elseif leaf isa VectorOnlyData
            leaf.vector = coordinate_per_entry
        end
        return nothing
    end
    put_coordinates_configuration_body!(sinks)
    put_vector_names_if_given!(sinks, name_per_entry)
    return nothing
end

function gene_gene_graph_body(;
    name_per_entry::AbstractVector{<:AbstractString},
    x_value_per_entry::AbstractVector{<:Real},
    y_value_per_entry::AbstractVector{<:Real},
    points_title::Maybe{AbstractString},
    x_title::Maybe{AbstractString},
    y_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
    gene_fraction_regularization::Real,
    log_base::Maybe{LogBase},
    percent::Bool,
    same_scale::Bool,
    maximum_fraction::Maybe{Real},
)::PointsGraph
    graph = points_graph(; figure_title)
    graph.configuration.points_title = points_title
    graph.configuration.same_scale = same_scale
    if maximum_fraction !== nothing
        for axis in (graph.configuration.x_axis, graph.configuration.y_axis)
            axis.scale.minimum = 0
            axis.scale.maximum = maximum_fraction
        end
    end
    for (sinks, value_per_entry, title) in (
        (x_axis_vector_fields(graph), x_value_per_entry, x_title),
        (y_axis_vector_fields(graph), y_value_per_entry, y_title),
    )
        put_expression_level_values_body!(
            sinks,
            value_per_entry;
            name_per_entry,
            title,
            gene_fraction_regularization,
            percent,
            show_legend = true,
            log_base,
        )
    end
    return graph
end

function umap_graph_body(;
    name_per_entry::AbstractVector{<:AbstractString},
    x_coordinate_per_entry::AbstractVector{<:Real},
    y_coordinate_per_entry::AbstractVector{<:Real},
    points_title::Maybe{AbstractString},
    x_title::Maybe{AbstractString},
    y_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
)::PointsGraph
    graph = points_graph(; figure_title)
    graph.configuration.points_title = points_title
    for (sinks, coordinate_per_entry, title) in (
        (x_axis_vector_fields(graph), x_coordinate_per_entry, x_title),
        (y_axis_vector_fields(graph), y_coordinate_per_entry, y_title),
    )
        put_coordinates_values_body!(sinks, coordinate_per_entry; name_per_entry, title)
    end
    return graph
end

function differential_expression_graph_body(;
    name_per_entry::AbstractVector{<:AbstractString},
    x_value_per_entry::AbstractVector{<:Real},
    y_value_per_entry::AbstractVector{<:Real},
    x_UMIs_per_entry::AbstractVector{<:Real},
    y_UMIs_per_entry::AbstractVector{<:Real},
    fold_per_entry::AbstractVector{<:Real},
    q_value_per_entry::AbstractVector{<:Real},
    is_lateral_per_entry::AbstractVector{<:Bool},
    significance_per_entry::AbstractVector{<:AbstractString},
    fold_rank_per_entry::AbstractVector{<:Integer},
    x_title::Maybe{AbstractString},
    y_title::Maybe{AbstractString},
    x_UMIs_title::Maybe{AbstractString},
    y_UMIs_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
    gene_fraction_regularization::Real,
    log_base::Maybe{LogBase},
    percent::Bool,
    same_scale::Bool,
    maximum_fraction::Maybe{Real},
    band_fold::Maybe{Real},
    labels_count::Integer,
    max_q_value::Real,
    significant_fold::Maybe{Real},
    colors_title::Maybe{AbstractString} = significance_rule(max_q_value, significant_fold),
)::PointsGraph
    where = "differential_expression_graph"
    if band_fold !== nothing && !(band_fold > 0)
        throw(ArgumentError("$(where).band_fold: must be positive, got: $(band_fold)"))
    end
    if !(labels_count >= 0)
        throw(ArgumentError("$(where).labels_count: must not be negative, got: $(labels_count)"))
    end
    if !(max_q_value > 0)
        throw(ArgumentError("$(where).max_q_value: must be positive, got: $(max_q_value)"))
    end
    if significant_fold !== nothing && !(significant_fold >= 0)
        throw(ArgumentError("$(where).significant_fold: must not be negative, got: $(significant_fold)"))
    end
    has_laterals = any(is_lateral_per_entry)
    categories = significance_categories(has_laterals)
    for (index, significance) in enumerate(significance_per_entry)
        if !(significance in categories)
            throw(
                ArgumentError(
                    "$(where).significance_per_entry[$(index - 1)]: must be one of " *
                    "$(join(repr.(categories), ", ")), got: $(repr(significance))",
                ),
            )
        end
    end

    graph = points_graph(; figure_title)
    graph.configuration.points_title = "gene"
    graph.configuration.same_scale = same_scale
    entities = points_entities(graph)
    for (UMIs_per_entry, title) in ((x_UMIs_per_entry, x_UMIs_title), (y_UMIs_per_entry, y_UMIs_title))
        put_size_values_body!(entities, UMIs_per_entry; name_per_entry, title, show_legend = true, log_base = Log10Base)
    end
    for (sinks, value_per_entry, title) in (
        (x_axis_vector_fields(graph), x_value_per_entry, x_title),
        (y_axis_vector_fields(graph), y_value_per_entry, y_title),
    )
        put_expression_level_values_body!(
            sinks,
            value_per_entry;
            name_per_entry,
            title,
            gene_fraction_regularization,
            percent,
            show_legend = true,
            log_base,
        )
    end
    if maximum_fraction !== nothing
        for axis in (graph.configuration.x_axis, graph.configuration.y_axis)
            axis.scale.minimum = 0
            axis.scale.maximum = maximum_fraction
        end
    end
    put_vector_data!(
        entities,
        ratios(fold_per_entry);
        title = "fold",
        hover_format = fold_hover_format(FOLD_HOVER_FORMAT_FOR_GRAPHS),
    )
    put_vector_data!(entities, q_value_per_entry; title = "q value", hover_format = ScientificFormat(; digits = 2))
    put_boolean_values_body!(entities, is_lateral_per_entry; name_per_entry, title = "is_lateral", show_legend = true)

    colors = points_colors_vector_fields(graph)
    put_vector_data!(colors, significance_per_entry; is_hovered = false)
    palette = significance_palette(has_laterals)
    visit_configuration_sinks(colors) do leaf
        if leaf isa ColorsConfiguration
            leaf.palette = palette
            leaf.legend.show = true
            leaf.title = colors_title
        end
        return nothing
    end
    graph.data.points.label_directions = label_direction_per_entry(fold_rank_per_entry, labels_count)

    if band_fold !== nothing
        bands = graph.configuration.diagonal_bands
        bands.low.offset = 2.0^-Float64(band_fold)
        bands.low.line.style = DashLine
        bands.middle.offset = 1
        bands.high.offset = 2.0^Float64(band_fold)
    end
    return graph
end

function gene_base_delta_correlations_graph_body(;
    name_per_entry::AbstractVector{<:AbstractString},
    x_value_per_entry::AbstractVector{<:Real},
    y_value_per_entry::AbstractVector{<:Real},
    base_correlation_per_entry::AbstractVector{<:Real},
    new_correlation_per_entry::AbstractVector{<:Real},
    is_correlated_per_entry::AbstractVector{<:Bool},
    points_title::Maybe{AbstractString},
    x_title::Maybe{AbstractString},
    y_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
    gene_fraction_regularization::Real,
)::PointsGraph
    graph = points_graph(; figure_title)
    graph.configuration.points_title = points_title
    graph.configuration.x_axis.scale.include_hidden = false
    graph.configuration.y_axis.scale.include_hidden = false
    entities = points_entities(graph)
    for (correlation_per_entry, title) in
        ((base_correlation_per_entry, "base correlation"), (new_correlation_per_entry, "new correlation"))
        put_correlation_values_body!(entities, correlation_per_entry; name_per_entry, title, show_legend = true)
    end
    put_correlation_values_body!(
        x_axis_vector_fields(graph),
        x_value_per_entry;
        name_per_entry,
        title = x_title,
        show_legend = true,
    )
    put_expression_level_values_body!(
        y_axis_vector_fields(graph),
        y_value_per_entry;
        name_per_entry,
        title = y_title,
        gene_fraction_regularization,
        percent = true,
        show_legend = true,
        log_base = Log10Base,
    )
    put_vector_mask_data!(entities, Vector{Bool}(is_correlated_per_entry))
    return graph
end

function genes_heatmap_graph_body(;
    name_per_row::AbstractVector{<:AbstractString},
    name_per_column::AbstractVector{<:AbstractString},
    fold_per_row_per_column::AbstractMatrix{<:Real},
    is_significant_per_row::Maybe{AbstractVector{<:Bool}},
    rows_axis_title::Maybe{AbstractString},
    columns_axis_title::Maybe{AbstractString},
    colors_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
    max_fold::Real,
)::HeatmapGraph
    graph = heatmap_graph(; figure_title)
    put_fold_matrix_values_body!(
        entries_matrix_fields(graph),
        fold_per_row_per_column;
        name_per_row,
        name_per_column,
        title = colors_title,
        max_fold,
        show_legend = true,
    )
    if is_significant_per_row !== nothing
        put_vector_mask_data!(rows_entities(graph), is_significant_per_row)
    end
    configuration = graph.configuration
    configuration.origin = HeatmapTopLeft
    configuration.rows.title = rows_axis_title
    configuration.rows.tree_source = size(fold_per_row_per_column, 1) > 1 ? ClusteredTree : nothing
    configuration.columns.title = columns_axis_title
    configuration.columns.show_ticks = false
    configuration.columns.tree_source = size(fold_per_row_per_column, 2) > 1 ? ClusteredTree : nothing
    return graph
end

function changed_genes_graph_body(;
    name_per_entry::AbstractVector{<:AbstractString},
    degraded_value_per_entry::AbstractVector{<:Real},
    improved_value_per_entry::AbstractVector{<:Real},
    degraded_regulators_hover_per_entry::AbstractVector{<:AbstractString},
    improved_regulators_hover_per_entry::AbstractVector{<:AbstractString},
    value_axis_title::Maybe{AbstractString},
    bar_axis_title::Maybe{AbstractString},
    figure_title::Maybe{AbstractString},
)::SeriesBarsGraph
    graph = series_bars_graph(; figure_title)
    configuration = graph.configuration
    configuration.values_orientation = HorizontalValues
    configuration.mirrored = true
    configuration.value_axis.title = value_axis_title
    configuration.value_axis.scale.percent = true
    configuration.bar_axis.title = bar_axis_title
    put_vector_names_data!(bars_entities(graph), name_per_entry)
    # The series are the 2 sides of the butterfly, so their colors say which side a bar is on. The hover of a bar gives
    # its value as a percent, as the axis does, then what the sharpening moved the gene with.
    for (name, color, value_per_entry, regulators_hover_per_entry) in (
        ("degraded", "darkred", degraded_value_per_entry, degraded_regulators_hover_per_entry),
        ("improved", "darkblue", improved_value_per_entry, improved_regulators_hover_per_entry),
    )
        series = add_series!(graph, SeriesData(; name, color))
        put_vector_data!(
            series.values,
            value_per_entry;
            title = "base neighborhoods",
            hover_format = PercentFormat(; digits = 1),
        )
        visit_data_sinks(series.entities) do leaf
            if leaf isa VectorEntitiesData
                add_hovers!(leaf, regulators_hover_per_entry)
            end
            return nothing
        end
    end
    return graph
end

end  # module
