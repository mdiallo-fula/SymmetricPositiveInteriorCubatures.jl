using SymmetricPositiveInteriorCubatures, PlotlyJS

T = Float64
exp = false

## Integrand
a = 1
b = 1
c = 10
function integrand(node::Vector{T}) where {T<:Number}
    @assert (length(node) == 3) "input vector must have 2 entries"

    x, y, z = node
    return cos(a * x + b * y + c * z)
end
exact_integral::T = (8 * sin(a) * sin(b) * sin(c)) / (a * b * c)

## Our cubatures 

degrees = [i for i = 1:30]
abs_errors = T[]

for degree in degrees
    cub = get_cubature_pyr(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "results",
            "pyr",
            "compact_hp"
        ),
        false
    )
    approx_integral::T = integral_mesh(cub, integrand, 1, 1, 1)

    push!(abs_errors, abs(exact_integral - approx_integral))
end

ticks = [1 / (10^i) for i = 16:-2:0]
labels = ["10<sup>$i</sup>" for i = -16:2:0]

layout = Layout(
    plot_bgcolor="white",
    paper_bgcolor="white",
    autosize=false,
    width=1200,
    height=400,
    xaxis=attr(
        title="Degree",
        tickvals=2:2:30,
        linecolor="black",
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=14),
        titlefont=attr(color="black", size=20)
    ),
    yaxis=attr(
        title="Absolute error",
        type="log",
        tickvals=ticks,
        ticktext=labels,
        linecolor="black",
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=18),
        titlefont=attr(color="black", size=20)
    ),
    legend=attr(x=0.98, y=0.98, xanchor="right", yanchor="top", font=attr(size=20))
)

trace1 = scatter(
    x=degrees,
    y=abs_errors,
    mode="lines+markers",
    name="New",
    marker=attr(symbol="square", color="green", size=8),
    line=attr(color="green", width=2),
)

## Witherden and Vincent's cubatures
degrees = [i for i = 2:20]
abs_errors = T[]

for degree in degrees
    nodes, weights = get_cubature_pyr_js(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "jaskowiec_sukumar",
            "cubatures_pyr_sym_repository"
        )
    )
    approx_integral::T = SymmetricPositiveInteriorCubatures.CubatureTesting.integral_mesh_pyr(
        nodes,
        weights,
        integrand,
        1, 1, 1)

    push!(abs_errors, abs(exact_integral - approx_integral))
end

trace2 = scatter(
    x=degrees,
    y=abs_errors,
    mode="lines+markers",
    name="Jaskowiec-Sukumar",
    marker=attr(symbol="diamond", color="red", size=8),
    line=attr(color="red", width=2)
)

plt = plot([trace1, trace2], layout)

display(plt)

# savefig(
#     plt,
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-deg-conv-a$(a)b$(b)c$(c).pdf"
#     );
#     width=1200,
#     height=400
# )