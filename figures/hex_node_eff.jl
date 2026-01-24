using SymmetricPositiveInteriorCubatures, PlotlyJS

T = Float64
exp = false

## our cubatures 

degrees = [i for i = 1:2:45]
effs = T[]

for degree in degrees
    # our cubature
    cub = get_cubature_cube(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "results",
            "cube",
            "compact"
        ),
        exp
    )
    # reference cubature 
    ref_nodes = ((degree + 1) / 2)^3
    # efficiency
    push!(effs, 1 - (cub.num_nodes / ref_nodes))
end

layout = Layout(
    plot_bgcolor="white",
    paper_bgcolor="white",
    autosize=false,
    width=900,
    height=500,
    xaxis=attr(
        title="Degree",
        tickvals=1:4:45,
        linecolor="black",
        # zeroline=true, zerolinecolor="lightgray", zerolinewidth=1,
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=20),
        titlefont=attr(color="black", size=24)
    ),
    yaxis=attr(
        title="Efficiency",
        tickvals=0.1:0.1:0.8,
        range=[0, 0.7],
        # zeroline=true, zerolinecolor="lightgray", zerolinewidth=1,
        linecolor="black",
        showgrid=true,
        gridcolor="lightgray",
        tickfont=attr(color="black", size=20),
        titlefont=attr(color="black", size=24)
    ),
    legend=attr(x=0.98, y=0.5, xanchor="right", yanchor="top", font=attr(size=24))
)

trace1 = scatter(
    x=degrees,
    y=effs,
    mode="lines+markers",
    name="New",
    marker=attr(symbol="square", color="green", size=8),
    line=attr(color="green", width=2),
)

## witherden-vincent's cubatures

degrees = [i for i = 5:2:21]
effs = T[]

for degree in degrees
    # our cubature
    _, weights = get_cubature_cube_js(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "jaskowiec-sukumar",
            "cubatures_hex_sym_repository"
        )
    )
    # reference cubature 
    ref_nodes = ((degree + 1) / 2)^3
    # efficiency
    push!(effs, 1 - (length(weights) / ref_nodes))
end

trace2 = scatter(
    x=degrees,
    y=effs,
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
#         "cube",
#         "hex-node-eff.pdf"
#     );
#     width=900,
#     height=500
# )