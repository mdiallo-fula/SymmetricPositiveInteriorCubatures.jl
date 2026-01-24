using SymmetricPositiveInteriorCubatures, PlotlyJS

T = Float64
exp = false

## reference cubatures 

refs = Int[]
degrees = [i for i = 1:30]

for degree in degrees
    # line cubaure 
    num_LG = Int(ceil((degree + 3) / 2))
    # our cubature on the square 
    cub_sqr = get_cubature_sqr(
        T,
        2 * (degree ÷ 2) + 1,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "results",
            "sqr",
            "compact_hp"
        ),
        exp
    )
    # reference cubature
    push!(refs, num_LG * cub_sqr.num_nodes)
end

## our cubatures 

effs = T[]

for degree in degrees
    # our cubature
    cub = get_cubature_pyr(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "results",
            "pyr",
            "compact"
        ),
        exp
    )

    # efficiency
    push!(effs, 1 - (cub.num_nodes / refs[degree]))
end

layout = Layout(
    plot_bgcolor="white",
    paper_bgcolor="white",
    autosize=false,
    width=900,
    height=500,
    xaxis=attr(
        title="Degree",
        tickvals=2:2:30,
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
        range=[0, 0.75],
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

degrees = [i for i = 2:20]
effs = T[]

for degree in degrees
    # our cubature
    _, weights = get_cubature_pyr_js(
        T,
        degree,
        joinpath(
            @__DIR__,
            "..",
            "data",
            "jaskowiec-sukumar",
            "cubatures_pyr_sym_repository"
        )
    )

    # efficiency
    push!(effs, 1 - (length(weights) / refs[degree]))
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
#         "pyr",
#         "pyr-node-eff.pdf"
#     );
#     width=900,
#     height=500
# )