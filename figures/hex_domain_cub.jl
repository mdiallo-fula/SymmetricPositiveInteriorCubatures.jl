using SymmetricPositiveInteriorCubatures, Plots
plotlyjs()

T = Float64
exp = false

## domain plot

vertices = T[
    1 -1 -1 1 1 1 -1 -1 1 1 1;
    1 1 -1 -1 1 1 1 -1 -1 1 1;
    1 1 1 1 1 -1 -1 -1 -1 -1 1
]
plt = plot(
    vertices[1, :], vertices[2, :], vertices[3, :];
    linecolor=:black, linewidth=2,
    label="", xlabel="x", ylabel="y", zlabel="z",
    xlims=(-1.1, 1.1), ylims=(-1.1, 1.1), zlims=(-1.1, 1.1),
    guidefontsize=14, tickfontsize=9, legendfontsize=12,
    aspect_ratio=:equal,
    extra_kwargs=Dict(
        :plot => Dict(
            # "paper_bgcolor" => "rgba(0,0,0,0)",
            # "plot_bgcolor" => "rgba(0,0,0,0)",
            :scene => Dict(
                :xaxis => Dict(:showbackground => false),
                :yaxis => Dict(:showbackground => false),
                :zaxis => Dict(:showbackground => false)
            )
        )
    )
)
vertices = T[
    -1 -1;
    1 1;
    -1 1
]
plt = plot!(
    vertices[1, :], vertices[2, :], vertices[3, :];
    linecolor=:black,
    linewidth=2,
    label=""
)
vertices = T[
    1 1;
    -1 -1;
    -1 1
]
plt = plot!(
    vertices[1, :], vertices[2, :], vertices[3, :];
    linecolor=:black,
    linewidth=2,
    label=""
)
vertices = T[
    -1 -1;
    -1 -1;
    -1 1
]
plt = plot!(
    vertices[1, :], vertices[2, :], vertices[3, :];
    linecolor=:black,
    linewidth=2,
    label=""
)

display(plt)

# savefig(
#     plt,
#     joinpath(
#         @__DIR__,
#         "cube",
#         "hex-domain.pdf"
#     )
# )

## cubature plots

# viridis_rev = reverse(cgrad(:viridis))
# for degree in [21, 25, 29]
#     cub = get_cubature_cube(T, degree, joinpath(@__DIR__, "..", "data", "results", "cube", "compact_hp"), exp)
#     levenberg_marquardt!(cub, degree; max_iter=0, verbose=true)

#     nodes = calc_nodes(cub)
#     plt = scatter3d(
#         nodes[1, :], nodes[2, :], nodes[3, :];
#         xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect_ratio=:equal,
#         markersize=1.0, marker_z=calc_weights(cub), color=cgrad(:magma, rev=true), colorbar=false,
#         label="",
#         # title="Cube: q = $degree, n = $(cub.num_nodes)", 
#         axis=false,
#         # camera=(360, 89.99),
#         extra_kwargs=Dict(
#             :plot => Dict(
#                 # :plot_bgcolor => :white,
#                 :scene => Dict(
#                     :xaxis => Dict(:showbackground => false),
#                     :yaxis => Dict(:showbackground => false),
#                     :zaxis => Dict(:showbackground => false),
#                     :camera => Dict(
#                         # :eye => Dict(:x => 0, :y => 0, :z => 2.0),
#                         :eye => Dict(:x => 2.1 / sqrt(3), :y => 2.1 / sqrt(3), :z => 2.1 / sqrt(3)),
#                         # :up => Dict(:x => 0, :y => 1, :z => 0)
#                     )
#                 )
#             )
#         )
#     )
#     display(plt)

#     savefig(
#         joinpath(
#             @__DIR__,
#             "cube",
#             "hex-q$degree-Dview.pdf"
#         )
#     )
# end