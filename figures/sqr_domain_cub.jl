using SymmetricPositiveInteriorCubatures, Plots
plotlyjs()

T = Float64
exp = false

# domain plot

vertices = T[1 1 -1 -1 1; 1 -1 -1 1 1]
plt = plot(
    vertices[1, :], vertices[2, :];
    linecolor=:black, linewidth=2,
    label="", xlabel="x", ylabel="y",
    xlims=(-1.1, 1.1), ylims=(-1.1, 1.1),
    guidefontsize=24, tickfontsize=16, legendfontsize=16,
    aspect_ratio=:equal,
    # axis=false,
)
display(plt)

# savefig(
#     plt,
#     joinpath(
#         @__DIR__,
#         "sqr",
#         "sqr-domain.pdf"
#     )
# )


## cubature plots

# viridis_rev = reverse(cgrad(:viridis))
# for degree in [21, 31, 41, 51]
#     cub = get_cubature_sqr(T, degree, joinpath(@__DIR__, "..", "data", "results", "sqr", "compact"), exp)
#     levenberg_marquardt!(cub, degree; max_iter=0)

#     nodes = calc_nodes(cub)
#     plt = scatter(
#         nodes[1, :], nodes[2, :]; xlim=(-1.1, 1.1),
#         ylim=(-1.1, 1.1), aspect_ratio=:equal,
#         markersize=1.8, marker_z=calc_weights(cub), color=cgrad(:magma, rev=true), colorbar=false,
#         label="",
#         # title="Square: q = $degree, n = $(cub.num_nodes)",
#         axis=false
#     )
#     display(plt)

#     savefig(
#         joinpath(
#             @__DIR__,
#             "..",
#             "data",
#             "figures",
#             "sqr-q$degree.pdf"
#         )
#     )
# end