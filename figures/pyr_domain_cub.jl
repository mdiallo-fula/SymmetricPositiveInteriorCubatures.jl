using SymmetricPositiveInteriorCubatures, Plots, SummationByParts, LinearAlgebra
plotlyjs()

T = Float64
exp = false

## domain plot

# vertices = T[
#     -1 1 1 -1 -1 0 -1;
#     -1 -1 1 1 -1 0 1;
#     -1 -1 -1 -1 -1 1 -1
# ]
# plt = plot(
#     vertices[1, :], vertices[2, :], vertices[3, :];
#     linecolor=:black, linewidth=2,
#     label="", xlabel="x", ylabel="y", zlabel="z",
#     xlims=(-1.1, 1.1), ylims=(-1.1, 1.1), zlims=(-1.1, 1.1),
#     guidefontsize=14, tickfontsize=9, legendfontsize=12,
#     aspect_ratio=:equal,
#     extra_kwargs=Dict(
#         :plot => Dict(
#             # "paper_bgcolor" => "rgba(0,0,0,0)",
#             # "plot_bgcolor" => "rgba(0,0,0,0)",
#             :scene => Dict(
#                 :xaxis => Dict(:showbackground => false),
#                 :yaxis => Dict(:showbackground => false),
#                 :zaxis => Dict(:showbackground => false)
#             )
#         )
#     )
# )
# vertices = T[
#     1 0 1;
#     1 0 -1;
#     -1 1 -1
# ]
# plt = plot!(
#     vertices[1, :], vertices[2, :], vertices[3, :];
#     linecolor=:black,
#     linewidth=2,
#     label=""
# )

# display(plt)

# savefig(
#     plt,
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-domain.pdf"
#     )
# )

## cubature plots

# viridis_rev = reverse(cgrad(:viridis))
# for degree in [20, 23, 26]
#     # cub = tensor_cubature_pyr(T, degree, exp; full_tensor=false)
#     cub = get_cubature_pyr(T, degree, joinpath(@__DIR__, "..", "data", "results", "pyr", "compact"), exp)
#     levenberg_marquardt!(cub, degree; max_iter=0, verbose=true)

#     nodes = calc_nodes(cub)
#     # x = []
#     # plt = scatter(
#     #     nodes[1, :], nodes[2, :]; xlim=(-1.1, 1.1),
#     #     ylim=(-1.1, 1.1), aspect_ratio=:equal,
#     #     markersize=2, marker_z=calc_weights(cub), color=cgrad(:magma, rev=true), colorbar=false,
#     #     label="",
#     #     # title="Square: q = $degree, n = $(cub.num_nodes)",
#     #     axis=false
#     # )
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
#                         :eye => Dict(:x => 0, :y => 0, :z => -2.0),
#                         # :eye => Dict(:x => sqrt(2), :y => sqrt(2), :z => 0),
#                         # :up => Dict(:x => 0, :y => 1, :z => 0)
#                     )
#                 )
#             )
#         ),
#         # size=(2000, 2000)
#     )

#     display(plt)

#     savefig(
#         plt,
#         joinpath(
#             @__DIR__,
#             "pyr",
#             "pyr-q$degree-Bview.pdf"
#         )
#     )

# end

degree = 15

cub = Pyramid{T}()
x_coords = T[]
y_coords = T[]


# triangle 

tri_cub = get_cubature_tri(
    T, degree,
    joinpath(
        @__DIR__,
        "..",
        "data",
        "building-blocks",
        "tri_worku",
        "compact"
    )
)

nodes = SummationByParts.SymCubatures.calcnodes(tri_cub, T[0 1; 1 -1; -1 -1])
nodes[2, :] .= 0.0

plt = scatter(
    nodes[2, :], nodes[1, :];
    xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect_ratio=:equal,
    markersize=1.5, markercolor=:black,
    label="", xlabel="x", ylabel="y",
    guidefontsize=24, tickfontsize=16, legendfontsize=16
);

display(plt)

# savefig(
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-q$degree-geoA.pdf"
#     )
# )

for i in eachindex(nodes[1, :])
    if 0 <= nodes[1, i]
        push!(x_coords, T(0))
        push!(y_coords, nodes[1, i])
    end
end

# tetrahedra 

tet_cub = get_cubature_tet(
    T, degree,
    joinpath(
        @__DIR__,
        "..",
        "data",
        "building-blocks",
        "tet_worku",
        "compact"
    )
)

nodes = SummationByParts.SymCubatures.calcnodes(tet_cub, T[0 0 1; 1 -1 -1; 1 1 -1; -1 1 -1])

scatter!(
    nodes[1, :], nodes[2, :];
    xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect_ratio=:equal,
    markersize=1.5, markercolor=:black,
    label="", xlabel="x", ylabel="y",
    guidefontsize=24, tickfontsize=16, legendfontsize=16
);

display(plt)

# savefig(
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-q$degree-geoB.pdf"
#     )
# )

for i in eachindex(nodes[1, :])
    if 0 <= nodes[1, i] && nodes[1, i] <= nodes[2, i]
        push!(x_coords, nodes[1, i])
        push!(y_coords, nodes[2, i])
    end
end

# orbits 

plt = scatter(
    x_coords, y_coords;
    xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect_ratio=:equal,
    markersize=1.5, markercolor=:black,
    label="", xlabel="x", ylabel="y",
    guidefontsize=24, tickfontsize=16, legendfontsize=16
);

display(plt)

# savefig(
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-q$degree-geoC.pdf"
#     )
# )

add_tri_orbits!(cub, tri_cub; diag_tri=false)
add_tet_orbits!(cub, tet_cub; quarter_pyr=false)
nodes = calc_nodes(cub)

plt = scatter(
    nodes[1, :], nodes[2, :];
    xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect_ratio=:equal,
    markersize=1.5, markercolor=:black,
    label="", xlabel="x", ylabel="y",
    guidefontsize=24, tickfontsize=16, legendfontsize=16,
)

display(plt)

# savefig(
#     joinpath(
#         @__DIR__,
#         "pyr",
#         "pyr-q$degree-geoD.pdf"
#     )
# )