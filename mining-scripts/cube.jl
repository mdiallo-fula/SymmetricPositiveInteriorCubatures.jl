using SymmetricPositiveInteriorCubatures, Plots
plotlyjs()

T = Float64
tol = 100 * machine_precision(T)

exp = false
exp_trans_param = 0.01 

max_iter = 5000
conv_check_freq = 100

initial_guess = tensor_cubature_cube
drop_rate = T(0.0)
initialization_record = "$(nameof(initial_guess)):drop_rate=$(drop_rate)"

sym_bundles = [[7], [6, 5], [4, 3, 2], [1]]
sym_bundle_priorities = [T[1e0], T[1e1, 1e0], T[1e0, 1e2, 1e4], T[1e0]]
prioriotize_small_weights = true
within_sym_prioritization::Function = prioritize_sym_orbits_v11!
within_sym_prioritization_strength::T = 5.0
skippable_syms = [[4], [2]]

degrees = Int[]
cubature_nodes = Int[]
total_nodes::Int = 0
total_iter::Int = 0 

file_cubatures = true
file_local_performance = true 
file_global_performance = true

for degree = 1:2:19
    @show degree

    ## initializing cubature 
    cub = tensor_cubature_cube(T, degree+1, exp; exp_trans_param = exp_trans_param, drop_rate = drop_rate)
    # graphing
    # nodes = calc_nodes(cub)
    # display(scatter3d(nodes[1,:], nodes[2,:], nodes[3,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), zlim=(-1.1,1.1),
    #                 markersize=0.5, aspect_ratio=:equal, label="", title="Final: $degree - $(cub.num_nodes)"))
    # optimizing initial guess
    num_iter, _ = levenberg_marquardt!(cub, degree; tol = tol, max_iter = max_iter, conv_check_freq = 300, 
                                    hist = true, verbose = false)

    for i in eachindex(sym_bundles)
        # symmetry groups to remove from 
        syms = copy(sym_bundles[i])
        # symmetry group priorities
        sym_priorities = copy(sym_bundle_priorities[i])

        # testing accuracy
        !test_accuracy(cub, degree, 4tol; verbose = true) ? (println(); continue) : nothing
        # graphing initial guess
        # nodes = calc_nodes(cub)
        # display(scatter(nodes[1,:], nodes[2,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), 
        #                 markersize=0.5, aspect_ratio=:equal, label="", title="Final: $degree - $(cub.num_nodes)"))

        ## eliminating nodes 
        num_iter += remove_orbits!(cub, degree, syms, sym_priorities, within_sym_prioritization; 
                                within_sym_prioritization_strength = within_sym_prioritization_strength, 
                                prioriotize_small_weights = prioriotize_small_weights, 
                                skippable_syms = skippable_syms, tol = tol, max_iter = max_iter, conv_check_freq = conv_check_freq, hist = true, verbose = true)
    end
    # testing domain and accuracy
    !test_domain(cub; verbose = true) || !test_accuracy(cub, degree, 2tol; verbose = true) ? (println(); continue) : nothing

    ## final cubature 
    # graphing
    # nodes = calc_nodes(cub)
    # display(scatter3d(nodes[1,:], nodes[2,:], nodes[3,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), zlim=(-1.1,1.1),
    #                 markersize=0.5, aspect_ratio=:equal, label="", title="Final: $degree - $(cub.num_nodes)"))
    # cubature filing 
    if file_cubatures
        compact_file(cub, degree, joinpath("..", "data", "results", "cube", "compact"))
        expanded_file(cub, degree, joinpath("..", "data", "results", "cube", "expanded"))
    end
    # cubature performance filing 
    if file_local_performance
        local_benchmark_file(tol, max_iter, conv_check_freq, initialization_record, sym_bundles, sym_bundle_priorities, prioriotize_small_weights, 
                            within_sym_prioritization, within_sym_prioritization_strength, skippable_syms, cub, degree, num_iter, 
                            joinpath("..", "data", "results", "cube", "local_benchmark_cube_vf2.csv"))
    end

    ## global performance info update 
    push!(degrees, degree)
    push!(cubature_nodes, cub.num_nodes)
    global total_nodes, total_iter
    total_nodes += cub.num_nodes
    total_iter += num_iter

    println()
end

## global benchmark filing 
if file_global_performance
    global_benchmark_file(tol, max_iter, conv_check_freq, exp, exp_trans_param, initialization_record, sym_bundles, sym_bundle_priorities, 
                        prioriotize_small_weights, within_sym_prioritization, within_sym_prioritization_strength, skippable_syms, 
                        degrees, cubature_nodes, total_nodes, total_iter, 
                        joinpath("..", "data", "results", "cube", "global_benchmark_cube_vf2.csv"))
end

# within_sym_prioritization_strength = 100.0

# degree = 81
# cub = tensor_cubature_cube(T, degree, exp)

# nodes = calc_nodes(cub)
# display(scatter(nodes[1,:], nodes[2,:], nodes[3,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), zlim=(-1.1,1.1), markersize=0.5, 
#                 aspect_ratio=:equal, label="", title="Initial: $degree - $(cub.num_nodes)"))

# for sym = 1:7
#     @show sym
#     cub.num_sym_orbits[sym] == 0 ? (println(); continue) : nothing
    
#     priorities = ones(T, cub.num_sym_orbits[sym])
    
#     first_param_idx, _, _, _ = orbit_info(cub, sym, 1)
#     _, last_param_idx, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])
#     # @show cub.params[first_param_idx:last_param_idx]
#     prioritize_sym_orbits_v11!(cub, sym, within_sym_prioritization_strength, priorities)
#     @show minimum(priorities), maximum(priorities)

#     println()
# end
