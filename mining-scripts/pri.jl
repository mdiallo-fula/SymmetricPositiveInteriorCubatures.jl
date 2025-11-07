using SymmetricPositiveInteriorCubatures, Plots, Base.Threads
using LinearAlgebra: norm
plotlyjs()

T = Float64
tol = 100 * machine_precision(T)

exp = false
exp_trans_param = 0.01 

max_iter = 2400
conv_check_freq = 200

full_tensor = false
initial_guess = tensor_cubature_pri
full_tensor ? initialization_record = "$(nameof(initial_guess)):full_tensor" : 
              initialization_record = "$(nameof(initial_guess)):!full_tensor"

sym_bundles = [[6], [5], [4], [3], [2], [1]]
sym_bundle_priorities = [T[1e0], T[1e0], T[1e0], T[1e0], [1e0], T[1e0]]
prioriotize_small_weights = true
within_sym_prioritization::Function = prioritize_sym_orbits_v11!
within_sym_prioritization_strength::T = 10.0
skippable_syms = [Int[]]

degrees = Int[]
cubature_nodes = Int[]
total_nodes::Int = 0
total_iter::Int = 0 

file_cubatures = true
file_local_performance = true 
file_global_performance = true

for degree = 15:20
    ## initializing cubature 
    cub = initial_guess(T, degree, exp; exp_trans_param = exp_trans_param, full_tensor = full_tensor)
    num_iter, _ = levenberg_marquardt!(cub, degree; tol = tol, max_iter = max_iter, conv_check_freq = conv_check_freq, 
                                    hist = true, verbose = false)
    @show cub.orbit_weights[1:sum(cub.num_sym_orbits[1:2])]

    for i in eachindex(sym_bundles)
        # symmetry groups to remove from 
        syms = copy(sym_bundles[i])
        # symmetry group priorities
        sym_priorities = copy(sym_bundle_priorities[i])

        # testing accuracy
        !test_accuracy(cub, degree, 2tol; verbose = true) ? (println(); continue) : nothing
        # graphing initial guess
        # nodes = calc_nodes(cub)
        # display(scatter(nodes[1,:], nodes[2,:], nodes[3,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), zlim=(-1.1,1.1), 
        #                 markersize=0.5, aspect_ratio=:equal, label="", title="Final: $degree - $(cub.num_nodes)"))

        ## eliminating nodes 
        num_iter += remove_orbits!(cub, degree, syms, sym_priorities, within_sym_prioritization; 
                                within_sym_prioritization_strength = within_sym_prioritization_strength, 
                                prioriotize_small_weights = prioriotize_small_weights, skippable_syms = skippable_syms, 
                                tol = tol, max_iter = max_iter, conv_check_freq = conv_check_freq, hist = true, verbose = true)
	sleep(60)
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
        compact_file(cub, degree, joinpath("..", "data", "results", "pri", "compact"))
        expanded_file(cub, degree, joinpath("..", "data", "results", "pri", "expanded"))
    end
    # cubature performance filing 
    if file_local_performance
        local_benchmark_file(tol, max_iter, conv_check_freq, initialization_record, sym_bundles, sym_bundle_priorities, prioriotize_small_weights, 
                            within_sym_prioritization, within_sym_prioritization_strength, skippable_syms, cub, degree, num_iter, 
                            joinpath("..", "data", "results", "pri", "local_benchmark_pri_v2.csv"))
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
                        joinpath("..", "data", "results", "pri", "global_benchmark_pri_v2.csv"))
end



# within_sym_prioritization_strength::T = 100.0

# degree = 81
# cub = tensor_cubature_pri(T, degree, exp, full_tensor = false)

# nodes = calc_nodes(cub)
# display(scatter3d(nodes[1,:], nodes[2,:], nodes[3,:], xlim=(-1.1,1.1), ylim=(-1.1,1.1), zlim=(-1.1,1.1), 
#                 markersize=0.5, aspect_ratio=:equal, label="", title="Initial: $degree - $(cub.num_nodes)"))

# for sym = 1:6
#     @show sym
#     cub.num_sym_orbits[sym] == 0 ? (println(); continue) : nothing
    
#     priorities = ones(T, cub.num_sym_orbits[sym])
    
#     first_param_idx, _, _, _ = orbit_info(cub, sym, 1)
#     _, last_param_idx, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])
#     # @show cub.params[first_param_idx:last_param_idx]
#     prioritize_sym_orbits_v11!(cub, sym, within_sym_prioritization_strength, priorities)
#     # @show priorities
#     @show minimum(priorities), maximum(priorities)

#     println()
# end
