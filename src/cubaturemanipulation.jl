module CubatureManipulation

export scale_weights, remove_orbit!, make_rand_orbit, add_orbit!

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, orbit_info, brief_orbit_info,
                            inverse_cartesian_weight, machine_precision, NUM_SYM_PARAMS_SQR, NUM_SYM_PARAMS_CUBE,
                            NUM_SYM_PARAMS_PYR, NUM_SYM_PARAMS_PRI, NUM_SYM_ORBIT_NODES_SQR, NUM_SYM_ORBIT_NODES_CUBE, 
                            NUM_SYM_ORBIT_NODES_PYR, NUM_SYM_ORBIT_NODES_PRI

"""
### CubatureManipulation.scale_weights
returns a copy of the weights of `cub` scaled according to `scalers` 

**Input**
* `cub`: a symmetric cubature 
* `scalers`: an array specifying the scaler for each symmetry group

**Output**
* `scaled_weights`: cubature's weights scaled according to `scalers`

"""
function scale_weights(cub::SymmetricCubature{T}, scalers::Array{T, 1}) where {T}
	@assert (length(cub.num_sym_orbits) == length(scalers)) "the number of scalers and cubature symmetry goups must be the same"

	scaled_weights = copy(cub.orbit_weights)

	for sym in eachindex(scalers)
		@assert (0 < scalers[sym]) "scalers must be positive"
		if cub.exp
			scaled_weights[sum(cub.num_sym_orbits[1:sym-1])+1:sum(cub.num_sym_orbits[1:sym])] .+= inverse_cartesian_weight(cub.exp, scalers[sym], exp_trans_param = cub.exp_trans_param)
		else
			scaled_weights[sum(cub.num_sym_orbits[1:sym-1])+1:sum(cub.num_sym_orbits[1:sym])] .*= scalers[sym]
		end
	end
	
	return scaled_weights
end

"""
### CubatureManipulation.remove_orbit!
removes the `sym_orbit`th orbit from the S`sym` symmetry group of `cub` and returns the orbit's weight 

**Input**
* `cub`: a symmetric cubature 
* `sym`: orbit symmetry group 
* `sym_orbit`: orbit's (local) index within its symmetry group

**Output**
* `weight`: removed orbit's weight

"""
function remove_orbit!(cub::SymmetricCubature{T}, sym::Int, sym_orbit::Int) where {T}
	@assert (1 < cub.num_orbits) "cannot remove an orbit from a single orbit cubature"
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	@assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "invalid symmetry orbit"

	# getting orbit's info 
	orbit = brief_orbit_info(cub, sym, sym_orbit)
	first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)

	# removing orbit weight 
	weight = cub.orbit_weights[orbit]
	cub.orbit_weights = vcat(cub.orbit_weights[1:orbit-1], cub.orbit_weights[orbit+1:end])

	# removing orbit parameter(s)
	cub.params = vcat(cub.params[1:first_param_idx-1], cub.params[last_param_idx+1:end])

	# updating number of orbits info 
	cub.num_orbits -= 1
	cub.num_sym_orbits[sym] -= 1

	# updating number of nodes
	cub.num_nodes -= last_node_idx - first_node_idx + 1

	# updating number of parameters 
	cub.num_params -= last_param_idx - first_param_idx + 1

	return weight
end

"""
### CubatureManipulation.make_rand_orbit
returns an orbit for the `sym` symmetry group with randomly chosen parameters and a very small positive weight 

**Input**
* `cub`: symmetric cubature
* `sym`: symmetry group of orbit 

**Output**
* `params`: an array of orbit parameters 
* `weight`: orbit's weight

"""
function make_rand_orbit(cub::Square{T}, sym::Int) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	
	# initializing the weight
	weight = machine_precision(T)
	
	# randomly generating the parameters 
	params = zeros(T, NUM_SYM_PARAMS_SQR[sym])
	for i in eachindex(params)
		params[i] = (1.0 - 10machine_precision(T)) * rand(T) + 5machine_precision(T)
	end

	return params, weight
end

function make_rand_orbit(cub::Cube{T}, sym::Int) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	
	# initializing the weight
	weight = machine_precision(T)

	# randomly generating the parameters 
	params = zeros(T, NUM_SYM_PARAMS_CUBE[sym])
	for i in eachindex(params)
		params[i] = (1.0 - 10machine_precision(T)) * rand(T) + 5machine_precision(T)
	end

	return params, weight
end

function make_rand_orbit(cub::Pyramid{T}, sym::Int) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	
	# initializing the weight
	weight = machine_precision(T)

	# randomly generating the parameters 
	params = zeros(T, NUM_SYM_PARAMS_PYR[sym])
	for i in eachindex(params)
		params[i] = (1.0 - 10machine_precision(T)) * rand(T) + 5machine_precision(T)
	end

	return params, weight
end

function make_rand_orbit(cub::Prism{T}, sym::Int) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	
	# initializing the weight
	weight = machine_precision(T)
	
	# randomly generating the parameters 
	params = zeros(T, NUM_SYM_PARAMS_PRI[sym])
	for i in eachindex(params)
		params[i] = (1.0 - 10machine_precision(T)) * rand(T) + 5machine_precision(T)
	end

	return params, weight
end

"""
### CubatureManipulation.add_orbit!
adds an orbit in the S`sym` symmetry groups of `cub` with parameters `params` and weight `weight`

**Input**
* `cub`: a symmetric cubature 
* `sym`: the symmetry group where to add the orbit 
* `params`: orbit's parameters 
* `weight`: orbit weight

"""
function add_orbit!(cub::Square{T}, sym::Int, params::Array{T, 1}, weight::T) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	@assert (length(params) == NUM_SYM_PARAMS_SQR[sym]) "invalid number of parameters"

	# updating number of orbits info
	cub.num_orbits += 1
	cub.num_sym_orbits[sym] += 1

	# updating number of parameters 
	cub.num_params += NUM_SYM_PARAMS_SQR[sym]

	# updating number of nodes 
	cub.num_nodes += NUM_SYM_ORBIT_NODES_SQR[sym]

	# getting orbit info 
	orbit = brief_orbit_info(cub, sym, cub.num_sym_orbits[sym])
	first_param_idx, _, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])

	# adding weight 
	cub.orbit_weights = vcat(cub.orbit_weights[1:orbit-1], [weight], cub.orbit_weights[orbit:end])

	# adding parameter
	cub.params = vcat(cub.params[1:first_param_idx-1], params, cub.params[first_param_idx:end])

end

function add_orbit!(cub::Cube{T}, sym::Int, params::Array{T, 1}, weight::T) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	@assert (length(params) == NUM_SYM_PARAMS_CUBE[sym]) "invalid number of parameters"

	# updating number of orbits info
	cub.num_orbits += 1
	cub.num_sym_orbits[sym] += 1

	# updating number of parameters 
	cub.num_params += NUM_SYM_PARAMS_CUBE[sym]

	# updating number of nodes 
	cub.num_nodes += NUM_SYM_ORBIT_NODES_CUBE[sym]

	# getting orbit info 
	orbit = brief_orbit_info(cub, sym, cub.num_sym_orbits[sym])
	first_param_idx, _, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])

	# adding weight 
	cub.orbit_weights = vcat(cub.orbit_weights[1:orbit-1], [weight], cub.orbit_weights[orbit:end])

	# adding parameter
	cub.params = vcat(cub.params[1:first_param_idx-1], params, cub.params[first_param_idx:end])

end

function add_orbit!(cub::Pyramid{T}, sym::Int, params::Array{T, 1}, weight::T) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	@assert (length(params) == NUM_SYM_PARAMS_PYR[sym]) "invalid number of parameters"

	# updating number of orbits info
	cub.num_orbits += 1
	cub.num_sym_orbits[sym] += 1

	# updating number of parameters 
	cub.num_params += NUM_SYM_PARAMS_PYR[sym]

	# updating number of nodes 
	cub.num_nodes += NUM_SYM_ORBIT_NODES_PYR[sym]

	# getting orbit info 
	orbit = brief_orbit_info(cub, sym, cub.num_sym_orbits[sym])
	first_param_idx, _, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])

	# adding weight 
	cub.orbit_weights = vcat(cub.orbit_weights[1:orbit-1], [weight], cub.orbit_weights[orbit:end])

	# adding parameter
	cub.params = vcat(cub.params[1:first_param_idx-1], params, cub.params[first_param_idx:end])

end

function add_orbit!(cub::Prism{T}, sym::Int, params::Array{T, 1}, weight::T) where {T}
	@assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
	@assert (length(params) == NUM_SYM_PARAMS_PRI[sym]) "invalid number of parameters"

	# updating number of orbits info
	cub.num_orbits += 1
	cub.num_sym_orbits[sym] += 1

	# updating number of parameters 
	cub.num_params += NUM_SYM_PARAMS_PRI[sym]

	# updating number of nodes 
	cub.num_nodes += NUM_SYM_ORBIT_NODES_PRI[sym]

	# getting orbit info 
	orbit = brief_orbit_info(cub, sym, cub.num_sym_orbits[sym])
	first_param_idx, _, _, _ = orbit_info(cub, sym, cub.num_sym_orbits[sym])

	# adding weight 
	cub.orbit_weights = vcat(cub.orbit_weights[1:orbit-1], [weight], cub.orbit_weights[orbit:end])

	# adding parameter
	cub.params = vcat(cub.params[1:first_param_idx-1], params, cub.params[first_param_idx:end])

end

end