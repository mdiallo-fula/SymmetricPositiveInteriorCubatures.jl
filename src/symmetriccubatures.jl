module SymmetricCubatures

export SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights, calc_jacobian, 
       set_parameters!, set_weights!, orbit_info, brief_orbit_info, DEFAULT_EXP_TRANS_PARAM, machine_precision
using Base.Threads

########## Cubature Structures

"""
### SymmetricCubatures.SymmetricCubature{T}

a parametric abstract type that defines cubatures for symmetric nodal distributions.  It is parameterized 
on `T` in order to allow for future implementations of arbitrary precision types.

"""
abstract type SymmetricCubature{T<:Number} end

# default steepness parameter in the exponential to cartesian parameter transformation
const DEFAULT_EXP_TRANS_PARAM = 0.01

##### Square

# number of symmetry groups
const NUM_SYM_SQR::Int = 4
# number of nodes associated with an orbit in each symmetry group
const NUM_SYM_ORBIT_NODES_SQR::Vector{Int} = [1, 4, 4, 8] # [S1, S2, S3, S4] orbit nodes
# number of parameters associated with an orbit in each symmetry group
const NUM_SYM_PARAMS_SQR::Vector{Int} = [0, 1, 1, 2] # [S1, S2, S3, S4] parameters

""" 
### SymmetricCubatures.Square{T}

This structure is used to define symmetric cubatures on the square: {(x,y): -1<=x,y<=1}.

**Fields**
* `num_orbits`: total number of orbits
* `num_sym_orbits`: number of orbits per symmetry group
* `num_nodes`: total number of nodes
* `num_params`: number of parameters to specify cubature nodes
* `params`: parameters specifying cubature nodes
* `orbit_weights`: orbit weights
* `exp`: indicates whether exponential parameterization is used instead of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation

""" 
mutable struct Square{T} <: SymmetricCubature{T}
	num_orbits::Int 
    num_sym_orbits::Array{Int,1}
	num_nodes::Int
    num_params::Int
	params::Array{T, 1}
	orbit_weights::Array{T, 1}
    exp::Bool
    exp_trans_param::T

	function Square{T}(; num_sym_orbits::Array{Int,1}=zeros(Int, NUM_SYM_SQR), exp::Bool=false, exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T}
		@assert (length(num_sym_orbits) == NUM_SYM_SQR) "num_sym_orbits must have $NUM_SYM_SQR entries"
        for sym = 1:NUM_SYM_SQR
            @assert (0 <= num_sym_orbits[sym]) "each entry of num_sym_orbits must be non-negative"
        end
        @assert (num_sym_orbits[1] <= 1) "first entry of num_sym_orbits must be at most 1"
        @assert (0 < exp_trans_param) "exponential parameter must be strictly positive"

        # initializing the orbit weights of the square
        num_orbits = sum(num_sym_orbits)
        orbit_weights = zeros(T, num_orbits)
        # initializing the parameters of the square
        num_params = sum(NUM_SYM_PARAMS_SQR .* num_sym_orbits)
        params = zeros(T, num_params)
        # computing the number of nodes
        num_nodes = sum(NUM_SYM_ORBIT_NODES_SQR .* num_sym_orbits)

        # creating the structure
        new{T}(num_orbits, num_sym_orbits, num_nodes, num_params, params, orbit_weights, exp, exp_trans_param)
	end
end

##### Cube

# number of symmetry groups
const NUM_SYM_CUBE::Int = 7
# number of nodes associated with an orbit in each symmetry group
const NUM_SYM_ORBIT_NODES_CUBE::Vector{Int} = [1, 6, 8, 12, 24, 24, 48] # [S1, S2, ..., S7] orbit nodes
# number of parameters associated with an orbit in each symmetry group
const NUM_SYM_PARAMS_CUBE::Vector{Int} = [0, 1, 1, 1, 2, 2, 3] # [S1, S2, ..., S7] parameters

""" 
### SymmetricCubatures.Cube{T}

This structure is used to define symmetric cubatures on the cube: {(x,y,z): -1<=x,y,z<=1}.

**Fields**
* `num_orbits`: total number of orbits
* `num_sym_orbits`: number of orbits per symmetry group
* `num_nodes`: total number of nodes
* `num_params`: number of parameters to specify cubature nodes
* `params`: parameters specifying cubature nodes
* `orbit_weights`: orbit weights
* `exp`: indicates whether exponential parameterization is used instead of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation

""" 
mutable struct Cube{T} <: SymmetricCubature{T}
	num_orbits::Int 
    num_sym_orbits::Array{Int,1}
	num_nodes::Int
    num_params::Int
	params::Array{T, 1}
	orbit_weights::Array{T, 1}
    exp::Bool
    exp_trans_param::T

	function Cube{T}(; num_sym_orbits::Array{Int,1}=zeros(Int, NUM_SYM_CUBE), exp::Bool=false, exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T}
		@assert (length(num_sym_orbits) == NUM_SYM_CUBE) "num_sym_orbits must have $NUM_SYM_CUBE entries"
        for sym = 1:NUM_SYM_CUBE
            @assert (0 <= num_sym_orbits[sym]) "each entry of num_sym_orbits must be non-negative"
        end
        @assert (num_sym_orbits[1] <= 1) "first entry of num_sym_orbits must be at most 1"
        @assert (0 < exp_trans_param) "exponential parameter must be strictly positive"

        # initializing the orbit weights of the square
        num_orbits = sum(num_sym_orbits)
        orbit_weights = zeros(T, num_orbits)
        # initializing the parameters of the square
        num_params = sum(NUM_SYM_PARAMS_CUBE .* num_sym_orbits)
        params = zeros(T, num_params)
        # computing the number of nodes
        num_nodes = sum(NUM_SYM_ORBIT_NODES_CUBE .* num_sym_orbits)

        # creating the structure
        new{T}(num_orbits, num_sym_orbits, num_nodes, num_params, params, orbit_weights, exp, exp_trans_param)
	end
end

##### Pyramid

# number of symmetry groups
const NUM_SYM_PYR::Int = 4
# number of nodes associated with an orbit in each symmetry group
const NUM_SYM_ORBIT_NODES_PYR::Vector{Int} = [1, 4, 4, 8] # [S1, S2, ..., S4] orbit nodes
# number of parameters associated with an orbit in each symmetry group
const NUM_SYM_PARAMS_PYR::Vector{Int} = [1, 2, 2, 3] # [S1, S2, ..., S4] parameters

""" 
### SymmetricCubatures.Pyramid{T}

This structure is used to define symmetric cubatures on the pyramid: {(x,y,z): -1<=z<=1 & |x|,|y|<=(1-z)/2}.

**Fields**
* `num_orbits`: total number of orbits
* `num_sym_orbits`: number of orbits per symmetry group
* `num_nodes`: total number of nodes
* `num_params`: number of parameters to specify cubature nodes
* `params`: parameters specifying cubature nodes
* `orbit_weights`: orbit weights
* `exp`: indicates whether exponential parameterization is used instead of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation

""" 
mutable struct Pyramid{T} <: SymmetricCubature{T}
	num_orbits::Int 
    num_sym_orbits::Array{Int,1}
	num_nodes::Int
    num_params::Int
	params::Array{T, 1}
	orbit_weights::Array{T, 1}
    exp::Bool
    exp_trans_param::T

	function Pyramid{T}(; num_sym_orbits::Array{Int,1}=zeros(Int, NUM_SYM_PYR), exp::Bool=false, exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T}
		@assert (length(num_sym_orbits) == NUM_SYM_PYR) "num_sym_orbits must have $NUM_SYM_PYR entries"
        for sym = 1:NUM_SYM_PYR
            @assert (0 <= num_sym_orbits[sym]) "each entry of num_sym_orbits must be non-negative"
        end
        @assert (0 < exp_trans_param) "exponential parameter must be strictly positive"

        # initializing the orbit weights of the square
        num_orbits = sum(num_sym_orbits)
        orbit_weights = zeros(T, num_orbits)
        # initializing the parameters of the square
        num_params = sum(NUM_SYM_PARAMS_PYR .* num_sym_orbits)
        params = zeros(T, num_params)
        # computing the number of nodes
        num_nodes = sum(NUM_SYM_ORBIT_NODES_PYR .* num_sym_orbits)

        # creating the structure
        new{T}(num_orbits, num_sym_orbits, num_nodes, num_params, params, orbit_weights, exp, exp_trans_param)
	end
end

##### Prism

# number of symmetry groups
const NUM_SYM_PRI::Int = 6
# number of nodes associated with an orbit in each symmetry group
const NUM_SYM_ORBIT_NODES_PRI::Vector{Int} = [1, 2, 3, 6, 6, 12] # [S1, S2, ..., S6] orbit nodes
# number of parameters associated with an orbit in each symmetry group
const NUM_SYM_PARAMS_PRI::Vector{Int} = [0, 1, 1, 2, 2, 3] # [S1, S2, ..., S8] parameters

""" 
### SymmetricCubatures.Prism{T}

This structure is used to define symmetric cubatures on the prism: {(x,y,z): -1<=y,z<=1 & y<=-x<=1}.

**Fields**
* `num_orbits`: total number of orbits
* `num_sym_orbits`: number of orbits per symmetry group
* `num_nodes`: total number of nodes
* `num_params`: number of parameters to specify cubature nodes
* `params`: parameters specifying cubature nodes
* `orbit_weights`: orbit weights
* `exp`: indicates whether exponential parameterization is used instead of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation

""" 
mutable struct Prism{T} <: SymmetricCubature{T}
	num_orbits::Int 
    num_sym_orbits::Array{Int,1}
	num_nodes::Int
    num_params::Int
	params::Array{T, 1}
	orbit_weights::Array{T, 1}
    exp::Bool
    exp_trans_param::T

	function Prism{T}(; num_sym_orbits::Array{Int,1}=zeros(Int, NUM_SYM_PRI), exp::Bool=false, exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T}
		@assert (length(num_sym_orbits) == NUM_SYM_PRI) "num_sym_orbits must have $NUM_SYM_PRI entries"
        for sym = 1:NUM_SYM_PRI
            @assert (0 <= num_sym_orbits[sym]) "each entry of num_sym_orbits must be non-negative"
        end
        @assert (num_sym_orbits[1] <= 1) "first entry of num_sym_orbits must be at most 1"
        @assert (0 < exp_trans_param) "exponential parameter must be strictly positive"

        # initializing the orbit weights of the square
        num_orbits = sum(num_sym_orbits)
        orbit_weights = zeros(T, num_orbits)
        # initializing the parameters of the square
        num_params = sum(NUM_SYM_PARAMS_PRI .* num_sym_orbits)
        params = zeros(T, num_params)
        # computing the number of nodes
        num_nodes = sum(NUM_SYM_ORBIT_NODES_PRI .* num_sym_orbits)

        # creating the structure
        new{T}(num_orbits, num_sym_orbits, num_nodes, num_params, params, orbit_weights, exp, exp_trans_param)
	end
end

########## Nodes Calculations 

"""
### SymmetricCubatures.set_parameters!{T}
sets the parameters of a symmetric cubature to `params`

**Input**
* `cub`: a symmetric cubature 
* `params`: an array of parameters 

"""
function set_parameters!(cub::SymmetricCubature{T}, params::Array{T, 1}) where {T}
    @assert (length(params) == cub.num_params) "length of argument parameters must match number of cubature parameters"

	cub.params = vec(params)
end

##### Parameterization Transformations

"""
### SymmetricCubatures.machine_precision{T}
returns the machine precision of the parameter type

**Input**
* `type`: number type

**Output**
* machine precision of the type `T`

**Assumptions**
* `T` is a floating number type

"""
function machine_precision(type::Type{T}) where {T<:Number}
    return eps(typeof(real(zero(type))))
end

"""
### SymmetricCubatures.cartesian_param{T}
returns the cartesian parameter (between 0 and 1) cooresponding to the input `param` based on the parameterization

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation
* `param`: a position parameter of a cubature 

**Output**
`cart_param`: the cartesian parameter

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` argument

"""
function cartesian_param(exp::Bool, param::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"
    cart_param::T = 0.0

    # the input parameter is exponential
    if exp 
        # exponential parameter is mapped to [machine_precision, 1-machine_precision]
        cart_param = ((1 - 2*machine_precision(T)) / (1 + ℯ^(-exp_trans_param * param))) + machine_precision(T)
    # the input parameter is cartesian
    else
        @assert (0.0 < param < 1.0) "cartesian parameters ($param) of nodes must be strictly between 0 and 1"
        cart_param = param
    end
    
    return cart_param
end

"""
### SymmetricCubatures.inverse_cartesian_param{T}
this function is the inverse of cartesian_param

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation
* `param`: a position parameter of a cubature 

**Output**
* `inv_param`: the inverse parameter of `param`

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` argument

"""
function inverse_cartesian_param(exp::Bool, param::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"
    inverse_param::T = 0.0
    
    # the inverse parameter is exponential 
    if exp
        # exponential parameter is mapped to [machine_precision, 1-machine_precision]
        inverse_param = log((param - machine_precision(T)) / (1 - param - machine_precision(T))) / exp_trans_param
    # the inverse parameter is cartesian
    else
        @assert (0.0 < param < 1.0) "cartesian parameters ($param) of nodes must be strictly between 0 and 1"
        inverse_param = param
    end
    
    return inverse_param
end

"""
### SymmetricCubatures.diff_cartesian_param{T}
returns the derivative of the cartesian_param function with respect to its param argument evaluated at `param`

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian parameter transformation
* `param`: a position parameter of a cubature 

**Output**
* `diff_param`: derivative of cartesian_param evaluated at `param`

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` 
argument; they have the same value by default

"""
function diff_cartesian_param(exp::Bool, param::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"
    diff_param::T = 0.0
    
    # cartesian_param goes from exponential to cartesian 
    if exp
        # exponential parameter is mapped to [machine_precision, 1-machine_precision]
        diff_param = exp_trans_param * (1 - 2*machine_precision(T)) * (ℯ^(-exp_trans_param * param)) / ((1 + ℯ^(-exp_trans_param * param))^2)
    # cartesian_param goes from cartesian to cartesian: identity
    else
        @assert (0.0 < param < 1.0) "cartesian parameters ($param) of nodes must be strictly between 0 and 1"
        diff_param = 1.0
    end

    return diff_param
end

##### Paramters to Nodes Transformations

"""
### SymmetricCubatures.brief_orbit_info{T}
returns the global index of an orbit given its symmetry group and local index, and vice versa 

**Input**
* `cub`: a symmetric cubature 
* `orbit` / `sym`, `sym_orbit`: global orbit index / symmetry group and local orbit index

**Output**
* `sym`, `sym_orbit` / `orbit`: symmetry group and local orbit index / global orbit index

"""
function brief_orbit_info(cub::SymmetricCubature{T}, orbit::Int) where {T}
    @assert (1 <= orbit <= sum(cub.num_sym_orbits)) "orbit index is out of range"
    
    for sym in eachindex(cub.num_sym_orbits)
        if orbit <= sum(cub.num_sym_orbits[1:sym])
            sym_orbit::Int = orbit - sum(cub.num_sym_orbits[1:sym-1])
            return sym, sym_orbit
        end
    end
end

function brief_orbit_info(cub::SymmetricCubature{T}, sym::Int, sym_orbit::Int) where {T}
    @assert (1 <= sym <= length(cub.num_sym_orbits))
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "local orbit index is out of range"
    
    orbit::Int = sum(cub.num_sym_orbits[1:sym-1]) + sym_orbit
    return orbit
end

"""
### SymmetricCubatures.orbit_info{T}
returns parameter and node index information of an orbit

**Input**
* `cub`: a symmetric cubature
* `sym`, `sym_orbit` : orbit's symmetry group and local index

**Output**
* `first_param_idx`, `last_param_idx`: index of first and last parameter associated with orbit
* `first_node_idx`, `last_node_idx`: index of first and last node associated with orbit

"""
function orbit_info(cub::SymmetricCubature{T}, sym::Int, sym_orbit::Int) where {T}
    @assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "local orbit index is out of range"

    ## initializing cubature info to the square's
    # number of nodes associated with an orbit in each symmetry group
    num_sym_orbit_nodes::Vector{Int} = NUM_SYM_ORBIT_NODES_SQR 
    # number of parameters associated with an orbit in each symmetry group
    num_sym_params::Vector{Int} = NUM_SYM_PARAMS_SQR 

    ## updating cubature info to the appropriate type's
    if typeof(cub) == Pyramid{T}
        num_sym_orbit_nodes = NUM_SYM_ORBIT_NODES_PYR
        num_sym_params = NUM_SYM_PARAMS_PYR
    elseif typeof(cub) == Prism{T}
        num_sym_orbit_nodes = NUM_SYM_ORBIT_NODES_PRI
        num_sym_params = NUM_SYM_PARAMS_PRI
    elseif typeof(cub) == Cube{T}
        num_sym_orbit_nodes = NUM_SYM_ORBIT_NODES_CUBE
        num_sym_params = NUM_SYM_PARAMS_CUBE
    else
        @assert (typeof(cub) == Square{T}) "the cubature is not one of the supported types"
    end
    
    ## getting orbit's parameter and node info 
    # first and last parameter indices 
    last_param_idx = sum(num_sym_params[1:sym-1] .* cub.num_sym_orbits[1:sym-1]) + (num_sym_params[sym] * sym_orbit)
    first_param_idx = last_param_idx - num_sym_params[sym] + 1
    # first and last node index 
    last_node_idx = sum(num_sym_orbit_nodes[1:sym-1] .* cub.num_sym_orbits[1:sym-1]) + (num_sym_orbit_nodes[sym] * sym_orbit)
    first_node_idx = last_node_idx - num_sym_orbit_nodes[sym] + 1

    return first_param_idx, last_param_idx, first_node_idx, last_node_idx
end

"""
### SymmetricCubatures.calc_nodes{T}
returns the coordinates of a symmetric cubature's nodes assuming orbits are ordered from S1 to SN where N is the
number of symmetry group of the cubature's domain

**Input**
* `cub`: a symmetric cubature 

**Output**
* `nodes`: coordinates of cubature's nodes

**Assumptions**
TODO: finish specifying the assumptions and add them to other funtions as needed
* orbits are ordered from S1 to SN, where N is the number of symmetry groups of the cubature's domain
* parameters are associated with coordinates of nodes within domain's building block
* Square domain: building block = {(x,y): 0 <= x <= y <= 1}
    * ...
* Pyramid: building block = ...
    * ...
* Cube: ...
    * ... 
* Prism: ...
    * ...

"""
function calc_nodes(cub::Square{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing nodes
    nodes = zeros(T, (2, cub.num_nodes))

    ## updating nodes 
    # S1: no action required
    # S2 
    sym = 2 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[0, -α, 0, α]
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 1) # y coordinates
    end
    # S3 
    sym = 3 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[α, -α, -α, α]
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 1) # y coordinates
    end
    # S4 
    sym = 4 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[α*β, -α*β, -β, -β, -α*β, α*β, β, β]
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 2) # y coordinates
    end

    return nodes
end

function calc_nodes(cub::Cube{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing nodes 
    nodes = zeros(T, (3, cub.num_nodes))

    ## updating nodes 
    # S1: no action required
    # S2
    sym = 2
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes 
        x_coords = T[α, -α, 0, 0, 0, 0]
        for n = 1:3 # n = 1,2,3 -> x,y,z 
            nodes[n, first_node_idx:last_node_idx] .= circshift(x_coords, 2*(n-1))
        end
    end
    # S3
    sym = 3
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes 
        nodes[1, first_node_idx:last_node_idx] .= T[α, α, α, α, -α, -α, -α, -α] # x coordinates
        y_coords = T[α, -α, -α, α, α, -α, -α, α]
        nodes[2, first_node_idx:last_node_idx] .= y_coords # y coordinates
        nodes[3, first_node_idx:last_node_idx] .= circshift(y_coords, 1) # z coordinates
    end
    # S4
    sym = 4
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes 
        x_coords = T[0, 0, 0, 0, α, -α, -α, α, α, α, -α, -α]
        for n = 1:3 # n = 1,2,3 -> x,y,z 
            nodes[n, first_node_idx:last_node_idx] .= circshift(x_coords, 4*(n-1))
        end
    end
    # S5
    sym = 5
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[0, 0, 0, 0, 0, 0, 0, 0, α*β, -α*β, -β, -β, -α*β, α*β, β, β, β, β, α*β, -α*β, -β, -β, -α*β, α*β]
        for n = 1:3 # n = 1,2,3 -> x,y,z 
            nodes[n, first_node_idx:last_node_idx] .= circshift(x_coords, 8*(n-1))
        end
    end
    # S6
    sym = 6
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[β, β, β, β, -β, -β, -β, -β, α, -α, -α, α, α, -α, -α, α, α, α, -α, -α, α, α, -α, -α]
        for n = 1:3 # n = 1,2,3 -> x,y,z 
            nodes[n, first_node_idx:last_node_idx] .= circshift(x_coords, 8*(n-1))
        end
    end
    # S7
    sym = 7
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[1, 1, 1, 1, 1, 1, 1, 1, α*β, -α*β, -β, -β, -α*β, α*β, β, β, β, β, α*β, -α*β, -β, -β, -α*β, α*β] .* γ
        for i = 1:2 # i = 1, 2 -> first 24 nodes, last 24 nodes
            i == 2 ? x_coords[1:8] *= -1 : nothing
            for n = 1:3 # n = 1,2,3 -> x,y,z 
                nodes[n, first_node_idx+24*(i-1):last_node_idx+24*(i-2)] .= circshift(x_coords, 8*(n-1))
            end
        end
    end

    return nodes 
end

function calc_nodes(cub::Pyramid{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing nodes 
    nodes = zeros(T, (3, cub.num_nodes))

    ## updating nodes 
    # S1
    sym = 1
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        γ = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        nodes[3, first_node_idx:last_node_idx] .= 2γ - 1 # z cooridnates
    end
    # S2 
    sym = 2 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[0, -α, 0, α] .* (1 - γ)
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 1) # y coordinates
        nodes[3, first_node_idx:last_node_idx] .= 2γ - 1 # z cooridnates
    end
    # S3 
    sym = 3 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[α, -α, -α, α] .* (1 - γ)
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 1) # y coordinates
        nodes[3, first_node_idx:last_node_idx] .= 2γ - 1 # z cooridnates
    end
    # S4 
    sym = 4 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
        x_coords = T[α*β, -α*β, -β, -β, -α*β, α*β, β, β] .* (1 - γ)
        nodes[1, first_node_idx:last_node_idx] .= x_coords # x coordinates
        nodes[2, first_node_idx:last_node_idx] .= circshift(x_coords, 2) # y coordinates
        nodes[3, first_node_idx:last_node_idx] .= 2γ - 1 # z cooridnates
    end

    return nodes
end

function calc_nodes(cub::Prism{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing nodes 
    nodes = zeros(T, (3, cub.num_nodes))

    ## updating nodes 
    # transformation from barycentric to cartesian coordinates 
    bary2cart = T[-1 1 -1; -1 -1 1]
    # S1
	sym = 1
	if cub.num_sym_orbits[sym] == 1
		nodes[1:2,1] .= -1/3
	end
    # S2
    sym = 2
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        γ = cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating orbit nodes
		nodes[1:2, first_node_idx:last_node_idx] .= -1/3 # x,y coordinate
        nodes[3, first_node_idx] = γ # z coordinate
        nodes[3, last_node_idx] = -γ # z coordinate
    end
    # S3 & S4
    @threads for orbit = sum(cub.num_sym_orbits[1:2])+1:sum(cub.num_sym_orbits[1:4])
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        α = params[1]
        bary_coords = T[ α/2   α/2  (1-α); 
                         α/2  (1-α)  α/2; 
                        (1-α)  α/2   α/2]
        # updating orbit nodes
        nodes[1:2, first_node_idx:first_node_idx+2] .= bary2cart * bary_coords # x, y coordinates
        if sym == 4 
            nodes[1:2, last_node_idx-2:last_node_idx] .= bary2cart * bary_coords # x, y coordinates
            γ = params[end]
            nodes[3, first_node_idx:last_node_idx] .= T[γ, γ, γ, -γ, -γ, -γ] # z coordinates
        end
    end
    # S5 & S6
    @threads for orbit = sum(cub.num_sym_orbits[1:4])+1:sum(cub.num_sym_orbits)
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        α, β = params[1:2]
        bary_coords = T[    α/3             β/2             β/2             α/3        (1-(α/3)-(β/2)) (1-(α/3)-(β/2)); 
                            β/2             α/3        (1-(α/3)-(β/2)) (1-(α/3)-(β/2))      α/3             β/2; 
                       (1-(α/3)-(β/2)) (1-(α/3)-(β/2))      α/3             β/2             β/2             α/3]
        # updating orbit nodes
        nodes[1:2, first_node_idx:first_node_idx+5] .= bary2cart * bary_coords # x, y coordinates
        if sym == 6 
            nodes[1:2, last_node_idx-5:last_node_idx] .= bary2cart * bary_coords # x, y coordinates
            γ = params[end]
            nodes[3, first_node_idx:last_node_idx] .= T[γ, γ, γ, γ, γ, γ, -γ, -γ, -γ, -γ, -γ, -γ] # z coordinates
        end
    end

    return nodes
end

"""
### SymmetricCubatures.calc_jacobian_nodes{T}
returns the jacobian of calc_nodes (parameters -> nodes) transformation

**Input**
* `cub`: a symmetric cubature

**Output**
* `jacobian`: jacobian of calc_nodes (parameters -> nodes) transformation

"""
function calc_jacobian_nodes(cub::Square{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing jacobian
    jacobian = zeros(T, (2cub.num_nodes, cub.num_params))

    ## updating jacobian 
    # S1: no action required 
    # S2 
    sym = 2
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting derivative of parameter conversion to cartesian
        dα = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # x coordinate jacobian 
        jac_x = T[0; -dα; 0; dα]
        x_rows = first_node_idx:last_node_idx
        jacobian[x_rows, first_param_idx:last_param_idx] .= jac_x
        # y coordinate jacobian 
        jacobian[x_rows .+ cub.num_nodes, first_param_idx:last_param_idx] .= circshift(jac_x, 1)
    end
    # S3 
    sym = 3
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting derivative of parameter conversion to cartesian
        dα = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # x coordinate jacobian 
        jac_x = T[dα; -dα; -dα; dα]
        x_rows = first_node_idx:last_node_idx
        jacobian[x_rows, first_param_idx:last_param_idx] .= jac_x
        # y coordinate jacobian 
        jacobian[x_rows .+ cub.num_nodes, first_param_idx:last_param_idx] .= circshift(jac_x, 1)
    end
    # S4
    sym = 4
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameters and derivatives of parameter conversion to cartesian
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dβ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # x coordinate jacobian 
        jac_x = T[dα*β α*dβ; -dα*β -α*dβ; 0 -dβ; 0 -dβ; -dα*β -α*dβ; dα*β α*dβ; 0 dβ; 0 dβ]
        x_rows = first_node_idx:last_node_idx
        jacobian[x_rows, first_param_idx:last_param_idx] .= jac_x
        # y coordinate jacobian 
        jacobian[x_rows .+ cub.num_nodes, first_param_idx:last_param_idx] .= circshift(jac_x, 2)
    end

    return jacobian
end

function calc_jacobian_nodes(cub::Cube{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing jacobian
    jacobian = zeros(T, (3cub.num_nodes, cub.num_params))

    ## updating the jacobian 
    # S1: no action required
    # S2 
    sym = 2 
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        dα = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        dxdα = T[dα, -dα, 0, 0, 0, 0]
        for n = 1:3
            # n = 1,2,3 -> x,y,z 
            rows = cub.num_nodes*(n-1)+first_node_idx:cub.num_nodes*(n-1)+last_node_idx
            jacobian[rows, first_param_idx:last_param_idx] .= circshift(dxdα, 2*(n-1))
        end
    end
    # S3 
    sym = 3
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        dα = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        jacobian[first_node_idx:last_node_idx, first_param_idx:last_param_idx] .= T[dα, dα, dα, dα, -dα, -dα, -dα, -dα] # x coordinates
        dydα = T[dα, -dα, -dα, dα, dα, -dα, -dα, dα]
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, first_param_idx:last_param_idx] .= dydα # y coordinates
        jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, first_param_idx:last_param_idx] .= circshift(dydα, 1) # z coordinates
    end
    # S4
    sym = 4
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        dα = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        dxdα = T[0, 0, 0, 0, dα, -dα, -dα, dα, dα, dα, -dα, -dα]
        for n = 1:3
            # n = 1,2,3 -> x,y,z 
            rows = cub.num_nodes*(n-1)+first_node_idx:cub.num_nodes*(n-1)+last_node_idx
            jacobian[rows, first_param_idx:last_param_idx] .= circshift(dxdα, 4*(n-1))
        end
    end
    # S5 
    sym = 5
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dβ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        dxdα = T[0, 0, 0, 0, 0, 0, 0, 0, dα*β, -dα*β, 0, 0, -dα*β, dα*β, 0, 0, 0, 0, dα*β, -dα*β, 0, 0, -dα*β, dα*β]
        dxdβ = T[0, 0, 0, 0, 0, 0, 0, 0, α*dβ, -α*dβ, -dβ, -dβ, -α*β, α*β, dβ, dβ, dβ, dβ, α*dβ, -α*dβ, -dβ, -dβ, -α*dβ, α*dβ]
        for n = 1:3
            # n = 1,2,3 -> x,y,z 
            rows = cub.num_nodes*(n-1)+first_node_idx:cub.num_nodes*(n-1)+last_node_idx
            jacobian[rows, first_param_idx] .= circshift(dxdα, 8*(n-1)) # first parameter
            jacobian[rows, last_param_idx] .= circshift(dxdβ, 8*(n-1)) # second parameter
        end
    end
    # S6 
    sym = 6
   @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dβ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        dxdα = T[0, 0, 0, 0, 0, 0, 0, 0, dα, -dα, -dα, dα, dα, -dα, -dα, dα, dα, dα, -dα, -dα, dα, dα, -dα, -dα]
        dxdβ = T[1, 1, 1, 1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] .* dβ
        for n = 1:3
            # n = 1,2,3 -> x,y,z 
            rows = cub.num_nodes*(n-1)+first_node_idx:cub.num_nodes*(n-1)+last_node_idx
            jacobian[rows, first_param_idx] .= circshift(dxdα, 8*(n-1)) # first parameter
            jacobian[rows, last_param_idx] .= circshift(dxdβ, 8*(n-1)) # second parameter
        end
    end
    # S7 
    sym = 7
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dβ, dγ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes 
        dxdα = T[0, 0, 0, 0, 0, 0, 0, 0, dα*β, -dα*β, 0, 0, -dα*β, dα*β, 0, 0, 0, 0, dα*β, -dα*β, 0, 0, -dα*β, dα*β] * γ
        dxdβ = T[0, 0, 0, 0, 0, 0, 0, 0, α*dβ, -α*dβ, -dβ, -dβ, -α*dβ, α*dβ, dβ, dβ, dβ, dβ, α*dβ, -α*dβ, -dβ, -dβ, -α*dβ, α*dβ] * γ
        dxdγ = T[1, 1, 1, 1, 1, 1, 1, 1, α*β, -α*β, -β, -β, -α*β, α*β, β, β, β, β, α*β, -α*β, -β, -β, -α*β, α*β] .* dγ
        for i = 1:2 # i = 1, 2 -> first 24 nodes, last 24 nodes
            i == 2 ? dxdγ[1:8] *= -1 : nothing
            for n = 1:3 # n = 1,2,3 -> x,y,z 
                rows = cub.num_nodes*(n-1)+first_node_idx+24*(i-1):cub.num_nodes*(n-1)+last_node_idx+24*(i-2)
                jacobian[rows, first_param_idx] .= circshift(dxdα, 8*(n-1)) # first parameter
                jacobian[rows, first_param_idx+1] .= circshift(dxdβ, 8*(n-1)) # second parameter
                jacobian[rows, last_param_idx] .= circshift(dxdγ, 8*(n-1)) # third parameter
            end
        end
    end

    return jacobian
end

function calc_jacobian_nodes(cub::Pyramid{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing jacobian
    jacobian = zeros(T, (3cub.num_nodes, cub.num_params))

    ## updating jacobian
    # S1
    sym = 1
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        dγ = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes
        jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] .= 2dγ # z coordinates / last param
    end
    # S2
    sym = 2
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dγ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes
        dxdα = T[0, -dα, 0, dα] .* (1 - γ)
        dxdγ = T[0, -α, 0, α] .* (-dγ)
        # x cooridnate
        jacobian[first_node_idx:last_node_idx, first_param_idx] .= dxdα # first param
        jacobian[first_node_idx:last_node_idx, last_param_idx] .= dxdγ  # last param
        # y coordinates
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, first_param_idx] .= circshif(dxdα, 1) # first param
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, last_param_idx] .= circshift(dxdγ, 1)  # last param
        # z coordinates
        jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] .= 2dγ # last param
    end
    # S3
    sym = 3
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dγ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes
        dxdα = T[dα, -dα, -dα, dα] .* (1 - γ)
        dxdγ = T[α, -α, -α, α] .* (-dγ)
        # x cooridnate
        jacobian[first_node_idx:last_node_idx, first_param_idx] .= dxdα # first param
        jacobian[first_node_idx:last_node_idx, last_param_idx] .= dxdγ  # last param
        # y coordinates
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, first_param_idx] .= circshif(dxdα, 1) # first param
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, last_param_idx] .= circshift(dxdγ, 1)  # last param
        # z coordinates
        jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] .= 2dγ # last param
    end
    # S4
    sym = 4
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian parameter
        α, β, γ = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα, dβ, dγ = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian for orbit nodes
        dxdα = T[dα*β, -dα*β, 0, 0, -dα*β, dα*β, 0, 0] .* (1 - γ)
        dxdβ = T[α*dβ, -α*dβ, -dβ, -dβ, -α*dβ, α*dβ, dβ, dβ] .* (1 - γ)
        dxdγ = T[α*β, -α*β, -β, -β, -α*β, α*β, β, β] .* (-dγ)
        # x cooridnate
        jacobian[first_node_idx:last_node_idx, first_param_idx] .= dxdα # first param
        jacobian[first_node_idx:last_node_idx, first_param_idx+1] .= dxdβ  # second param
        jacobian[first_node_idx:last_node_idx, last_param_idx] .= dxdγ  # last param
        # y coordinates
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, first_param_idx] .= circshif(dxdα, 2) # first param
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, first_param_idx+1] .= circshif(dxdβ, 2)  # second param
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+last_node_idx, last_param_idx] .= circshift(dxdγ, 2)  # last param
        # z coordinates
        jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] .= 2dγ # last param
    end

    return jacobian
end

function calc_jacobian_nodes(cub::Prism{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing jacobian
    jacobian = zeros(T, (3cub.num_nodes, cub.num_params))

    ## updating the jacobian
    # transformation from barycentric to cartesian coordinates 
    bary2cart = T[-1 1 -1; -1 -1 1]
    # S1: no action required
    # S2 
    sym = 2
    @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
        # getting orbit's parameter and node index info
        first_param_idx, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        dγ = diff_cartesian_param(cub.exp, cub.params[first_param_idx]; exp_trans_param=cub.exp_trans_param)
        # updating jacobian of orbit nodes
        jacobian[2cub.num_nodes+first_node_idx, first_param_idx] = dγ # z coordinate
        jacobian[2cub.num_nodes+first_node_idx+1, first_param_idx] = -dγ # z coordinate
    end
    # S3 & S4 
    @threads for orbit = sum(cub.num_sym_orbits[1:2])+1:sum(cub.num_sym_orbits[1:4])
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        diff_params = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        dα = diff_params[1]
        diff_bary_coords = T[dα/2 dα/2  dα; 
                             dα/2  dα  dα/2; 
                              dα  dα/2 dα/2]
        diff_cart_coords = bary2cart * diff_bary_coords
        # updating jacobian of orbit nodes
        jacobian[first_node_idx:first_node_idx+2, first_param_idx] .= diff_cart_coords[1, :] # x coordinates
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+first_node_idx+2, first_param_idx] .= diff_cart_coords[2, :] # y coordinates
        if sym == 4 
            jacobian[last_node_idx-2:last_node_idx, first_param_idx] .= diff_cart_coords[1, :] # x coordinates
            jacobian[cub.num_nodes+last_node_idx-2:cub.num_nodes+last_node_idx, first_param_idx] .= diff_cart_coords[2, :] # y coordinates
            dγ = diff_params[end]
            jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] = T[dγ, dγ, dγ, -dγ, -dγ, -dγ] # z coordinates
        end
    end
    # S5 & S6 
    @threads for orbit = sum(cub.num_sym_orbits[1:4])+1:sum(cub.num_sym_orbits)
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        # getting orbit's parameter and node index info
        first_param_idx, last_param_idx, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # getting cartesian/barycentric parameters
        params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        diff_params = diff_cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
        # α, β = params[1:2]
        dα, dβ = diff_params[1:2]
        diff_bary_coords_dα = T[ dα/3    0     0   dα/3 -dα/3 -dα/3; 
                                   0   dα/3 -dα/3 -dα/3  dα/3    0;
                                -dα/3 -dα/3  dα/3    0     0   dα/3]
        diff_bary_coords_dβ = T[    0   dβ/2  dβ/2    0  -dβ/2 -dβ/2; 
                                  dβ/2    0  -dβ/2 -dβ/2    0   dβ/2; 
                                 -dβ/2 -dβ/2    0   dβ/2  dβ/2    0]
        diff_cart_coords_dα = bary2cart * diff_bary_coords_dα
        diff_cart_coords_dβ = bary2cart * diff_bary_coords_dβ
        # updating jacobian of orbit nodes
        # x coordinates
        jacobian[first_node_idx:first_node_idx+5, first_param_idx] .= diff_cart_coords_dα[1, :] # parameter α
        jacobian[first_node_idx:first_node_idx+5, first_param_idx+1] .= diff_cart_coords_dβ[1, :] # parameter β
        # y coordinates
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+first_node_idx+5, first_param_idx] .= diff_cart_coords_dα[2, :] # parameter α
        jacobian[cub.num_nodes+first_node_idx:cub.num_nodes+first_node_idx+5, first_param_idx+1] .= diff_cart_coords_dβ[2, :] # parameter β
        if sym == 6 
            # x coordinates
            jacobian[last_node_idx-5:last_node_idx, first_param_idx] .= diff_cart_coords_dα[1, :] # parameter α
            jacobian[last_node_idx-5:last_node_idx, first_param_idx+1] .= diff_cart_coords_dβ[1, :] # parameter β
            # y coordinates
            jacobian[cub.num_nodes+last_node_idx-5:cub.num_nodes+last_node_idx, first_param_idx] .= diff_cart_coords_dα[2, :] # parameter α
            jacobian[cub.num_nodes+last_node_idx-5:cub.num_nodes+last_node_idx, first_param_idx+1] .= diff_cart_coords_dβ[2, :] # parameter β
            # z coordinates
            dγ = diff_params[end]
            jacobian[2cub.num_nodes+first_node_idx:2cub.num_nodes+last_node_idx, last_param_idx] .= T[dγ, dγ, dγ, dγ, dγ, dγ, -dγ, -dγ, -dγ, -dγ, -dγ, -dγ] 
        end
    end

    return jacobian 
end

########## Weights Calculations 

"""
### SymmetricCubatures.set_weights!{T}
sets the orbit weights of a symmetric cubature to `weights`

**Input**
* `cub`: a symmetric cubature 
* `weights`: an array of weights 

"""
function set_weights!(cub::SymmetricCubature{T}, weights::Array{T, 1}) where {T}
    @assert (length(weights) == cub.num_orbits) "number of argument weights must match number of cubature weights"

    cub.orbit_weights = vec(weights)
end

##### Parameterization Transformations

"""
### SymmetricCubatures.cartesian_weight{T}
returns the cartesian version of the `weight` argument based on the parameterization

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian weight transformation
* `weight`: an orbit weight of a cubature 

**Output**
* `cart_weight`: the cartesian version of `weight`

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` argument

"""
function cartesian_weight(exp::Bool, weight::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"

    cart_weight::T = 0

    # exponential parameterization is used in cubature
    if exp 
        # exponential parameter is mapped onto [machine_precision, infinity)
        cart_weight = ℯ^(exp_trans_param * weight)
    # cartesian parameterization is used in cubature
    else
        @assert (0.0 <= weight) "cartesian weight must be non negative"

        cart_weight = weight
    end

    return cart_weight
end

"""
### SymmetricCubatures.inverse_cartesian_weight{T}
returns the inverse of the cartesian_weight function

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian weight transformation
* `weight`: an orbit weight of a cubature 

**Output**
* `inverse_weight`: the inverse of `weight` throught the cartesian_weight function

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` argument

"""
function inverse_cartesian_weight(exp::Bool, weight::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"

    inverse_weight::T = 0

    # exponential parameterization is used in cubature
    if exp 
        # exponential parameter is mapped onto [machine_precision, infinity)
        inverse_weight = log(weight) / exp_trans_param
    # cartesian parameterization is used in cubature
    else
        @assert (0.0 <= weight) "cartesian weight must be non negative"

        inverse_weight = weight
    end

    return inverse_weight
end

"""
### SymmetricCubatures.diff_cartesian_weight{T}
returns the derivative of cartesian_weight with respect to its weight argument evaluated at `weight`

**Input**
* `exp`: indicates whether the parameterization used is exponential of cartesian 
* `exp_trans_param`: quantifies the steepness of the exponential to cartesian weight transformation
* `weight`: an orbit weight of a cubature 

**Output**
* `diff_weight`: derivative of cartesian_weight evaluated at `weight`

**Assumptions**
* the cubature being manipulated and the functions cartesian_param, inverse_cartesian_param, diff_cartesian_param, 
cartesian_weight, inverse_cartesian_weight, and diff_cartesian_weight must have the same value for their `exp_trans_param` argument

"""
function diff_cartesian_weight(exp::Bool, weight::T; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 < exp_trans_param) "exponential transformation's parameter must be strictly positive"

    diff_weight::T = 0

    # exponential parameterization is used in cubature
    if exp 
        diff_weight = exp_trans_param * ℯ^(exp_trans_param * weight)
    # cartesian parameterization is used in cubature: cartesian_weight is an identity transformation
    else
        @assert (0.0 <= weight) "cartesian weight must be non negative"

        diff_weight = 1.0
    end

    return diff_weight
end

##### Paramters to Weights Transformations

"""
### SymmetricCubatures.calc_weights{T}
returns the weights of a symmetric cubature's nodes assuming orbits are ordered from S1 to SN where N is the
number of symmetry group of the cubature's domain

**Input**
* `cub`: a symmetric cubature 

**Output**
* `weights`: node weights of the cubature

"""
function calc_weights(cub::SymmetricCubature{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing weights
    weights = zeros(T, cub.num_nodes)

    ## updating weights 
    @threads for orbit = 1:sum(cub.num_sym_orbits)
        # orbit info
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        _, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # updating orbit weights
        weights[first_node_idx:last_node_idx] .= cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    end

    return weights
end

"""
### SymmetricCubatures.calc_jacobian_weights{T}
returns the jacobian of the calc_weights (orbit weights -> node weights) transformation

**Input**
* `cub`: a symmetric cubature 

**Output**
* `jacobian`: jacobian of calc_weights transformation

"""
function calc_jacobian_weights(cub::SymmetricCubature{T}) where {T}
    @assert (0 < cub.exp_trans_param) "exponential parameter must be strictly positive"

    ## initializing jacobian
    jacobian = zeros(T, (cub.num_nodes, cub.num_orbits))

    ## updating jacobian 
    @threads for orbit = 1:sum(cub.num_sym_orbits)
        # orbit info
        sym, sym_orbit = brief_orbit_info(cub, orbit)
        _, _, first_node_idx, last_node_idx = orbit_info(cub, sym, sym_orbit)
        # updating orbit jacobian
        jacobian[first_node_idx:last_node_idx, orbit] .= diff_cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    end

    return jacobian
end

########## Jacobian 

"""
### SymmetricCubatures.calc_jacobian{T}
returns the jacobian of the calc_nodes (parameters -> coordinates) and calc_weights (orbit weights -> node weights) 
transformations

**Input**
* `cub`: a symmetric cubature 

**Output**
* `jacobian`: an array of the form [calc_jacobian_nodes O; O and calc_jacobian_weights]

"""
function calc_jacobian(cub::SymmetricCubature{T}) where {T}
    # dimension of domain
    typeof(cub) == Square{T} ? dim = 2 : dim = 3

    # initializing the jacobian 
    jacobian = zeros(T, ((dim+1)*cub.num_nodes, cub.num_params+cub.num_orbits))
    # placing the jacobian of the calc_nodes transformation
    jacobian[1:dim*cub.num_nodes, 1:cub.num_params] .= calc_jacobian_nodes(cub)
    # placing the jacobian of the calc_nodes transformation
    jacobian[dim*cub.num_nodes+1:end, cub.num_params+1:end] .= calc_jacobian_weights(cub)
    
    return jacobian
end

end