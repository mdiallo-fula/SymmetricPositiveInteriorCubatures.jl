module InitialGuesses

export tensor_cubature_sqr, tensor_cubature_cube, tensor_cubature_pyr, tensor_cubature_pri, add_tet_orbits_v2!,
	   add_tri_orbits_v2!, geometric_cubature_pyr, tensor_cubature_tri

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, DEFAULT_EXP_TRANS_PARAM,
                            inverse_cartesian_weight, inverse_cartesian_param, machine_precision, orbit_info,
							brief_orbit_info, NUM_SYM_CUBE, NUM_SYM_PYR, NUM_SYM_PRI, calc_weights
using ..CubatureFiling: get_cubature_sqr, get_cubature_tri, get_cubature_tet, get_cubature_filename, get_decimals
using ..CubatureManipulation: add_orbit!

import GaussQuadrature: legendre
import FastGaussQuadrature: gausslegendre
import SummationByParts

# TODO: replace gausslegendre by lengendre for type flexibility

######## Square

"""
### InitialGuesses.tensor_cubature_sqr
returns a cubature on the square made up of a tensor product of gauss quadratures 

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of the cubature
* `exp`: indicates whether the cubature should use exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian parameter transformation

**Output**
* `cub`: positive interior symmetric cubature on the square 

"""
function tensor_cubature_sqr(type::Type{T}, degree::Int, exp::Bool; exp_trans_param::T = DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"

    # number of gauss quadrature orbits on (0, 1)
    num_gauss_params = Int(ceil((degree - 1) / 4))
    # guass quadrature
    gauss_params, gauss_weights = legendre(type, 2num_gauss_params + 1)
	# gauss_params, gauss_weights = gausslegendre(2num_gauss_params + 1)

    # initializing the cubature on the square 
    num_sym_orbits::Vector{Int} = [1, num_gauss_params, num_gauss_params, (num_gauss_params^2 - num_gauss_params) ÷ 2]
    cub = Square{type}(; num_sym_orbits = num_sym_orbits, exp = exp, exp_trans_param = exp_trans_param)

    # updating the parameters and orbit weights 
    # S1 
    cub.orbit_weights[1] = inverse_cartesian_weight(exp, gauss_weights[num_gauss_params+1]^2; exp_trans_param = exp_trans_param)
    # S2 
    for i = 1:num_gauss_params
        # parameters 
        cart_param = gauss_params[num_gauss_params+i+1]
        cub.params[i] = inverse_cartesian_param(exp, cart_param; exp_trans_param = exp_trans_param)
        # weights
        cart_weight = gauss_weights[num_gauss_params+1] * gauss_weights[num_gauss_params+i+1]
        cub.orbit_weights[i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
    end
    # S3 
    for i = 1:num_gauss_params
        # parameters 
        cart_param = gauss_params[num_gauss_params+i+1]
        cub.params[num_gauss_params+i] = inverse_cartesian_param(exp, cart_param; exp_trans_param = exp_trans_param)
        # weights
        cart_weight = gauss_weights[num_gauss_params+i+1]^2
        cub.orbit_weights[num_gauss_params+i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
    end
    # S4 
    for i = 1:num_gauss_params-1
        for j = i+1:num_gauss_params
            sym_orbit = (((j - 1) * (j - 2)) ÷ 2) + i
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, 4, sym_orbit)
            # parameters 
            cart_params = type[gauss_params[num_gauss_params+i+1]/gauss_params[num_gauss_params+j+1], gauss_params[num_gauss_params+j+1]]
            cub.params[first_param_idx:last_param_idx] .=  inverse_cartesian_param.(exp, cart_params; exp_trans_param = exp_trans_param)
            # weight 
            cart_weight = gauss_weights[num_gauss_params+i+1] * gauss_weights[num_gauss_params+j+1]
            cub.orbit_weights[sum(cub.num_sym_orbits[1:3])+sym_orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
        end
    end

    return cub
end

######## Cube

"""
### InitialGuesses.tensor_cubature_cube
returns a cubature on the cube made up of a tensor product of gauss quadratures 

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of the cubature
* `exp`: indicates whether the cubature should use exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian parameter transformation

**Output**
* `cub`: positive interior symmetric cubature on the cube 

"""
function tensor_cubature_cube(type::Type{T}, degree::Int, exp::Bool; exp_trans_param::T = DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"
    
    # number of gauss quadrature orbits on (0, 1)
    num_gauss_params = Int(ceil((degree - 1) / 4))
    # guass quadrature
    gauss_params, gauss_weights = legendre(type, 2num_gauss_params + 1)
	# gauss_params, gauss_weights = gausslegendre(2num_gauss_params + 1)

    # initializing the cubature on the square 
    num_sym_orbits::Vector{Int} = zeros(Int, NUM_SYM_CUBE)
	num_sym_orbits[1] = 1
	num_sym_orbits[2:4] .= num_gauss_params 
	num_sym_orbits[5] = (num_gauss_params^2 - num_gauss_params) ÷ 2
	num_sym_orbits[6] = num_gauss_params^2 - num_gauss_params
	num_sym_orbits[7] = ((((num_gauss_params-1)*(num_gauss_params-2))÷2) + (((2num_gauss_params-3)*(num_gauss_params-1)*(num_gauss_params-2))÷6))÷2
    cub = Cube{type}(; num_sym_orbits = num_sym_orbits, exp = exp, exp_trans_param = exp_trans_param)

    # updating the parameters and orbit weights 
    # S1
    cub.orbit_weights[1] = inverse_cartesian_weight(exp, gauss_weights[num_gauss_params+1]^3; exp_trans_param = exp_trans_param)
    # S2
    for i = 1:num_gauss_params
        # parameters 
        cart_param = gauss_params[num_gauss_params+i+1]
        cub.params[i] = inverse_cartesian_param(exp, cart_param; exp_trans_param = exp_trans_param)
        # weights
        cart_weight = gauss_weights[num_gauss_params+1]^2 * gauss_weights[num_gauss_params+i+1]
        cub.orbit_weights[i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
    end
    # S3
    for i = 1:num_gauss_params
        # parameters 
        cart_param = gauss_params[num_gauss_params+i+1]
        cub.params[num_gauss_params+i] = inverse_cartesian_param(exp, cart_param; exp_trans_param = exp_trans_param)
        # weights
        cart_weight = gauss_weights[num_gauss_params+i+1]^3
        cub.orbit_weights[num_gauss_params+i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
    end
    # S4
    for i = 1:num_gauss_params
        # parameters 
        cart_param = gauss_params[num_gauss_params+i+1]
        cub.params[2num_gauss_params+i] = inverse_cartesian_param(exp, cart_param; exp_trans_param = exp_trans_param)
        # weights
        cart_weight = gauss_weights[num_gauss_params+1] * gauss_weights[num_gauss_params+i+1]^2
        cub.orbit_weights[2num_gauss_params+i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
    end
    # S5 
    for i = 1:num_gauss_params-1
        for j = i+1:num_gauss_params
            sym_orbit = (((j - 1) * (j - 2)) ÷ 2) + i
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, 5, sym_orbit)
            # parameters 
            cart_params = type[gauss_params[num_gauss_params+i+1]/gauss_params[num_gauss_params+j+1], gauss_params[num_gauss_params+j+1]]
            cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param = exp_trans_param)
            # weight 
            cart_weight = gauss_weights[num_gauss_params+1] * gauss_weights[num_gauss_params+i+1] * gauss_weights[num_gauss_params+j+1]
            cub.orbit_weights[sum(cub.num_sym_orbits[1:4])+sym_orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
        end
    end
    # S6 
    for i = 1:num_gauss_params-1
        for j = i+1:num_gauss_params
			## orbit 1
            sym_orbit = 2((((j - 1) * (j - 2)) ÷ 2) + i) - 1
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, 6, sym_orbit)
            # parameters 
            cart_params = type[gauss_params[num_gauss_params+i+1], gauss_params[num_gauss_params+j+1]]
            cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param = exp_trans_param)
            # weight 
            cart_weight = gauss_weights[num_gauss_params+i+1]^2 * gauss_weights[num_gauss_params+j+1]
            cub.orbit_weights[sum(cub.num_sym_orbits[1:5])+sym_orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
			## orbit 2
			sym_orbit += 1
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, 6, sym_orbit)
            # parameters 
            cart_params = type[gauss_params[num_gauss_params+j+1], gauss_params[num_gauss_params+i+1]]
            cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param = exp_trans_param)
            # weight 
            cart_weight = gauss_weights[num_gauss_params+j+1]^2 * gauss_weights[num_gauss_params+i+1]
            cub.orbit_weights[sum(cub.num_sym_orbits[1:5])+sym_orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
        end
    end
    # S7 
    for i = 1:num_gauss_params-2
        for j = i+1:num_gauss_params-1
            for k = j+1:num_gauss_params
                sym_orbit = ((num_gauss_params*(num_gauss_params-1)*(i-1) - (2num_gauss_params-1)*((i*(i-1))÷2) + ((i*(i-1)*(2i-1)) ÷ 6)) ÷ 2)
				sym_orbit += (j-i-1)*num_gauss_params - ((j*(j-1))÷2) + ((i*(i+1))÷2) + k - j
				# @show sym_orbit
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, 7, sym_orbit)
                # parameters 
                cart_params = type[gauss_params[num_gauss_params+i+1]/gauss_params[num_gauss_params+j+1], 
								gauss_params[num_gauss_params+j+1]/gauss_params[num_gauss_params+k+1], gauss_params[num_gauss_params+k+1]]
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param = exp_trans_param)
                # weight 
                cart_weight = gauss_weights[num_gauss_params+i+1] * gauss_weights[num_gauss_params+j+1] * gauss_weights[num_gauss_params+k+1]
                cub.orbit_weights[sum(cub.num_sym_orbits[1:6])+sym_orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
            end
        end
    end

    return cub
end

######## Pyramid

"""
### tetrahedra_map
maps a node on the standard tetrahedra to a node on the tetrahedra with vertices (0,0,1), (0,0,-1),
(1,1,-1), and (-1,1,-1)

**Input**
* `coords`: node coordinates on standard tetrahedra 

**Output**
* `mapped_coords`: node coordinates tetrahedra with vertices (0,0,1), (0,0,-1), (1,1,-1), and (-1,1,-1)

"""
function tetrahedra_map(coords::Vector{T}) where {T<:Number}
	@assert (length(coords) == 3) "coordinates must be 3D"
	for i in eachindex(coords)
		@assert (-1 <= coords[i]) "input coordinates must be in standard tetrahedra"
	end
	@assert (sum(coords) <= -1) "input coordinates must be in standard tetrahedra"

	# translation
    mapped_coords = coords + T[1, 1, 0]
    # rotation and scaling 
    mapped_coords = (1/2) * [1 -1 0; 1 1 0; 0 0 2] * mapped_coords

	return mapped_coords
end

"""
### triangle_map
maps a node on the standard triangle to a node on the tetrahedra with vertices (-1,-1), (1,-1), and
(0,1)

**Input**
* `coords`: node coordinates on standard triangle 

**Output**
* `mapped_coords`: node coordinates triangle with vertices (-1,-1), (1,-1), and (0,1)

"""
function triangle_map(coords::Vector{T}) where {T<:Number}
	@assert (length(coords) == 2) "coordinates must be 2D"
	for i in eachindex(coords)
		@assert (-1 <= coords[i]) "input coordinates must be in standard tetrahedra"
	end
	@assert (sum(coords) <= 0) "input coordinates must be in standard tetrahedra"

	# translating the centroid to the y-axis
	mapped_coords = coords + T[1 + (coords[2] - 1)/2, 0]

	return mapped_coords
end

"""
### add_tri_orbits!
adds a triangle cubature of degree `degree` to `cub`, a cubature on the pryramid

**Input**
* `cub`: a symmetric cubature on the pyramid
* `degree`: degree of symmetric cubature on the triangle
* `tri_folder_path`: folder containing symmetric cubatures on the triangle

"""
function add_tri_orbits!(cub::Pyramid{T}, degree::Int, tri_folder_path::String) where {T}
	@assert (0 < degree) "triangle cubature degree must be positive"

	# finding the filename of the tetrahedra cubature of the right degree 
	filename_pattern = r"^tri_q" * "$degree" * r"_n[0-9]+_ext\.dat$"
	filename = ""
	for file in readdir(tri_folder_path)
		if occursin(filename_pattern, file)
			filename = file 
			break
		end
	end
	@assert (filename != "") "triangle cubature of degree $degree not found"
	file_path = joinpath(tri_folder_path, filename)

	# adding tetrahedra cubature nodes to the pyramid 
	open(file_path, "r") do file 
		for (i, line) in enumerate(eachline(file))
			# skipping to coordinates and weights lines
			i < 5 ? continue : nothing
			# getting node coordinates and weight
			coords_weight = get_decimals(T, line)
			# mapping coordinates
			mapped_coords = triangle_map(coords_weight[1:2])
			# the node goes to the S1 symmetry group go the pyramid
			if abs(mapped_coords[1]) < machine_precision(T)
				z = (mapped_coords[2] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, coords_weight[end]; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 1, params, weight*sqrt(2))
			# the node goes to the pyramid's S3 symmetry group
			elseif 0 < mapped_coords[1]
				y = mapped_coords[1] / ((1 - mapped_coords[2]) / 2)
				z = (mapped_coords[2] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, coords_weight[end]; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 3, params, weight*sqrt(2))
			end
		end
	end
end

"""
### add_tri_orbits_v2!
adds the triangular cubature `tri_cub` to the pyramid cubature `cub`

**Input**
* `cub`: symmetric cubature on the pyramid
* `tri_cub`: symmetric cubature on the triangle
* `diag_tri`: indicates whether to place the triangle on the diagonals of the pyramid

"""
function add_tri_orbits_v2!(cub::Pyramid{T}, tri_cub::SummationByParts.TriSymCub{T}; diag_tri::Bool = true) where {T}

	# getting the nodes and weights of the triangular cubature
	tri_nodes = SummationByParts.SymCubatures.calcnodes(tri_cub, T[0 1; 1 -1; -1 -1])
	tri_weights = SummationByParts.SymCubatures.calcweights(tri_cub)

	# scaling the weights so that they sum to the area of the triangular region on the pyramid
	diag_tri ? tri_weights *= sqrt(2) : nothing

	# adding tetrahedra cubature nodes to the pyramid 
	for i in eachindex(tri_nodes[1,:])
		# getting node coordinates and weight
		tri_node = tri_nodes[:, i]
		tri_weight = tri_weights[i]
		# the node goes to the S1 symmetry group go the pyramid
		if abs(tri_node[1]) < machine_precision(T)
			z = (tri_node[2] + 1) / 2
			params = inverse_cartesian_param.(cub.exp, [z]; exp_trans_param = cub.exp_trans_param)
			weight = inverse_cartesian_weight(cub.exp, tri_weight; exp_trans_param = cub.exp_trans_param)
			add_orbit!(cub, 1, params, weight)
		# the node goes to the pyramid's S3 symmetry group
		elseif 0 < tri_node[1]
			diag_tri ? sym = 3 : sym = 2
			y = tri_node[1] / ((1 - tri_node[2]) / 2)
			z = (tri_node[2] + 1) / 2
			params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
			weight = inverse_cartesian_weight(cub.exp, tri_weight; exp_trans_param = cub.exp_trans_param)
			add_orbit!(cub, sym, params, weight)
		end
	end
end

"""
### add_tet_orbits!
adds a tetrahedra cubature of degree `degree` to `cub`, a cubature on the pryramid

**Input**
* `cub`: a symmetric cubature on the pyramid
* `degree`: degree of symmetric cubature on the tetrahedra
* `tet_folder_path`: folder containing symmetric cubatures on the tetrahedra

"""
function add_tet_orbits!(cub::Pyramid{T}, degree::Int, tet_folder_path::String) where {T}
	@assert (0 < degree) "tetrahedra cubature degree must be positive"

	# finding the filename of the tetrahedra cubature of the right degree 
	filename_pattern = r"^tet_q" * "$degree" * r"_n[0-9]+_ext\.dat$"
	filename = ""
	for file in readdir(tet_folder_path)
		if occursin(filename_pattern, file)
			filename = file 
			break
		end
	end
	@assert (filename != "") "tetrahedra cubature of degree $degree not found"
	file_path = joinpath(tet_folder_path, filename)

	# adding tetrahedra cubature nodes to the pyramid 
	open(file_path, "r") do file 
		for (i, line) in enumerate(eachline(file))
			# skipping to coordinates and weights lines
			i < 5 ? continue : nothing
			# getting node coordinates and weight
			coords_weight = get_decimals(T, line)
			# mapping coordinates
			mapped_coords = tetrahedra_map(coords_weight[1:3])
			# the node goes to the pyramid's S2 symmetry group
			if abs(mapped_coords[1]) < machine_precision(T)
				y = mapped_coords[2] / ((1 - mapped_coords[3]) / 2)
				z = (mapped_coords[3] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, coords_weight[end]; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 2, params, weight/2)
			# the node goes to the pyramid's S4 symmetry group
			elseif 0 < mapped_coords[1]
				x = mapped_coords[1] / mapped_coords[2]
				y = mapped_coords[2] / ((1 - mapped_coords[3]) / 2)
				z = (mapped_coords[3] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [x, y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, coords_weight[end]; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 4, params, weight/2)
			end
		end
	end
end

"""
### add_tet_orbits_v1!
adds the tetrahedra cubature `tet_cub` to a quarter of the pyramid cubature `cub`

**Input**
* `cub`: symmetric cubature on the pyramid
* `tet_cub`: symmetric cubature on the tetrahedra

"""
function add_tet_orbits_v1!(cub::Pyramid{T}, tet_cub::SummationByParts.TetSymCub{T}) where {T}
	# getting the nodes and weights of the tetrahedra cubature
	tet_nodes = SummationByParts.SymCubatures.calcnodes(tet_cub, T[0 0 1; 0 0 -1; 1 1 -1; -1 1 -1])
	tet_weights = SummationByParts.SymCubatures.calcweights(tet_cub)

	# adding tetrahedra cubature nodes to the pyramid 
	for i in eachindex(tet_nodes[1,:])
		# getting node coordinates and weight
		node = tet_nodes[:, i]
		weight = tet_weights[i]
		# the node goes to the pyramid's S2 symmetry group
		if abs(node[1]) < machine_precision(T)
			y = node[2] / ((1 - node[3]) / 2)
			z = (node[3] + 1) / 2
			params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
			weight = inverse_cartesian_weight(cub.exp, weight; exp_trans_param = cub.exp_trans_param)
			add_orbit!(cub, 2, params, weight)
		# the node goes to the pyramid's S4 symmetry group
		elseif 0 < node[1]
			x = node[1] / node[2]
			y = node[2] / ((1 - node[3]) / 2)
			z = (node[3] + 1) / 2
			params = inverse_cartesian_param.(cub.exp, [x, y, z]; exp_trans_param = cub.exp_trans_param)
			weight = inverse_cartesian_weight(cub.exp, weight; exp_trans_param = cub.exp_trans_param)
			add_orbit!(cub, 4, params, weight)
		end
	end
	
	# adjusting the weights so that they sum to the proper volume
	cub.orbit_weights /= 2
end

"""
### add_tet_orbits_v2!
adds the tetrahedra cubature `tet_cub` to a half of the pyramid cubature `cub`

**Input**
* `cub`: symmetric cubature on the pyramid
* `tet_cub`: symmetric cubature on the tetrahedra

"""
function add_tet_orbits_v2!(cub::Pyramid{T}, tet_cub::SummationByParts.TetSymCub{T}) where {T}
	# getting the nodes and weights of the tetrahedra cubature
	tet_nodes = SummationByParts.SymCubatures.calcnodes(tet_cub, T[0 0 1; 1 -1 -1; 1 1 -1; -1 1 -1])
	tet_weights = SummationByParts.SymCubatures.calcweights(tet_cub)

	# adding tetrahedra cubature nodes to the pyramid 
	for i in eachindex(tet_nodes[1,:])
		# getting node coordinates and weight
		node = tet_nodes[:, i]
		weight = tet_weights[i]

		if abs(node[1]) <= node[2]
			# @show node
			# the node goes to the pyramid's S2 symmetry group
			if abs(node[1]) < machine_precision(T)
				y = node[2] / ((1 - node[3]) / 2)
				z = (node[3] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, weight; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 2, params, weight)
			# the node goes to the pyramid's S3 symmetry group
			elseif abs(node[1]-node[2]) <= machine_precision(T)
				y = node[2] / ((1 - node[3]) / 2)
				z = (node[3] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, weight; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 3, params, weight)
			# the node goes to the pyramid's S4 symmetry group
			elseif 0 < node[1]
				# node[1] = abs(node[1])
				x = node[1] / node[2]
				y = node[2] / ((1 - node[3]) / 2)
				z = (node[3] + 1) / 2
				params = inverse_cartesian_param.(cub.exp, [x, y, z]; exp_trans_param = cub.exp_trans_param)
				weight = inverse_cartesian_weight(cub.exp, weight; exp_trans_param = cub.exp_trans_param)
				add_orbit!(cub, 4, params, weight)
			end
		end
	end
	
end

"""
### InitialGuesses.geometric_cubature_pyr
returns a symmetric cubature of degree `degree` on the pyramid that is constructed via cubatures on the same
degree on the tetrahedra and triangle from Dr Worku's results

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 
* `exp`: indicates whether the cubature should be parameterized exponentially
* `exp_trans_param`: exponenetial to cartesian transformation parameter 
* `tensor_tri`: indicates whether to use a tensor cubature on the triangle
* `diag_tri`: indicates whether to place the triangle on the diagonals of the pyramid

**Output**
* `cub`: a symmmetric cubature of degree `degree` on the pyramid

"""
function geometric_cubature_pyr(type::Type{T}, degree::Int, exp::Bool; exp_trans_param::T = DEFAULT_EXP_TRANS_PARAM,
								tensor_tri::Bool = true, diag_tri::Bool = true) where {T}
	@assert (0 < degree) "cubature degree must be positive"

	# initializing cubature 
	cub = Pyramid{type}(;exp = exp, exp_trans_param = exp_trans_param)

	# pyramid volume 
	volume::T = 8/3

	# adding tetrahedra cubature 
	# add_tet_orbits!(cub, degree, joinpath(@__DIR__, "..", "data", "building-blocks", "tet_worku", "expanded"))
	add_tet_orbits_v2!(cub, get_cubature_tet(T, degree, joinpath(@__DIR__, "..", "data", "building-blocks", "tet_worku", "compact")))

	# adjusting the weights so that they sum to 90% of the pyramid's volume 
	cub.orbit_weights *= 1.0*volume*sum(calc_weights(cub))

	# getting the cubature on the triangle
	tensor_tri ? tri_cub = tensor_cubature_tri(T, degree) :
				 tri_cub = get_cubature_tri(T, degree, joinpath(@__DIR__, "..", "data", "building-blocks", "tri_worku", "compact"))

	# adjusting the triangle's weights to 10% of the pyramid's volume
	# tri_cub.weights *= 0.0*volume*sum(SummationByParts.SymCubatures.calcweights(tri_cub))
	
	# adding the triangle 
	# add_tri_orbits_v2!(cub, tri_cub; diag_tri = diag_tri)

	return cub
end

"""
### InitialGuesses.tensor_cubature_pyr
returns a symmetric cubature of degree `degree` on the pyramid that is constructed via a tensor product of 
cubatures on the square and line segment

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 
* `exp`: indicates whether the cubature should be parameterized exponentially
* `exp_trans_param`: exponenetial to cartesian transformation parameter 
* `full_tensor`: indicates whether to use tensor product construction for the square cross sections of the pyramid

**Output**
* `cub`: a symmmetric cubature of degree `degree` on the pyramid

"""
function tensor_cubature_pyr(type::Type{T}, degree::Int, exp::Bool; exp_trans_param::T = DEFAULT_EXP_TRANS_PARAM, full_tensor::Bool = false) where {T<:Number}
	@assert (0 <= degree) "cubature degree must be non negative"

	# cubature on line segment 
	gauss_nodes, gauss_weights = legendre(type, Int(ceil((degree + 3) / 2)))
	for i in eachindex(gauss_nodes)
		gauss_nodes[i] = (gauss_nodes[i] + 1) / 2
	end

	# cubature on the square 
	sqr_cubature_folder_path = joinpath(@__DIR__, "..", "data", "building-blocks", "sqr", "compact")
    full_tensor ? cub_sqr = tensor_cubature_sqr(type, degree, false; exp_trans_param = exp_trans_param) :
                  cub_sqr = get_cubature_sqr(type, 2*(degree÷2)+1, sqr_cubature_folder_path, false; exp_trans_param = exp_trans_param)
	
	# initializing the cubature on the pyramid 
	num_sym_orbits = length(gauss_nodes) .* cub_sqr.num_sym_orbits
	cub = Pyramid{type}(; num_sym_orbits = num_sym_orbits, exp = exp, exp_trans_param = exp_trans_param)
	
	# updating the cubature 
	# S1 
	sym = 1
	for i in eachindex(gauss_nodes)
		for sym_orbit_sqr = 1:cub_sqr.num_sym_orbits[sym]
			# parameters 
			cub.params[i] = inverse_cartesian_param(exp, gauss_nodes[i]; exp_trans_param = exp_trans_param)
			# weight 
			cart_weight = gauss_weights[i] * cub_sqr.orbit_weights[sym_orbit_sqr] * (1 - gauss_nodes[i])^2
			cub.orbit_weights[i] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
		end
	end
	# S2-S4
	for sym = 2:NUM_SYM_PYR
		for i in eachindex(gauss_nodes)
			for sym_orbit_sqr = 1:cub_sqr.num_sym_orbits[sym]
				# pyramid cubature orbit info 
				orbit = brief_orbit_info(cub, sym, (i-1)*cub_sqr.num_sym_orbits[sym] + sym_orbit_sqr)
				first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, (i-1)*cub_sqr.num_sym_orbits[sym] + sym_orbit_sqr)
				# square cubature orbit info 
				orbit_sqr = brief_orbit_info(cub_sqr, sym, sym_orbit_sqr)
				first_param_idx_sqr, last_param_idx_sqr, _, _ = orbit_info(cub_sqr, sym, sym_orbit_sqr)
				# parameters 
				cart_params = vcat(cub_sqr.params[first_param_idx_sqr:last_param_idx_sqr], [gauss_nodes[i]])
				cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params, exp_trans_param = exp_trans_param)
				# weight 
				cart_weight = gauss_weights[i] * cub_sqr.orbit_weights[orbit_sqr] * (1 - gauss_nodes[i])^2
				cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param = exp_trans_param)
			end
		end
	end

	return cub
end


######## Prism

"""
### InitialGuesses.cart2bary
linearly maps nodes on {(x,y): -1 <= x <= y <= 0} to {(x,y): -1 <= x <= y <= -(x+1)/2} and 
returns the barycentric coordinates of map for triangle with vertices (-1,-1), (-1, 1), and (1, -1)

**Input**
* `cart_node`: node in cartesian coordinates

**Output**
* `bary_node`: node's barycentric coordinates

"""
function cart2bary(cart_node::Vector{T}) where {T<:Number}
	@assert (length(cart_node) == 2) "node should have two cartesian coordinates (x, y)"
	@assert (-1.0 <= cart_node[1] <= cart_node[2] <= 0.0) "coordinates must lie in {(x,y): -1 <= x <= y <= 0}" 

	# transformation from {(x,y): -1 <= x <= y <= 0} to {(x,y): -1 <= x <= y <= -(x+1)/2}
	cart_node_tri::Array{T} = (([2.0 0.0; -1.0 3.0] * cart_node) - [1.0, 1.0]) / 3

	# transformation from barycentric to cartesian coordinates
	bary2cart = T[-1 1 -1; -1 -1 1; 1 1 1]

	# calculating the barycentric coordinates
	bary_node = bary2cart\[cart_node_tri[1], cart_node_tri[2], 1.0]

	return bary_node
end

"""
### InitialGuesses.tensor_cubature_tri
returns a symmetric cubature of degree `degree` on the triangle that is constructed using 
orbits ∈ {(x,y): -1 <= x, y <= 0, x <= y} of a degree `degree` tensor cubature on the square

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 

**Output**
* `cub`: a symmmetric cubature of degree `degree` on the pyramid

"""
function tensor_cubature_tri(type::Type{T}, degree::Int) where {T<:Number}
	@assert (0 <= degree) "cubature degree must be non negative"

	# cubature on the square 
	cub_sqr = tensor_cubature_sqr(type, degree, false)

	# initializing the cubature on the triangle 
	cub_sqr.num_sym_orbits[1] == 0 ? centroid = false : centroid = true
	numS21 = sum(cub_sqr.num_sym_orbits[2:3])
	numS111 = cub_sqr.num_sym_orbits[4]
	cub = SummationByParts.TriSymCub{type}(;vertices=false, centroid=centroid, numS21=numS21, numS111=numS111)

	### updating the cubature on the triangle
	## S1 
	centroid ? cub.weights[end] = cub_sqr.orbit_weights[1] : nothing
	## S21
	# square's S2 orbits
	sym = 2
	for sym_orbit = 1:cub_sqr.num_sym_orbits[sym]
		# square's orbit info
		orbit = brief_orbit_info(cub_sqr, sym, sym_orbit)
		first_param_idx, _, _, _ = orbit_info(cub_sqr, sym, sym_orbit)
		# orbit's barycentric coordinates 
		bary_node = cart2bary([-cub_sqr.params[first_param_idx], 0.0])
		# setting orbit parameter on the triangle
		cub.params[sym_orbit] =2*bary_node[1]
		# setting orbit weight on the triangle 
		cub.weights[sym_orbit] = cub_sqr.orbit_weights[orbit]
	end
	# square's S3 orbits
	sym = 3
	for sym_orbit = 1:cub_sqr.num_sym_orbits[sym]
		# square's orbit info
		orbit = brief_orbit_info(cub_sqr, sym, sym_orbit)
		first_param_idx, _, _, _ = orbit_info(cub_sqr, sym, sym_orbit)
		# orbit's barycentric coordinates 
		bary_node = cart2bary([-cub_sqr.params[first_param_idx], -cub_sqr.params[first_param_idx]])
		# setting orbit parameter on the triangle
		cub.params[cub_sqr.num_sym_orbits[sym-1]+sym_orbit] = 2*bary_node[2]
		# setting orbit weight on the triangle 
		cub.weights[cub_sqr.num_sym_orbits[sym-1]+sym_orbit] = cub_sqr.orbit_weights[orbit]
	end
	## S111
	for sym_orbit = 1:numS111
		# square's orbit info
		orbit = brief_orbit_info(cub_sqr, 4, sym_orbit)
		first_param_idx, last_param_idx, _, _ = orbit_info(cub_sqr, 4, sym_orbit)
		# orbit's barycentric coordinates 
		bary_node = cart2bary([-cub_sqr.params[last_param_idx], -prod(cub_sqr.params[first_param_idx:last_param_idx])])
		# setting orbit parameter on the triangle
		cub.params[numS21+2sym_orbit-1:numS21+2sym_orbit] = 2*bary_node[1:2]
		# setting orbit weight on the triangle 
		cub.weights[numS21+sym_orbit] = cub_sqr.orbit_weights[orbit]
	end
	## making sure the sum of the weights equal the area of the triangle
    cub.weights *= 2.0 / sum(SummationByParts.SymCubatures.calcweights(cub))

	try
		mask_all = [i for i=1:cub.numweights+cub.numparams]
		SummationByParts.Cubature.solvecubaturelma!(cub, degree, mask_all; hist=true, verbose=false, nu=1e3, maxiter=200)
	catch e
		println("construction of tensor cubature on the triangle failed with error $e")
		nothing
	end

	return cub
end

"""
### InitialGuesses.tensor_cubature_pri 
returns a symmetric cubature of degree `degree` on the prism that is constructed via a tensor product of 
cubatures on the triangle and line segment

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 
* `exp`: indicates whether the cubature should be parameterized exponentially
* `exp_trans_param`: exponenetial to cartesian transformation parameter 
* `full_tensor`: indicates whether to use tensor product construction for the square cross sections of the

**Output**
* `cub`: a symmmetric cubature of degree `degree` on the prism

"""
function tensor_cubature_pri(type::Type{T}, degree::Int, exp::Bool; exp_trans_param::T = DEFAULT_EXP_TRANS_PARAM, full_tensor::Bool = false) where {T<:Number}
	@assert (0 <= degree) "cubature degree must be non negative"

    # guass quadrature
    num_gauss_params = Int(ceil((degree - 1) / 4))
    gauss_params, gauss_weights = legendre(type, 2num_gauss_params + 1)
    # gauss_params, gauss_weights = gausslegendre(2num_gauss_params + 1)

    # initializing cubature on the triangle
    cub_tri = SummationByParts.TriSymCub{type}()
    # updating cubature on the triangle
    if full_tensor
        # making a tensor product cubature on the triangle
        cub_tri = tensor_cubature_tri(T, degree)
    else
        # getting a cubature from Dr Worku's results (not high precision)
        folder_path = joinpath(@__DIR__, "..", "data", "building-blocks", "tri_worku", "compact") # path to folder containing cubature
        cub_tri = get_cubature_tri(type, degree, folder_path)
    end
	cub_tri.params /= 2 # converting parameters to the standard barycentric

	# initializing cubature on the prism 
	num_sym_orbits = zeros(Int, NUM_SYM_PRI)
	num_sym_orbits[1:2:end] .= [Int(cub_tri.centroid), cub_tri.numS21, cub_tri.numS111]
	num_sym_orbits[2:2:end] .= [Int(cub_tri.centroid), cub_tri.numS21, cub_tri.numS111] * num_gauss_params
	cub = Prism{type}(; num_sym_orbits=num_sym_orbits, exp=exp, exp_trans_param=exp_trans_param)

	# updating the cubature
	# S1 
	cub_tri.weights[end] == 0.0 ? cart_weight = machine_precision(type) : 
								  cart_weight = gauss_weights[num_gauss_params+1] * cub_tri.weights[end]
	cub_tri.centroid ? cub.orbit_weights[1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param) : 
					   nothing
	# S2 
	if cub_tri.centroid
		for i = 1:num_gauss_params
			# weight 
			cub_tri.weights[end] == 0.0 ? cart_weight = machine_precision(type) : 
										  cart_weight = gauss_weights[num_gauss_params+i+1] * cub_tri.weights[end]
			cub.orbit_weights[i+1] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param)
			# parameter 
			cub.params[i] = inverse_cartesian_param(exp, gauss_params[num_gauss_params+i+1]; exp_trans_param=exp_trans_param)
		end
	end
	# S3 
	sym = 3
	for i = 1:cub_tri.numS21 
		# orbit info
		orbit = brief_orbit_info(cub, sym, i)
		first_param_idx, _, _, _ = orbit_info(cub, sym, i)
		# weight 
		cart_weight = gauss_weights[num_gauss_params+1] * cub_tri.weights[i]
		cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param)
		# parameter
		cub.params[first_param_idx] = inverse_cartesian_param(exp, 2*cub_tri.params[i]; exp_trans_param=exp_trans_param)
	end
	# S4 
	sym = 4
	for i = 1:cub_tri.numS21 
		for j = 1:num_gauss_params
			# orbit info
			sym_orbit = (i-1)*num_gauss_params + j
			orbit = brief_orbit_info(cub, sym, sym_orbit)
			first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
			# weight 
			cart_weight = gauss_weights[num_gauss_params+j+1] * cub_tri.weights[i]
			cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param)
			# parameter
			cart_params = type[2*cub_tri.params[i], gauss_params[num_gauss_params+j+1]]
			cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param=exp_trans_param)
		end
	end
	# S5 
	sym = 5
	for i = 1:cub_tri.numS111 
		# orbit info
		orbit = brief_orbit_info(cub, sym, i)
		first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i)
		# weight 
		cart_weight = gauss_weights[num_gauss_params+1] * cub_tri.weights[cub_tri.numS21+i]
		cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param)
		# parameter
		α, β = cub_tri.params[cub_tri.numS21+2i-1:cub_tri.numS21+2i]
		α, β = sort(type[α, β, 1.0-α-β])[1:2]
		cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, [3α, 2β]; exp_trans_param=exp_trans_param)
	end
	# S6 
	sym = 6
	for i = 1:cub_tri.numS111 
		for j = 1:num_gauss_params
			# orbit info
			sym_orbit = (i-1)*num_gauss_params + j
			orbit = brief_orbit_info(cub, sym, sym_orbit)
			first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
			# weight 
			cart_weight = gauss_weights[num_gauss_params+j+1] * cub_tri.weights[cub_tri.numS21+i]
			cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, cart_weight; exp_trans_param=exp_trans_param)
			# parameter
			α, β = cub_tri.params[cub_tri.numS21+2i-1:cub_tri.numS21+2i]
			α, β = sort(type[α, β, 1.0-α-β])[1:2]
			cart_params = type[3α, 2β, gauss_params[num_gauss_params+j+1]]
			cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cart_params; exp_trans_param=exp_trans_param)
		end
	end

	return cub
end

end