module CubatureFiling

export compact_file, expanded_file, get_cubature_sqr, get_cubature_cube, get_cubature_pyr, get_cubature_pri,
    global_benchmark_file, local_benchmark_file, get_cubature_tri, get_cubature_tet, get_cubature_sqr_wv,
    get_cubature_cube_js, get_cubature_pri_js, get_cubature_pyr_js

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights,
    orbit_info, brief_orbit_info, inverse_cartesian_param, inverse_cartesian_weight,
    NUM_SYM_SQR, NUM_SYM_CUBE, NUM_SYM_PYR, NUM_SYM_PRI, DEFAULT_EXP_TRANS_PARAM,
    cartesian_param, cartesian_weight

using SummationByParts: TriSymCub, TetSymCub
using DelimitedFiles

######### Wrting Cubature Files

##### Writing Cubatures

"""
### CubatureFiling.compact_file_sqr
writes cubature's number of orbits per symmetry group, parameters, and weights; parameters and weights are converted
into non scaled cartesian/barycentric ones 

**Input**
* `cub`: symmetric cubature
* `degree`: cubatre's degree
* `folder_path`: path to folder where to write file 

"""
function compact_file(cub::Square{T}, degree::Int, folder_path::String) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"

    # cubatuer file name 
    file_name = "(degree,nodes)=($degree,$(cub.num_nodes)).txt"

    # scaled (to [0,1]) cartesian parameters and orbit_weights 
    params = cartesian_param.(cub.exp, cub.params; exp_trans_param=cub.exp_trans_param)
    orbit_weights = cartesian_weight.(cub.exp, cub.orbit_weights; exp_trans_param=cub.exp_trans_param)

    # writing the file 
    open(joinpath(folder_path, file_name), "w") do file
        # writing number of orbits per symmetry group 
        write(file, "$(cub.num_sym_orbits)\n")
        # writing parameters and weights 
        for orbit = 1:cub.num_orbits
            # orbit info 
            sym, sym_orbit = brief_orbit_info(cub, orbit)
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # unscaling cartesian parameters
            sym == 4 ? params[first_param_idx] *= params[last_param_idx] : nothing

            write(file, "$(params[first_param_idx:last_param_idx]) $(orbit_weights[orbit])\n")
        end
    end
end

function compact_file(cub::Cube{T}, degree::Int, folder_path::String) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"

    # cubatuer file name 
    file_name = "(degree,nodes)=($degree,$(cub.num_nodes)).txt"

    # scaled (to [0,1]) cartesian parameters and orbit_weights 
    params = cartesian_param.(cub.exp, cub.params; exp_trans_param=cub.exp_trans_param)
    orbit_weights = cartesian_weight.(cub.exp, cub.orbit_weights; exp_trans_param=cub.exp_trans_param)

    # writing the file 
    open(joinpath(folder_path, file_name), "w") do file
        # writing number of orbits per symmetry group 
        write(file, "$(cub.num_sym_orbits)\n")
        # writing parameters and weights 
        for orbit = 1:cub.num_orbits
            # orbit info 
            sym, sym_orbit = brief_orbit_info(cub, orbit)
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # unscaling cartesian parameters
            sym == 5 ? params[first_param_idx] *= params[last_param_idx] : nothing
            if sym == 7
                params[last_param_idx-1] *= params[last_param_idx]
                params[first_param_idx] *= params[first_param_idx+1]
            end

            write(file, "$(params[first_param_idx:last_param_idx]) $(orbit_weights[orbit])\n")
        end
    end
end

function compact_file(cub::Pyramid{T}, degree::Int, folder_path::String) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"

    # cubatuer file name 
    file_name = "(degree,nodes)=($degree,$(cub.num_nodes)).txt"

    # scaled (to [0,1]) cartesian parameters and orbit_weights 
    params = cartesian_param.(cub.exp, cub.params; exp_trans_param=cub.exp_trans_param)
    orbit_weights = cartesian_weight.(cub.exp, cub.orbit_weights; exp_trans_param=cub.exp_trans_param)

    # writing the file 
    open(joinpath(folder_path, file_name), "w") do file
        # writing number of orbits per symmetry group 
        write(file, "$(cub.num_sym_orbits)\n")
        # writing parameters and weights 
        for orbit = 1:cub.num_orbits
            # orbit info 
            sym, sym_orbit = brief_orbit_info(cub, orbit)
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # unscaling cartesian parameters
            params[last_param_idx] = 2params[last_param_idx] - 1
            2 <= sym ? params[last_param_idx-1] *= (1 - params[last_param_idx]) / 2 : nothing
            if sym == 4
                params[first_param_idx] *= params[first_param_idx+1]
            end

            write(file, "$(params[first_param_idx:last_param_idx]) $(orbit_weights[orbit])\n")
        end
    end
end

function compact_file(cub::Prism{T}, degree::Int, folder_path::String) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"

    # cubatuer file name 
    file_name = "(degree,nodes)=($degree,$(cub.num_nodes)).txt"

    # scaled (to [0,1]) cartesian parameters and orbit_weights 
    params = cartesian_param.(cub.exp, cub.params; exp_trans_param=cub.exp_trans_param)
    orbit_weights = cartesian_weight.(cub.exp, cub.orbit_weights; exp_trans_param=cub.exp_trans_param)

    # writing the file 
    open(joinpath(folder_path, file_name), "w") do file
        # writing number of orbits per symmetry group 
        write(file, "$(cub.num_sym_orbits)\n")
        # writing parameters and weights 
        for orbit = 1:cub.num_orbits
            # orbit info 
            sym, sym_orbit = brief_orbit_info(cub, orbit)
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # unscaling cartesian parameters
            if 3 <= sym <= 4
                params[first_param_idx] /= 2
            end
            if 5 <= sym <= 6
                params[first_param_idx] /= 3
                params[first_param_idx+1] /= 2
            end

            write(file, "$(params[first_param_idx:last_param_idx]) $(orbit_weights[orbit])\n")
        end
    end
end

"""
### CubatureFiling.expanded_file
writes a cubature into a file as a list of node, weight pairs 

**Input**
* `cub`: a symmetric cubature 
* `degree`: cubature's degree 
* `folder_path`: folder where to write the file

"""
function expanded_file(cub::SymmetricCubature{T}, degree::Int, folder_path::String) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"

    # cubatuer file name 
    file_name = "(degree,nodes)=($degree,$(cub.num_nodes)).csv"

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # writing file
    open(joinpath(folder_path, file_name), "w") do file
        # writing coordinate names 
        typeof(cub) == Square{T} ? write(file, "x-coordinate,y_coordinate,weight\n") :
        write(file, "x-coordinate,y_coordinate,z-coordinate,weight\n")
        # writing nodes and weights
        for n = 1:cub.num_nodes
            typeof(cub) == Square{T} ? write(file, "$(nodes[1,n]),$(nodes[2,n]),$(weights[n])\n") :
            write(file, "$(nodes[1,n]),$(nodes[2,n]),$(nodes[3,n]),$(weights[n])\n")
        end
    end
end

##### Writing Performance

"""
### global_benchmark_file
logs parameters and key performance indicators of a node elimination process over multiple degrees 

**Input**
* `tol`: lma tolerance
* `max_iter`: lam maximum number of iterations allowed
* `conv_check_freq`: lma convergence rate check frequency  
* `exp`: indicates whether the parameterization is exponential 
* `exp_trans_param`: exponential transformation parameter 

* `initialization`: specifies how the initial is constructed

* `sym_bundles`: specifies symmetry group bundles in the order of removal 
* `sym_bundle_priorities`: specifies symmetry groups priority for each bundle in `syms`

* `prioriotize_small_weights`: indicates whether small weights were prioritized
* `sym_orbits_prioritization`: function for prioritizing orbits within a symmetry group
* `sym_orbits_priority_strength`: indicates the strenght of prioritization whithin the symmetry groups
* `skippable_syms`: contains bundles of skippable symmetry groups once fully explored

* `collapse_threshold`: indicates when and where an orbit should be collapsed 

* `degrees`: vector of cubatures' degrees
* `nodes`: vector of cubatures' number of nodes 
* `total_nodes`: total number of nodes of all cubatures 
* `total_iter`: total iterations to build the cubatures
* `file_path`: indicates where to log the parameters and KPIs

"""
function global_benchmark_file(
    tol::T,
    max_iter::Int,
    conv_check_freq::Union{String,Int},
    conv_check_slope::T,
    exp::Bool,
    exp_trans_param::T, initialization::String, sym_bundles::Vector{Vector{Int}},
    sym_bundle_priorities::Vector{Vector{T}}, prioriotize_small_weights::Bool,
    sym_orbits_prioritization::Function,
    sym_orbits_priority_strength::T,
    skippable_syms::Vector{Vector{Int}}, collapse_threshold::T, degrees::Vector{Int},
    nodes::Vector{Int},
    total_nodes::Int,
    total_iter::Int,
    file_path::String
) where {T}

    # converting syms, sym_priorities, and skippable_syms into a string
    sym_bundles_str = join(map(sym_bundle -> "[$(join(sym_bundle, ";"))]", sym_bundles), ";")
    sym_bundle_priorities_str = join(map(priority_bundle -> "[$(join(priority_bundle, ";"))]", sym_bundle_priorities), ";")
    skippable_syms_str = join(map(sym_bundle -> "[$(join(sym_bundle, ";"))]", skippable_syms), ";")


    # loggin parameters and KPIs
    open(file_path, "a") do file
        write(file,
            string("\n", T, ",", tol, ",", max_iter, ",", conv_check_freq, ",", conv_check_slope, ",", exp, ",", exp_trans_param, ",", initialization, ",",
                sym_bundles_str, ",", sym_bundle_priorities_str, ",", prioriotize_small_weights, ",", nameof(sym_orbits_prioritization), ",",
                sym_orbits_priority_strength, ",", skippable_syms_str, ",", collapse_threshold, ",", join(degrees, ";"), ",", join(nodes, ";"),
                ",", total_nodes, ",", total_iter))
    end
end

"""
### local_benchmark_file
logs parameters and key performance indicators of a node elimination process for a particular degree;
it also includes the symmetry distribution of the orbits

**Input**
* `tol`: lma tolerance
* `max_iter`: lam maximum number of iterations allowed
* `conv_check_freq`: lma convergence rate check frequency 

* `initialization`: specifies how the initial is constructed

* `sym_bundles`: specifies symmetry group bundles in the order of removal 
* `sym_bundle_priorities`: specifies symmetry groups priority for each bundle in `syms`

* `prioriotize_small_weights`: indicates whether small weights were prioritized
* `sym_orbits_prioritization`: function for prioritizing orbits within a symmetry group
* `sym_orbits_priority_strength`: indicates the strenght of prioritization whithin the symmetry groups
* `skippable_syms`: contains bundles of skippable symmetry groups once fully explored

* `collapse_threshold`: indicates when and where an orbit should be collapsed 

* `cub`: a symmetric cubature 
* `degree`: cubature degree
* `total_iter`: total iterations to build the cubature
* `file_path`: indicates where to log the parameters and KPIs

"""
function local_benchmark_file(
    tol::T,
    max_iter::Int,
    conv_check_freq::Union{String,Int}, conv_check_slope::T,
    initialization::String, sym_bundles::Vector{Vector{Int}},
    sym_bundle_priorities::Vector{Vector{T}}, prioriotize_small_weights::Bool,
    sym_orbits_prioritization::Function,
    sym_orbits_priority_strength::T,
    skippable_syms::Vector{Vector{Int}}, collapse_threshold::T,
    cub::SymmetricCubature{T},
    degree::Int,
    total_iter::Int,
    file_path::String
) where {T}

    # converting syms, sym_priorities, and skippable_syms into a string
    sym_bundles_str = join(map(sym_bundle -> "[$(join(sym_bundle, ";"))]", sym_bundles), ";")
    sym_bundle_priorities_str = join(map(priority_bundle -> "[$(join(priority_bundle, ";"))]", sym_bundle_priorities), ";")
    skippable_syms_str = join(map(sym_bundle -> "[$(join(sym_bundle, ";"))]", skippable_syms), ";")

    # loggin parameters and KPIs
    open(file_path, "a") do file
        write(file,
            string("\n", T, ",", tol, ",", max_iter, ",", conv_check_freq, ",", conv_check_slope, ",", cub.exp, ",", cub.exp_trans_param, ",", initialization, ",",
                sym_bundles_str, ",", sym_bundle_priorities_str, ",", prioriotize_small_weights, ",", nameof(sym_orbits_prioritization), ",",
                sym_orbits_priority_strength, ",", skippable_syms_str, ",", collapse_threshold, ",", degree, ",", join(cub.num_sym_orbits, ";"), ",",
                cub.num_nodes, ",", total_iter))
    end
end


######### Reading Cubature Files

##### Our Cubatures

"""
### CubatureFiling.get_cubature_filename
returns the name of a cubature file of degree `degree` in the folder `folder_path`

**Input**
* `degree`: cubature degree 
* `folder_path`: cubatures folder path

**Output**
* `filename`: name of a degree `degree` file

"""
function get_cubature_filename(degree::Int, folder_path::String)
    @assert (0 <= degree) "cubature degree must be non negative"

    # initializing the filename
    filename = ""

    # filename pattern to look for 
    filename_pattern = r"^\(degree,nodes\)=\(" * "$degree" * r",[0-9]+\)\.txt$"

    # getting the first file matching the filename pattern
    files = readdir(folder_path)
    for file in files
        if occursin(filename_pattern, file)
            filename = file
            break
        end
    end

    @assert (filename != "") "$folder_path does not contain degree $degree cubature"

    return filename
end

"""
### CubatureFiling.get_unsigned_ints 
returns a list of all blocks of digits in `text`

**Input**
* `text: a string of caracters 

**Output**
* `integers`: a list of the blocks of digits in `text`

"""
function get_unsigned_ints(text::String)

    # digit block pattern 
    digit_block_pattern = r"\d+"

    # getting a list of the string block 
    digit_blocks = eachmatch(digit_block_pattern, text)

    # parsing the string blocks
    integers = [parse(Int, block.match) for block in digit_blocks]

    return integers
end

"""
### CubatureFiling.get_decimals
returns a list of all blocks of decimals in `text` that are preceded by [, a space or nothing

**Input**
* `type`: type of decimals
* `text: a string of caracters 

**Output**
* `decimals`: a list of the blocks of decimals in `text`

"""
function get_decimals(type::Type{T}, text::String) where {T<:Number}

    # decimal block pattern
    # decimal_block_pattern = r"(?<=[\[ ])[+-]?\d*\.?\d+(?:[eE][+-]?\d+)?"
    decimal_block_pattern = r"(?:(?<=[\[ ])|(?<=^))[+-]?\d*\.?\d+(?:[eE][+-]?\d+)?"

    # getting a list of the string blocks 
    decimal_blocks = eachmatch(decimal_block_pattern, text)

    # parsing the string blocks
    decimals = [parse(type, block.match) for block in decimal_blocks]

    return decimals
end

"""
### CubatureFiling.get_cubature_sqr
returns a degree `degree` cubature on the square from `folder_path`

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of cubature
* `folder_path`: folder where to find the cubature
* `exp`: indicates whether the cubature should have exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian transformation

**Output**
* `cub`: a symmetric cubature on the square

**Assumptions**
* the cubatue files are organized in the following manner
	* line 1: [numS1, ..., numS4]
	* line 2: params_array, weight
* the parameters and weights are in a non scaled cartesian/barycentric form

"""
function get_cubature_sqr(type::Type{T}, degree::Int, folder_path::String, exp::Bool; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"

    # get file path 
    file_path = joinpath(folder_path, get_cubature_filename(degree, folder_path))

    # get number of orbits per symmetry group info 
    num_sym_orbits::Vector{Int} = zeros(Int, NUM_SYM_SQR)
    open(file_path, "r") do file
        num_sym_orbits .= get_unsigned_ints(readline(file))
    end

    # initializing cubature
    cub = Square{type}(; num_sym_orbits=num_sym_orbits, exp=exp, exp_trans_param=exp_trans_param)

    # updating cubature 
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            # S1
            sym = 1
            if 1 <= i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_weight = get_decimals(type, line)[1]
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_weight, exp_trans_param=exp_trans_param)
            end
            # S2-3
            for sym = 2:3
                if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param(exp, orbit_params_weight[1], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                end
            end
            # S4
            sym = 4
            if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                cub.params[first_param_idx:last_param_idx] .= orbit_params_weight[1:2]
                cub.params[first_param_idx] /= cub.params[last_param_idx]
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cub.params[first_param_idx:last_param_idx], exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
            end
        end
    end

    return cub
end

"""
### CubatureFiling.get_cubature_cube
returns a degree `degree` cubature on the cube from `folder_path`

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of cubature
* `folder_path`: folder where to find the cubature
* `exp`: indicates whether the cubature should have exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian transformation

**Output**
* `cub`: a symmetric cubature on the cube

**Assumptions**
* the cubatue files are organized in the following manner
	* line 1: [numS1, ..., numS4]
	* line 2: params_array, weight
* the parameters and weights are in a non scaled cartesian/barycentric form

"""
function get_cubature_cube(type::Type{T}, degree::Int, folder_path::String, exp::Bool; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"

    # get file path 
    file_path = joinpath(folder_path, get_cubature_filename(degree, folder_path))

    # get number of orbits per symmetry group info 
    num_sym_orbits::Vector{Int} = zeros(Int, NUM_SYM_CUBE)
    open(file_path, "r") do file
        num_sym_orbits .= get_unsigned_ints(readline(file))
    end

    # initializing cubature
    cub = Cube{type}(; num_sym_orbits=num_sym_orbits, exp=exp, exp_trans_param=exp_trans_param)

    # updating cubature 
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            # S1
            sym = 1
            if 1 <= i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_weight = get_decimals(type, line)[1]
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_weight, exp_trans_param=exp_trans_param)
                continue
            end
            # S2-4
            for sym = 2:4
                if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param(exp, orbit_params_weight[1], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                    break
                end
            end
            # S5
            sym = 5
            if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                cub.params[first_param_idx:last_param_idx] .= orbit_params_weight[1:2]
                cub.params[first_param_idx] /= cub.params[last_param_idx]
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cub.params[first_param_idx:last_param_idx], exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                continue
            end
            # S6
            sym = 6
            if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, orbit_params_weight[1:2], exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                continue
            end
            # S7
            sym = 7
            if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                cub.params[first_param_idx:last_param_idx] .= orbit_params_weight[1:3]
                cub.params[first_param_idx] /= cub.params[first_param_idx+1]
                cub.params[last_param_idx-1] /= cub.params[last_param_idx]
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cub.params[first_param_idx:last_param_idx], exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                continue
            end
        end
    end

    return cub
end

"""
### CubatureFiling.get_cubature_pyr
returns a degree `degree` cubature on the pyramid from `folder_path`

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of cubature
* `folder_path`: folder where to find the cubature
* `exp`: indicates whether the cubature should have exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian transformation

**Output**
* `cub`: a symmetric cubature on the pyramid

**Assumptions**
* the cubatue files are organized in the following manner
	* line 1: [numS1, ..., numS4]
	* line 2: params_array, weight
* the parameters and weights are in a non scaled cartesian/barycentric form

"""
function get_cubature_pyr(type::Type{T}, degree::Int, folder_path::String, exp::Bool; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"

    folder_path = joinpath(@__DIR__, folder_path)

    # get file path 
    file_path = joinpath(folder_path, get_cubature_filename(degree, folder_path))

    # get number of orbits per symmetry group info 
    num_sym_orbits::Vector{Int} = zeros(Int, NUM_SYM_PYR)
    open(file_path, "r") do file
        num_sym_orbits .= get_unsigned_ints(readline(file))
    end

    # initializing cubature
    cub = Pyramid{type}(; num_sym_orbits=num_sym_orbits, exp=exp, exp_trans_param=exp_trans_param)

    # updating cubature 
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            # S1
            sym = 1
            if 1 <= i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                cub.params[i-1] = inverse_cartesian_param(exp, (orbit_params_weight[1] + 1.0) / 2.0, exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
            end
            # S2-3
            for sym = 2:3
                if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                    cub.params[first_param_idx] = orbit_params_weight[1] / ((1 - orbit_params_weight[2]) / 2)
                    cub.params[last_param_idx] = (1 + orbit_params_weight[2]) / 2
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cub.params[first_param_idx:last_param_idx], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                end
            end
            # S4
            sym = 4
            if sum(cub.num_sym_orbits[1:sym-1]) < i - 1 <= sum(cub.num_sym_orbits[1:sym])
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, i - sum(cub.num_sym_orbits[1:sym-1]) - 1)
                cub.params[first_param_idx] = orbit_params_weight[1] / orbit_params_weight[2]
                cub.params[first_param_idx+1] = orbit_params_weight[2] / ((1 - orbit_params_weight[3]) / 2)
                cub.params[last_param_idx] = (1 + orbit_params_weight[3]) / 2
                cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, cub.params[first_param_idx:last_param_idx], exp_trans_param=exp_trans_param)
                # updating orbit weight 
                cub.orbit_weights[i-1] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
            end
        end
    end

    return cub
end

"""
### CubatureFiling.get_cubature_pri
returns a degree `degree` cubature on the prism from `folder_path`

**Input**
* `type`: type of cubature parameters and weights
* `degree`: degree of cubature
* `folder_path`: folder where to find the cubature
* `exp`: indicates whether the cubature should have exponential parameterization
* `exp_trans_param`: parameter used in the exponential to cartesian transformation

**Output**
* `cub`: a symmetric cubature on the prism

**Assumptions**
* the cubatue files are organized in the following manner
	* line 1: [numS1, ..., numS4]
	* line 2: params_array, weight
* the parameters and weights are in a non scaled cartesian/barycentric form

"""
function get_cubature_pri(type::Type{T}, degree::Int, folder_path::String, exp::Bool; exp_trans_param::T=DEFAULT_EXP_TRANS_PARAM) where {T<:Number}
    @assert (0 <= degree) "cubature degree must be non negative"

    # get file path 
    file_path = joinpath(folder_path, get_cubature_filename(degree, folder_path))

    # get number of orbits per symmetry group info 
    num_sym_orbits::Vector{Int} = zeros(Int, NUM_SYM_PRI)
    open(file_path, "r") do file
        num_sym_orbits .= get_unsigned_ints(readline(file))
    end

    # initializing cubature
    cub = Prism{type}(; num_sym_orbits=num_sym_orbits, exp=exp, exp_trans_param=exp_trans_param)

    # updating cubature 
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            orbit = i - 1
            # S1-2
            for sym = 1:2
                if sum(cub.num_sym_orbits[1:sym-1]) < orbit <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, orbit - sum(cub.num_sym_orbits[1:sym-1]))
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, orbit_params_weight[1:end-1], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                end
            end
            # S3-4
            for sym = 3:4
                if sum(cub.num_sym_orbits[1:sym-1]) < orbit <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    orbit_params_weight[1] *= 2
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, orbit - sum(cub.num_sym_orbits[1:sym-1]))
                    cub.params[first_param_idx:last_param_idx] .= orbit_params_weight[1:end-1]
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, orbit_params_weight[1:end-1], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                end
            end
            # S5-6
            for sym = 5:6
                if sum(cub.num_sym_orbits[1:sym-1]) < orbit <= sum(cub.num_sym_orbits[1:sym])
                    # orbit parameters followed by weight 
                    orbit_params_weight = get_decimals(type, line)
                    orbit_params_weight[1] *= 3
                    orbit_params_weight[2] *= 2
                    # updating orbit parameters 
                    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, orbit - sum(cub.num_sym_orbits[1:sym-1]))
                    cub.params[first_param_idx:last_param_idx] .= orbit_params_weight[1:end-1]
                    cub.params[first_param_idx:last_param_idx] .= inverse_cartesian_param.(exp, orbit_params_weight[1:end-1], exp_trans_param=exp_trans_param)
                    # updating orbit weight 
                    cub.orbit_weights[orbit] = inverse_cartesian_weight(exp, orbit_params_weight[end], exp_trans_param=exp_trans_param)
                end
            end
        end
    end

    return cub
end

##### Dr Worku's Cubatures

"""
### CubatureFiling.get_cubature_tri
returns a degree `degree` cubature on the triangle from Dr Worku's results; if the centroid is not included, 
it is inserted

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 
* `folder_path`: folder where to get the cubature

**Output**
* `cub`: positive interior symmetric cubature on the triangle of degree `degree`

"""
function get_cubature_tri(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (0 < degree) "cubature degree must be positive"

    # getting the filepath
    filename_pattern = r"^tri_q" * "$degree" * r"_n[0-9]+_cmp\.dat$"
    filename = ""
    for file in readdir(folder_path)
        if occursin(filename_pattern, file)
            filename = file
            break
        end
    end
    @assert (filename != "") "triangle cubature of degree $degree not found"
    file_path = joinpath(folder_path, filename)
    #@show file_path

    # getting symmetry group info
    centroid = false
    numS21 = numS111 = 0
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            if i == 2
                char_blocks = split(line, r"\s+")
                centroid = parse(Bool, char_blocks[1])
                numS21 = parse(Int, char_blocks[2])
                numS111 = parse(Int, char_blocks[3])
            end
            2 < i ? break : nothing
        end
    end

    # initializing cubature
    cub = TriSymCub{type}(; vertices=false, centroid=true, numS21=numS21, numS111=numS111)

    # getting the lines where the parameters & weights of each symmetry group start
    centroid ? line_one_S1 = 5 : line_one_S1 = 3
    0 < numS21 ? line_one_S21 = line_one_S1 + Int(centroid) + 2 : line_one_S21 = line_one_S1 + Int(centroid)
    0 < numS111 ? line_one_S111 = line_one_S21 + numS21 + 2 : line_one_S111 = line_one_S21 + numS21

    # updating cubature
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            # S1 
            if line_one_S1 <= i < line_one_S1 + Int(centroid)
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight 
                cub.weights[end] = 2 * orbit_params_weight[end]
                # @show orbit_params_weight
            end
            # S21
            if line_one_S21 <= i < line_one_S21 + numS21
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # @show orbit_params_weight
                # updating orbit weight 
                cub.weights[i-line_one_S21+1] = 2 * orbit_params_weight[end]
                # updating orbit parameter
                cub.params[i-line_one_S21+1] = 2 * orbit_params_weight[1]
            end
            # S11 
            if line_one_S111 <= i < line_one_S111 + numS111
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # @show orbit_params_weight
                # updating orbit weight 
                cub.weights[numS21+(i-line_one_S111)+1] = 2 * orbit_params_weight[end]
                # updating orbit parameter 
                α, β = orbit_params_weight[1:2]
                cub.params[numS21+2*(i-line_one_S111)+1:numS21+2*(i-line_one_S111+1)] = 2 * sort([α, β, 1.0 - (α + β)])[1:2]
            end
        end
    end
    # !centroid ? cub.weights[end] = 10eps(typeof(real(zero(type)))) : nothing

    return cub
end

"""
### CubatureFiling.get_cubature_tet
returns a degree `degree` cubature on the tetrahedra from Dr Worku's results

**Input**
* `type`: type of cubature parameters and weights
* `degree`: cubature degree 
* `folder_path`: folder where to get the cubature

**Output**
* `cub`: positive interior symmetric cubature on the triangle of degree `degree`

"""
function get_cubature_tet(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (0 < degree) "cubature degree must be positive"

    # getting the filepath
    filename_pattern = r"^tet_q" * "$degree" * r"_n[0-9]+_cmp\.dat$"
    filename = ""
    for file in readdir(folder_path)
        if occursin(filename_pattern, file)
            filename = file
            break
        end
    end
    @assert (filename != "") "tetrahere cubature of degree $degree not found"
    file_path = joinpath(folder_path, filename)

    # getting symmetry group info
    centroid = false
    numS31 = numS22 = numS211 = numS1111 = 0
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            if i == 2
                char_blocks = split(line, r"\s+")
                centroid = parse(Bool, char_blocks[1])
                numS31 = parse(Int, char_blocks[3])
                numS22 = parse(Int, char_blocks[5])
                numS211 = parse(Int, char_blocks[7])
                numS1111 = parse(Int, char_blocks[9])
            end
            2 < i ? break : nothing
        end
    end

    # initializing cubature
    cub = TetSymCub{type}(; vertices=false, centroid=centroid, numS31=numS31, numS22=numS22, numS211=numS211,
        numS1111=numS1111)

    # getting the lines where the parameters & weights of each symmetry group start
    centroid ? line_one_S1 = 5 : line_one_S1 = 3
    0 < numS31 ? line_one_S31 = line_one_S1 + Int(centroid) + 2 : line_one_S31 = line_one_S1 + Int(centroid)
    0 < numS22 ? line_one_S22 = line_one_S31 + numS31 + 2 : line_one_S22 = line_one_S31 + numS31
    0 < numS211 ? line_one_S211 = line_one_S22 + numS22 + 2 : line_one_S211 = line_one_S22 + numS22
    0 < numS1111 ? line_one_S1111 = line_one_S211 + numS211 + 2 : line_one_S1111 = line_one_S211 + numS211

    # updating cubature
    open(file_path, "r") do file
        for (i, line) in enumerate(eachline(file))
            # S1 
            if line_one_S1 <= i < line_one_S1 + Int(centroid)
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight 
                cub.weights[end] = orbit_params_weight[end]
            end
            # S31
            if line_one_S31 <= i < line_one_S31 + numS31
                # orbit parameters followed by weight
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight
                cub.weights[i-line_one_S31+1] = orbit_params_weight[end]
                # updating orbit parameter
                cub.params[i-line_one_S31+1] = 3 * orbit_params_weight[1]
            end
            # S22
            if line_one_S22 <= i < line_one_S22 + numS22
                # orbit parameters followed by weight
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight
                cub.weights[i-line_one_S22+numS31+1] = orbit_params_weight[end]
                # updating orbit parameter
                cub.params[i-line_one_S22+numS31+1] = 2 * orbit_params_weight[1]
            end
            # S211 
            if line_one_S211 <= i < line_one_S211 + numS211
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight 
                cub.weights[i-line_one_S211+numS31+numS22+1] = orbit_params_weight[end]
                # updating orbit parameter 
                cub.params[2*(i-line_one_S211)+numS31+numS22+1:2*(i-line_one_S211)+numS31+numS22+2] .= 2 * orbit_params_weight[1:2]
            end
            # S1111 
            if line_one_S1111 <= i < line_one_S1111 + numS1111
                # orbit parameters followed by weight 
                orbit_params_weight = get_decimals(type, line)
                # updating orbit weight 
                cub.weights[i-line_one_S1111+numS31+numS22+numS211+1] = orbit_params_weight[end]
                # updating orbit parameter 
                cub.params[3*(i-line_one_S1111)+numS31+numS22+2numS211+1:3*(i-line_one_S1111)+numS31+numS22+2numS211+3] .= 2 * orbit_params_weight[1:3]
            end
        end
    end

    # normalizing the weights
    cub.weights *= 4 / 3

    return cub
end

"""
### CubatureFiling.get_cubature_sqr_wv
returns the nodes and weights of the degree `degree` cubature on the square from `folder_path`,
obtained by Witherden and Vincent

**Input**
* `degree`: degree of cubature
* `folder_path`: folder containing the cubature

**Output**
* `nodes`: a matrix of coordinates, 2 by number of nodes
* `weights`: a vector of nodes' weights 

"""
function get_cubature_sqr_wv(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (0 < degree) "the cubature degree must be at least 1"
    @assert (degree % 2 == 1) "the cubature degree must be odd for the square"

    file = filter(f -> startswith(f, string(degree, "-")), readdir(folder_path))[1]
    data = readdlm(joinpath(folder_path, file), type)

    nodes::Array{T} = data[:, 1:2]'
    weights::Vector{T} = data[:, 3]

    return nodes, weights
end

"""
### CubatureFiling.get_cubature_cube_js
returns the nodes and weights of the degree `degree` cubature on the cube from `folder_path`,
obtained by Jaskowiec and Sukumar

**Input**
* `degree`: degree of cubature
* `folder_path`: folder containing the cubature

**Output**
* `nodes`: a matrix of coordinates, 3 by number of nodes
* `weights`: a vector of nodes' weights 

"""
function get_cubature_cube_js(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (4 < degree) "the cubature degree must be at least 5"
    @assert (degree % 2 == 1) "the cubature degree must be odd for the cube"

    file = filter(
        f -> startswith(
            f,
            string("cubature_hex_sym_p", degree, "_")
        ),
        readdir(folder_path)
    )[1]
    data = readdlm(joinpath(folder_path, file), type)

    nodes::Array{T} = data[:, 1:3]'
    weights::Vector{T} = T(8) .* data[:, 4]

    return nodes, weights
end

"""
### CubatureFiling.get_cubature_pri_js
returns the nodes and weights of the degree `degree` cubature on the prism from `folder_path`,
obtained by Jaskowiec and Sukumar

**Input**
* `degree`: degree of cubature
* `folder_path`: folder containing the cubature

**Output**
* `nodes`: a matrix of coordinates, 3 by number of nodes
* `weights`: a vector of nodes' weights 

"""
function get_cubature_pri_js(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (1 < degree) "the cubature degree must be at least 2"

    file = filter(
        f -> startswith(
            f,
            string("cubature_prism_sym_p", degree, "_")
        ),
        readdir(folder_path)
    )[1]
    data = readdlm(joinpath(folder_path, file), type)

    nodes::Array{T} = data[:, 1:3]'
    nodes[1:2, :] = (T(2) * nodes[1:2, :]) .- T(1)
    weights::Vector{T} = T(4) .* data[:, 4]

    return nodes, weights
end

"""
### CubatureFiling.get_cubature_pyr_js
returns the nodes and weights of the degree `degree` cubature on the pyramid from `folder_path`,
obtained by Jaskowiec and Sukumar

**Input**
* `degree`: degree of cubature
* `folder_path`: folder containing the cubature

**Output**
* `nodes`: a matrix of coordinates, 3 by number of nodes
* `weights`: a vector of nodes' weights 

"""
function get_cubature_pyr_js(type::Type{T}, degree::Int, folder_path::String) where {T<:Number}
    @assert (1 < degree) "the cubature degree must be at least 2"

    file = filter(
        f -> startswith(
            f,
            string("cubature_pyr_sym_p", degree, "_")
        ),
        readdir(folder_path)
    )[1]
    data = readdlm(joinpath(folder_path, file), type)

    nodes::Array{T} = data[:, 1:3]'
    nodes[3, :] = (T(2) * nodes[3, :]) .- T(1)
    weights::Vector{T} = T(2) .* (T(8) / T(6)) .* data[:, 4]

    return nodes, weights
end


end