module CubatureManipulation

export scale_weights, remove_orbit!, make_rand_orbit, add_orbit!, prioritize_sym_orbits_v1!, prioritize_sym_orbits_v2!,
    remove_orbits!, prioritize_sym_orbits_v11!, prioritize_sym_orbits_v21!, prioritize_sym_orbits_v3!,
    prioritize_sym_orbits_v31!, prioritize_sym_orbits_v32!, prioritize_sym_orbits_v4!, prioritize_sym_orbits_v41!,
    prioritize_sym_orbits_v42!, prioritize_sym_orbits_v12!, prioritize_sym_orbits_v110!, prioritize_sym_orbits_v111!,
    prioritize_sym_orbits_v112!, prioritize_sym_orbits_v33!, prioritize_sym_orbits_cm!, prioritize_sym_orbits_cm_rev!,
    prioritize_sym_orbits_cm_rev1!, collapse_orbit, collapse_sym_orbits!, prioritize_sym_orbits_v113!

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, orbit_info, brief_orbit_info, cartesian_param,
    inverse_cartesian_param, cartesian_weight, inverse_cartesian_weight, machine_precision,
    NUM_SYM_PARAMS_SQR, NUM_SYM_PARAMS_CUBE, NUM_SYM_PARAMS_PYR, NUM_SYM_PARAMS_PRI, NUM_SYM_ORBIT_NODES_SQR,
    NUM_SYM_ORBIT_NODES_CUBE, NUM_SYM_ORBIT_NODES_PYR, NUM_SYM_ORBIT_NODES_PRI, NUM_SYM_SQR, NUM_SYM_CUBE,
    NUM_SYM_PYR, NUM_SYM_PRI, MARGIN

using ..CubatureSolver: levenberg_marquardt!
using LinearAlgebra: norm, dot
using Base.Threads


"""
### prioritize_sym_orbits_v1!
scales `sym_orbit_priorities` to prioritize the removal of S`sym` orbits closer to lower dimensional 
symmetry groups; small scaler means higher priority

**Input**
* `cub`: symmetric cubature
* `sym`: symmetry group 
* `priority_strength`: maximum exponent (base 10) of a orbit weight scaler/priority
* `sym_orbit_priorities`: priorities of the `cub`'s S`sym` orbits

"""
function prioritize_sym_orbits_v1!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1::T = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                sym != 3 ? orbit_priority = 10^(priority_strength * dist_sqrd_S1) : orbit_priority = 10^(priority_strength * dist_sqrd_S1 / 2)
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from square's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from square's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.35)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v11!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1::T = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from square's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from square's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.35)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v12!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1::T = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * (y - x) * (x^2) / 0.15)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v1!(cub::Cube{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_CUBE) "invalid symmetry group"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if 2 <= sym <= 4
                # orbit's distance^2 from cube's S1
                dist_sqrd_S1::T = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 3 : (sym == 4 ? dist_sqrd_S1 *= 2 : nothing)
                # computing the orbit's priority 
                sym == 2 ? orbit_priority = 10^(priority_strength * dist_sqrd_S1) : nothing
                sym == 3 ? orbit_priority = 10^(priority_strength * dist_sqrd_S1 / 3) : nothing
                sym == 4 ? orbit_priority = 10^(priority_strength * dist_sqrd_S1 / 2) : nothing
            elseif sym == 5
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from cube's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from cube's S4
                dist_sqrd_S4::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S4]) / 0.33)
            elseif sym == 6
                # getting cartesian coordinates 
                x, z = params
                # orbit's distance^2 from cube's S2/S4
                x < z ? dist_sqrd_S2orS4::T = 2 * (x^2) : dist_sqrd_S2orS4 = z^2
                # orbit's distance^2 from cube's S3
                dist_sqrd_S3::T = 4 * ((z - x)^2)
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S2orS4, dist_sqrd_S3]) / 0.65)
            elseif sym == 7
                # getting cartesian coordinates 
                x, y, z = [prod(params), prod(params[2:3]), params[3]]
                # orbit's distance^2 from cube's S5
                dist_sqrd_S5::T = x^2
                # orbit's distance^2 from cube's S6
                dist_sqrd_S6::T = minimum([2 * ((y - x)^2), 2 * ((z - y)^2)])
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S5, dist_sqrd_S6]) / 0.17)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end

end

function prioritize_sym_orbits_v11!(cub::Cube{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_CUBE) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if 2 <= sym <= 4
                # orbit's distance^2 from cube's center
                dist_sqrd_S1::T = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 3 : (sym == 4 ? dist_sqrd_S1 *= 2 : nothing)
                # computing the orbit's priority 
                sym == 2 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S1) : nothing
                sym == 3 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 3) : nothing
                sym == 4 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2) : nothing
            elseif sym == 5
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from cube's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from cube's S4
                dist_sqrd_S4::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S4]) / 0.33)
            elseif sym == 6
                # getting cartesian coordinates
                x, z = params
                # orbit's distance^2 from cube's S2/S4
                x < z ? dist_sqrd_S2orS4::T = 2 * (x^2) : dist_sqrd_S2orS4 = z^2
                # orbit's distance^2 from cube's S3
                dist_sqrd_S3::T = 4 * ((z - x)^2)
                # computing the orbit's priority
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2orS4, dist_sqrd_S3]) / 0.65)
            elseif sym == 7
                # getting cartesian coordinates 
                x, y, z = [prod(params), prod(params[2:3]), params[3]]
                # orbit's distance^2 from cube's S5
                dist_sqrd_S5::T = x^2
                # orbit's distance^2 from cube's S6
                dist_sqrd_S6::T = minimum([2 * ((y - x)^2), 2 * ((z - y)^2)])
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S5, dist_sqrd_S6]) / 0.14)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end

end

function prioritize_sym_orbits_v1!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 1
                # orbit's distance^2 from pyramid's base 
                dist_sqrd_base::T = (2 * params[1])^2
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * dist_sqrd_base / 4)
            elseif 2 <= sym <= 3
                # orbit's distance^2 from pyramid's S1
                dist_sqrd_S1::T = (params[1] * (1 - params[2]))^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                sym != 3 ? orbit_priority = 10^(priority_strength * dist_sqrd_S1) : orbit_priority = 10^(priority_strength * dist_sqrd_S1 / 2)
            else
                # getting cartesian coordinates 
                x, y = [prod(params[1:2]), params[2]] * (1 - params[3])
                # orbit's distance^2 from pyramid's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from pyramid's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.33)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v11!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 1
                # orbit's distance^2 from pyramid's base 
                dist_sqrd_base::T = (2 * params[1])^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_base / 4)
            elseif 2 <= sym <= 3
                # orbit's distance^2 from pyramid's S1
                dist_sqrd_S1::T = (params[1] * (1 - params[2]))^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                sym != 3 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S1) : orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            else
                # getting cartesian coordinates 
                x, y = [prod(params[1:2]), params[2]] * (1 - params[3])
                # orbit's distance^2 from pyramid's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from pyramid's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.33)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v110!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 1
                # orbit's distance^2 from pyramid's base 
                dist_sqrd_base::T = (2 * params[1])^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_base / 4)
            elseif 2 <= sym <= 3
                # orbit's "distance^2" from pyramid's S1
                dist_sqrd_S1::T = (params[1])^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            else
                # getting cartesian "coordinates"
                x, y = [prod(params[1:2]), params[2]]
                # orbit's distance^2 from pyramid's S2
                dist_sqrd_S2::T = x^2
                # orbit's "distance^2" from pyramid's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.33)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v111!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 1
                # orbit's distance^2 from pyramid's top 
                dist_sqrd_base::T = (2 * (1 - params[1]))^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_base / 4)
            elseif 2 <= sym <= 3
                # orbit's distance^2 from pyramid's S1
                dist_sqrd_S1::T = (params[1] * (1 - params[2]))^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            else
                # getting cartesian coordinates 
                x, y = [prod(params[1:2]), params[2]] * (1 - params[3])
                # orbit's distance^2 from pyramid's S2
                dist_sqrd_S2::T = x^2
                # orbit's distance^2 from pyramid's S3
                dist_sqrd_S3::T = 2 * ((y - x)^2)
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]) / 0.33)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v112!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 1
                # orbit's distance^2 from pyramid's top 
                dist_sqrd_base::T = (2 * (1 - params[1]))^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_base / 4)
            elseif 2 <= sym <= 3
                # orbit's distance^2 from pyramid's S1
                dist_sqrd_S1::T = (params[1] * (1 - params[2]))^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1 / 2)
            else
                # getting cartesian coordinates 
                x, y = [prod(params[1:2]), params[2]] * (1 - params[3])
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * (y - x) * (x^2) / 0.15)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v1!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        # transformation from barycentric to cartesian coordinates 
        bary2cart = T[-1 1 -1; -1 -1 1]
        # prism's S1 xy coordinates
        xy_coords_S1::Vector{T} = [-1 / 3, -1 / 3]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 2
                # orbit's distance^2 from prism's S1 
                dist_sqrd_S1::T = params[1]^2
                # computing the orbit's priority 
                orbit_priority = 10^(priority_strength * dist_sqrd_S1)
            elseif 3 <= sym <= 4
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * [params[1] / 2, params[1] / 2, 1 - params[1]]) - xy_coords_S1
                # orbit's distance^2 from prism's S2
                dist_sqrd_S2::T = norm([x_S1, y_S1])^2
                # orbit's distance^2 from prism's S3
                sym == 4 ? dist_sqrd_S3::T = params[2]^2 : nothing
                # computing the orbit's priority 
                sym != 4 ? orbit_priority = 10^(priority_strength * dist_sqrd_S2) * 0.45 :
                orbit_priority = 10^(priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]))
            elseif 5 <= sym <= 6
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * sort([params[1] / 3, params[2] / 2, 1 - (params[1] / 3) - (params[2] / 2)])) - xy_coords_S1
                # orbit's distance^2 from S1 
                dist_sqrd_S1 = norm([x_S1, y_S1] - xy_coords_S1)^2
                # vector from S1 to the origin 
                origin_S1 = -copy(xy_coords_S1)
                # vector from S1 to vertex 3 (-1,1)
                vertex3_S1 = [-1, 1] - xy_coords_S1
                # angle between origin_S1 and vertex3_S1
                angle_O_S1_v3 = acos(dot(origin_S1, vertex3_S1) / (norm(origin_S1) * norm(vertex3_S1)))
                # orbit's angle from prism's S4
                angle_from_S4::T = minimum(acos.([dot([x_S1, y_S1], origin_S1) / (norm([x_S1, y_S1]) * norm(origin_S1)),
                    dot([x_S1, y_S1], vertex3_S1) / (norm([x_S1, y_S1]) * norm(vertex3_S1))]))
                # orbit's "distance"^2 from prism's S5
                sym == 6 ? dist_sqrd_S5::T = params[3]^2 : nothing
                # computing the orbit's priority 
                sym != 6 ? orbit_priority = 10^(priority_strength * (dist_sqrd_S1 + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.35 :
                orbit_priority = 10^(priority_strength * (minimum([dist_sqrd_S1, dist_sqrd_S5]) + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.6
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v11!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        # transformation from barycentric to cartesian coordinates 
        bary2cart = T[-1 1 -1; -1 -1 1]
        # prism's S1 xy coordinates
        xy_coords_S1::Vector{T} = [-1 / 3, -1 / 3]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 2
                # orbit's distance^2 from prism's S1 
                dist_sqrd_S1::T = params[1]^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1)
            elseif 3 <= sym <= 4
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * [params[1] / 2, params[1] / 2, 1 - params[1]]) - xy_coords_S1
                # orbit's distance^2 from prism's S2
                dist_sqrd_S2::T = norm([x_S1, y_S1])^2
                # orbit's distance^2 from prism's S3
                sym == 4 ? dist_sqrd_S3::T = params[2]^2 : nothing
                # computing the orbit's priority 
                sym != 4 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S2) * 0.45 :
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]))
            elseif 5 <= sym <= 6
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * sort([params[1] / 3, params[2] / 2, 1 - (params[1] / 3) - (params[2] / 2)])) - xy_coords_S1
                # orbit's distance^2 from S1 
                dist_sqrd_S1 = norm([x_S1, y_S1])^2
                # vector from S1 to the origin 
                origin_S1 = -copy(xy_coords_S1)
                # vector from S1 to vertex 3 (-1,1)
                vertex3_S1 = [-1, 1] - xy_coords_S1
                # angle between origin_S1 and vertex3_S1
                angle_O_S1_v3 = acos(dot(origin_S1, vertex3_S1) / (norm(origin_S1) * norm(vertex3_S1)))
                # orbit's angle from prism's S4
                angle_from_S4::T = minimum(acos.([dot([x_S1, y_S1], origin_S1) / (norm([x_S1, y_S1]) * norm(origin_S1)),
                    dot([x_S1, y_S1], vertex3_S1) / (norm([x_S1, y_S1]) * norm(vertex3_S1))]))
                0.63 < angle_from_S4 ? (@show [x_S1, y_S1]) : nothing
                # orbit's "distance"^2 from prism's S5
                sym == 6 ? dist_sqrd_S5::T = params[3]^2 : nothing
                # computing the orbit's priority 
                sym != 6 ? orbit_priority = 1 + (priority_strength * (dist_sqrd_S1 + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.35 :
                orbit_priority = 1 + (priority_strength * (minimum([dist_sqrd_S1, dist_sqrd_S5]) + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.6
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v111!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        # transformation from barycentric to cartesian coordinates 
        bary2cart = T[-1 1 -1; -1 -1 1]
        # prism's S1 xy coordinates
        xy_coords_S1::Vector{T} = [-1 / 3, -1 / 3]
        # unit normal vectors to S3 in the xy plane
        normal_S31::Vector{T} = T[-1, 1] ./ T(sqrt(2))
        normal_S32::Vector{T} = T[2, 1] ./ T(sqrt(5))
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 2
                # orbit's distance^2 from prism's S1 
                dist_sqrd_S1::T = params[1]^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1)
            elseif 3 <= sym <= 4
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * [params[1] / 2, params[1] / 2, 1 - params[1]]) - xy_coords_S1
                # orbit's distance^2 from prism's S2
                dist_sqrd_S2::T = norm([x_S1, y_S1])^2
                # orbit's distance^2 from prism's S3
                sym == 4 ? dist_sqrd_S3::T = params[2]^2 : nothing
                # computing the orbit's priority 
                sym != 4 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S2) * 0.45 :
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2 * 0.45, dist_sqrd_S3]))
            elseif 5 <= sym <= 6
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * sort([params[1] / 3, params[2] / 2, 1 - (params[1] / 3) - (params[2] / 2)])) - xy_coords_S1
                # orbit's distance^2 to the vector going from S1 to the origin
                dist_sqrd_S31 = (dot([x_S1, y_S1], normal_S31))^2
                # orbit's distance^2 to the vector going from S1 to the (-1,1)
                dist_sqrd_S32 = (dot([x_S1, y_S1], normal_S32))^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S31, dist_sqrd_S32]) * 8.9)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v112!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0 && 3 <= sym <= 4
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            params[1] / 2 < 1 / 3 ? orbit_priority = 2 * (priority_strength + 1) : nothing
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end

    prioritize_sym_orbits_v111!(cub, sym, priority_strength, sym_orbit_priorities)
end

function prioritize_sym_orbits_v113!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0 && 3 <= sym <= 4
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            1 / 3 < params[1] / 2 ? orbit_priority = 2 * (priority_strength + 1) : nothing
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end

    prioritize_sym_orbits_v111!(cub, sym, priority_strength, sym_orbit_priorities)
end

function prioritize_sym_orbits_v12!(cub::Prism{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        # transformation from barycentric to cartesian coordinates 
        bary2cart = T[-1 1 -1; -1 -1 1]
        # prism's S1 xy coordinates
        xy_coords_S1::Vector{T} = [-1 / 3, -1 / 3]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit scaler/priority 
            orbit_priority::T = 1
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian/barycentric parameters
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # computing orbit priority
            if sym == 2
                # orbit's distance^2 from prism's S1 
                dist_sqrd_S1::T = params[1]^2
                # computing the orbit's priority 
                orbit_priority = 1 + (priority_strength * dist_sqrd_S1)
            elseif 3 <= sym <= 4
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * [params[1] / 2, params[1] / 2, 1 - params[1]]) - xy_coords_S1
                # orbit's distance^2 from prism's S2
                dist_sqrd_S2::T = norm([x_S1, y_S1])^2
                # orbit's distance^2 from prism's S3
                sym == 4 ? dist_sqrd_S3::T = params[2]^2 : nothing
                # computing the orbit's priority 
                sym != 4 ? orbit_priority = 1 + (priority_strength * dist_sqrd_S2) * 0.45 :
                orbit_priority = 1 + (priority_strength * minimum([dist_sqrd_S2, dist_sqrd_S3]))
            elseif 5 <= sym <= 6
                # orbit's xy coordinates relative to S1
                x_S1, y_S1 = (bary2cart * sort([params[1] / 3, params[2] / 2, 1 - (params[1] / 3) - (params[2] / 2)])) - xy_coords_S1
                # orbit's distance^2 from S1 
                dist_sqrd_S1 = norm([x_S1, y_S1])^2
                # vector from S1 to the origin 
                origin_S1 = -copy(xy_coords_S1)
                # vector from S1 to vertex 3 (-1,1)
                vertex3_S1 = [-1, 1] - xy_coords_S1
                # angle between origin_S1 and vertex3_S1
                angle_O_S1_v3 = acos(dot(origin_S1, vertex3_S1) / (norm(origin_S1) * norm(vertex3_S1)))
                # orbit's angle from prism's S4
                angle_from_S4::T = minimum(acos.([dot([x_S1, y_S1], origin_S1) / (norm([x_S1, y_S1]) * norm(origin_S1)),
                    dot([x_S1, y_S1], vertex3_S1) / (norm([x_S1, y_S1]) * norm(vertex3_S1))]))
                0.63 < angle_from_S4 ? (@show [x_S1, y_S1]) : nothing
                # orbit's "distance"^2 from prism's S5
                sym == 6 ? dist_sqrd_S5::T = params[3]^2 : nothing
                # computing the orbit's priority 
                sym != 6 ? orbit_priority = 1 + (priority_strength * (dist_sqrd_S1 + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.35 :
                orbit_priority = 1 + (priority_strength * (minimum([dist_sqrd_S1, dist_sqrd_S5]) + (angle_O_S1_v3 / 2 - angle_from_S4))) * 0.6
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

"""
### prioritize_sym_orbits_v2!
scales `sym_orbit_priorities` to prioritize the removal of S`sym` orbits closer to lower dimensional 
symmetry groups, except for S4 where orbits with an angle closer to 90 degrees are removed first

**Input**
* `cub`: symmetric cubature
* `sym`: symmetry group 
* `priority_strength`: maximum exponent (base 10) of a orbit weight scaler/priority
* `sym_orbit_priorities`: priorities of the `cub`'s S`sym` orbits

"""
function prioritize_sym_orbits_v2!(
    cub::Square{T},
    sym::Int,
    priority_strength::T,
    sym_orbit_priorities::AbstractVector{T}
) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's angle 
                angle::T = atan(params[2] / prod(params))
                # orbit priority 
                orbit_priority::T = 10^(priority_strength * (π / 2 - angle) / (π / 4))
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        else
            prioritize_sym_orbits_v1!(cub, sym, priority_strength, sym_orbit_priorities)
        end
    end
end

function prioritize_sym_orbits_v21!(
    cub::Square{T},
    sym::Int,
    priority_strength::T,
    sym_orbit_priorities::AbstractVector{T}
) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's angle 
                angle::T = atan(params[2] / prod(params))
                # orbit priority 
                orbit_priority::T = 1 + (priority_strength * (π / 2 - angle) / (π / 4))
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        else
            prioritize_sym_orbits_v11!(cub, sym, priority_strength, sym_orbit_priorities)
        end
    end
end

function prioritize_sym_orbits_v3!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit's distance from S1 
            dist_sqrd_S1::T = 0.0
            # computing orbit distance from S1
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = x^2 + y^2
            end
            # computing the orbit's cartesian priority 
            orbit_priority::T = 1 + (priority_strength * dist_sqrd_S1 / 2)
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v33!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit's distance from S1 
            dist_sqrd_S1::T = 0.0
            # computing orbit distance from S1
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = params[1]^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = x^2 + y^2
            end
            # computing the orbit's cartesian priority 
            orbit_priority::T = priority_strength - (priority_strength * dist_sqrd_S1 / 2) + 1
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v3!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # pyramid's cm 
            cm::Vector{T} = [0, 0, -0.5]
            # initializing orbit's distance from cm 
            dist_sqrd_cm::T = 0.0
            # computing orbit distance from cm
            if sym == 1
                # orbit's coordinates 
                orbit_coords = T[0, 0, 2params[1]-1]
                # updating orbit's distance^2 from cm
                dist_sqrd_cm = norm(orbit_coords .- cm)^2
            elseif sym in [2, 3]
                # orbit's coordinates 
                orbit_coords = T[params[1]*(1-params[2]), 0, 2params[2]-1]
                sym == 3 ? orbit_coords[2] = orbit_coords[1] : nothing
                # updating orbit's distance^2 from cm
                dist_sqrd_cm = norm(orbit_coords .- cm)^2
            else
                # orbit's coordinates 
                orbit_coords = T[prod(params[1:2])*(1-params[3]), params[2]*(1-params[3]), 2params[3]-1]
                # updating orbit's distance^2 from cm
                dist_sqrd_cm = norm(orbit_coords .- cm)^2
            end
            # computing the orbit's cartesian priority 
            orbit_priority::T = (priority_strength * dist_sqrd_cm / (9 / 4))
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v31!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit's cartesian priority 
            orbit_priority::T = 1
            # computing orbit's priority
            if sym == 1
                # orbit's distance^2 from top
                dist_sqrd_top = (2params[1])^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_top / 4)
            elseif sym in [2, 3]
                # orbit's xy coordinates 
                orbit_xy_coords = T[params[1]*(1-params[2]), 0]
                sym == 3 ? orbit_xy_coords[2] = orbit_xy_coords[1] : nothing
                # orbit's distance^2 from central axis
                dist_sqrd_ca = norm(orbit_xy_coords)^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_ca / 2)
            else
                # orbit's xy coordinates 
                orbit_xy_coords = T[prod(params[1:2]), params[2]] * (1 - params[3])
                # orbit's distance^2 from central axis
                dist_sqrd_ca = norm(orbit_xy_coords)^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_ca / 2)
            end

            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v32!(cub::Pyramid{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit's cartesian priority 
            orbit_priority::T = 1
            # computing orbit's priority
            if sym == 1
                # orbit's distance^2 from top
                dist_sqrd_top = (2params[1])^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_top / 4)
            elseif sym in [2, 3]
                # orbit's "xy" coordinates 
                orbit_xy_coords = T[params[1], 0]
                sym == 3 ? orbit_xy_coords[2] = orbit_xy_coords[1] : nothing
                # updating orbit's "distance^2" from central axis
                dist_sqrd_ca = norm(orbit_xy_coords)^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_ca / 2)
            else
                # orbit's "xy" coordinates 
                orbit_xy_coords = T[prod(params[1:2]), params[2]]
                # updating orbit's "distance^2" from central axis
                dist_sqrd_ca = norm(orbit_xy_coords)^2
                # updating orbit's priority
                orbit_priority = 1 + (priority_strength * dist_sqrd_ca / 2)
            end

            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v31!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's angle 
                angle::T = atan(params[2] / prod(params))
                # orbit priority 
                orbit_priority::T = priority_strength * (π / 2 - angle) / (π / 4)
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        end

        prioritize_sym_orbits_v3!(cub, sym, priority_strength, sym_orbit_priorities)
    end
end

function prioritize_sym_orbits_v32!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's x coordinate 
                x_coord::T = prod(params)
                # orbit priority 
                orbit_priority::T = priority_strength * x_coord
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        end

        prioritize_sym_orbits_v3!(cub, sym, priority_strength, sym_orbit_priorities)
    end
end

function prioritize_sym_orbits_v4!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit info
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            # getting cartesian parameter
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit's distance from S1 
            dist_sqrd_S1::T = 0.0
            # computing orbit distance from S1
            if sym in [2, 3]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = (params[1])^2
                sym == 3 ? dist_sqrd_S1 *= 2 : nothing
            elseif sym == 4
                # getting cartesian coordinates 
                x, y = [prod(params), params[2]]
                # orbit's distance^2 from square's S1
                dist_sqrd_S1 = x^2 + y^2
            end
            # computing the orbit's cartesian priority 
            orbit_priority::T = 1 + maximum([0, 2 * log2(priority_strength / cub.num_orbits)]) * (dist_sqrd_S1 / 2)
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_v41!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's angle 
                angle::T = atan(params[2] / prod(params))
                # orbit priority 
                orbit_priority::T = priority_strength * (π / 2 - angle) / (π / 4)
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        end

        prioritize_sym_orbits_v4!(cub, sym, priority_strength, sym_orbit_priorities)
    end
end

function prioritize_sym_orbits_v42!(cub::Square{T}, sym::Int, priority_strength::T, sym_orbit_priorities::AbstractVector{T}) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0.0 <= priority_strength) "priority strenght must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0
        if sym == 4
            @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
                # orbit's cartesian parameters 
                first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
                params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
                # orbit's x coordinate 
                x_coord::T = prod(params)
                # orbit priority 
                orbit_priority::T = priority_strength * x_coord
                # updating orbit's priority
                if cub.exp
                    sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
                else
                    sym_orbit_priorities[sym_orbit] *= orbit_priority
                end
            end
        end

        prioritize_sym_orbits_v4!(cub, sym, priority_strength, sym_orbit_priorities)
    end
end


function prioritize_sym_orbits_cm!(
    cub::Square{T},
    sym::Int,
    priority_strength::T,
    sym_orbit_priorities::AbstractVector{T}
) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0 <= priority_strength) "priority strength must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0 || sym == 1
        # S2, S3, and S4 symmetry groups center of mass
        cm_S2::Vector{T} = [0.0, 0.5]
        cm_S3::Vector{T} = [0.5, 0.5]
        cm_S4::Vector{T} = [1 / 3, 2 / 3]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit's cartesian parameters 
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit priority
            orbit_priority::T = 1.0
            if 2 <= sym <= 3
                #  orbit coordinates
                orbit_coord = T[0.0, params[1]]
                sym == 3 ? orbit_coord[1] = params[1] : nothing
                # updating orbit priority 
                sym == 2 ? orbit_priority += priority_strength * norm(cm_S2 .- orbit_coord)^2 / (1 / 4) :
                orbit_priority += priority_strength * norm(cm_S3 .- orbit_coord)^2 / (1 / 2)
            end
            if sym == 4
                #  orbit coordinates
                orbit_coord = T[prod(params), params[2]]
                # updating orbit priority 
                orbit_priority += priority_strength * norm(cm_S4 .- orbit_coord)^2 / (5 / 9)
            end
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_cm_rev!(
    cub::Square{T},
    sym::Int,
    priority_strength::T,
    sym_orbit_priorities::AbstractVector{T}
) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0 <= priority_strength) "priority strength must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0 || sym == 1
        # S2, S3, and S4 symmetry groups center of mass
        cm_S2::Vector{T} = [0.0, 0.5]
        cm_S3::Vector{T} = [0.5, 0.5]
        cm_S4::Vector{T} = [1 / 3, 2 / 3]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit's cartesian parameters 
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit priority
            orbit_priority::T = 1.0
            if 2 <= sym <= 3
                #  orbit coordinates
                orbit_coord = T[0.0, params[1]]
                sym == 3 ? orbit_coord[1] = params[1] : nothing
                # updating orbit priority 
                sym == 2 ? orbit_priority += priority_strength * norm(cm_S2 .- orbit_coord)^2 / (1 / 4) :
                orbit_priority += priority_strength * norm(cm_S3 .- orbit_coord)^2 / (1 / 2)
            end
            if sym == 4
                #  orbit coordinates
                orbit_coord = T[prod(params), params[2]]
                # updating orbit priority 
                orbit_priority += priority_strength * norm(cm_S4 .- orbit_coord)^2 / (5 / 9)
            end
            orbit_priority = priority_strength - orbit_priority + 1
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
end

function prioritize_sym_orbits_cm_rev1!(
    cub::Square{T},
    sym::Int,
    priority_strength::T,
    sym_orbit_priorities::AbstractVector{T}
) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (0 <= priority_strength) "priority strength must be non negative"
    @assert (length(sym_orbit_priorities) == cub.num_sym_orbits[sym]) "there must be as many orbits priorities as there are orbits in the symmetry group"

    if priority_strength != 0.0 || sym == 1
        # S2, S3, and S4 symmetry groups center of mass
        cm_S2::Vector{T} = [0.0, 0.5]
        cm_S3::Vector{T} = [0.5, 0.5]
        cm_S4::Vector{T} = [5 / 9, 7 / 9]
        @threads for sym_orbit = 1:cub.num_sym_orbits[sym]
            # orbit's cartesian parameters 
            first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
            params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)
            # initializing orbit priority
            orbit_priority::T = 1.0
            if 2 <= sym <= 3
                #  orbit coordinates
                orbit_coord = T[0.0, params[1]]
                sym == 3 ? orbit_coord[1] = params[1] : nothing
                # updating orbit priority 
                sym == 2 ? orbit_priority += priority_strength * norm(cm_S2 .- orbit_coord)^2 / (1 / 4) :
                orbit_priority += priority_strength * norm(cm_S3 .- orbit_coord)^2 / (1 / 2)
            end
            if sym == 4
                #  orbit coordinates
                orbit_coord = T[prod(params), params[2]]
                # updating orbit priority 
                orbit_priority += priority_strength * norm(cm_S4 .- orbit_coord)^2 / (74 / 81)
            end
            orbit_priority = priority_strength - orbit_priority + 1
            # updating orbit's priority
            if cub.exp
                sym_orbit_priorities[sym_orbit] += inverse_cartesian_weight(cub.exp, orbit_priority; exp_trans_param=cub.exp_trans_param)
            else
                sym_orbit_priorities[sym_orbit] *= orbit_priority
            end
        end
    end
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
### prioritize_orbits
returns elimination priorities for `cub`'s orbits within symmetry groups in `syms` 

**Input**
* `cub`: symmetry cubature
* `syms`: target symmetry groups
* `pioritize_small_weights`: indicate whether to prioritize orbits with smaller weights
* `sym_priorities`: vector of numbers indicating the priority of each sym in `syms`
* `within_sym_prioritization`: function establishing priorities whithin symmetry groups
* `within_sym_priority_strength`: sets how prioritization the range of priorities within symmetry groups

**Output**
* `orbit_priorities`: orbit elimination priorities for orbits within symmetry groups in `syms`

"""
function prioritize_orbits(
    cub::SymmetricCubature{T},
    syms::Vector{Int},
    prioriotize_small_weights::Bool,
    sym_priorities::Vector{T},
    within_sym_prioritization::Function,
    within_sym_priority_strength::T
) where {T}
    @assert (length(syms) == length(sym_priorities)) "there must be many sym priorities as there are syms"

    # initializing priorities 
    orbit_priorities = ones(T, sum(cub.num_sym_orbits[syms]))
    # updating priorities
    for i in eachindex(syms)
        sym = syms[i]
        # sym orbit indices 
        first_sym_orbit_idx = sum(cub.num_sym_orbits[1:sym-1]) + 1
        last_sym_orbit_idx = sum(cub.num_sym_orbits[1:sym])
        # priority indices 
        first_priority_idx = sum(cub.num_sym_orbits[syms[1:i-1]]) + 1
        last_priority_idx = sum(cub.num_sym_orbits[syms[1:i]])
        # prioritizing small weights
        prioriotize_small_weights ?
        orbit_priorities[first_priority_idx:last_priority_idx] .= cub.orbit_weights[first_sym_orbit_idx:last_sym_orbit_idx] :
        nothing
        # prioritizing symmetry groups
        if cub.exp
            1 < sym_priorities[i] ?
            orbit_priorities[first_priority_idx:last_priority_idx] .+= inverse_cartesian_weight(cub.exp, sym_priorities[i]; exp_trans_param=cub.exp_trans_param) :
            nothing
        else
            1 < sym_priorities[i] ? orbit_priorities[first_priority_idx:last_priority_idx] *= sym_priorities[i] : nothing
        end
        # prioritizing within symmetry groups
        within_sym_prioritization(cub, sym, within_sym_priority_strength, @view orbit_priorities[first_priority_idx:last_priority_idx])
    end

    return orbit_priorities
end

"""
### sub_orbit_info
takes an orbit index from the sub cubature of `cub` constrained to the symmetry groups in `syms`, 
and returns its symmetry group and and local orbit index

**Input**
* `cub`: symmetric cubatures 
* `syms`: symmetry groups making up the sub cubature 
* `sub_orbit`: orbit index in the sub cubature of `cub` constrained to `syms`

**Output**
* `sym`: sub orbit's symmetry group
* `sym_orbit`: sub orbits' index within its symmetry group

"""
function sub_orbit_info(cub::SymmetricCubature{T}, syms::Vector{Int}, sub_orbit::Int) where {T}
    for sym in syms
        @assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group in syms"
    end
    @assert (1 <= sub_orbit <= sum(cub.num_sym_orbits[syms])) "invalid sub orbit"

    # initializing sub orbit info 
    sym::Int = 0
    sym_orbit::Int = 0

    # updating sub orbit's info 
    for i in eachindex(syms)
        if sub_orbit <= sum(cub.num_sym_orbits[syms[1:i]])
            sym = syms[i]
            sym_orbit = sub_orbit - sum(cub.num_sym_orbits[syms[1:i-1]])
            return sym, sym_orbit
        end
    end

end

"""
Cubaturemanipulation.calc_iter

**Input**
* `num_vars`: number of variables
* `max_iter`: maximum number of iterations 

**Output**
* `iter`: number of iterations for given number of variables

"""
function calc_iter(num_vars::Int; max_iter::Int=500)
    @assert (0 < num_vars && 0 < max_iter) "number of variables and maximum iterations must be positive"

    iter = min_iter = 50

    min_var = 35
    max_var = 550

    if min_var <= num_vars <= max_var
        iter = ((max_iter - min_iter) * (num_vars - min_var) ÷ (max_var - min_var)) + min_iter
    end

    max_var < num_vars ? iter = max_iter : nothing

    return iter
end

"""
switch_parameterization!
changes the parameterization of cubature `cub` from cartesian/exponential to exponential/cartesian

**Input**
* `cub`: symmetric cubature

"""
function switch_parameterization!(cub::SymmetricCubature{T}) where {T<:Number}
    # cubature has exponential parameterization
    if cub.exp
        # updating weights 
        @threads for i = 1:cub.num_orbits
            cub.orbit_weights[i] = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
        end
        # updating parameters 
        @threads for i = 1:cub.num_params
            cub.params[i] = cartesian_param(cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
            # adjusting parameter if too close to boundary
            # cub.params[i] *= 1 + (0.5 - cub.params[i])/100
            cub.params[i] <= T(MARGIN) * machine_precision(T) ? cub.params[i] = T(MARGIN + 1) * machine_precision(T) : nothing
            T(1) - T(MARGIN) * machine_precision(T) <= cub.params[i] ? cub.params[i] = T(1) - T(MARGIN + 1) * machine_precision(T) : nothing
        end
    end
    # cubature has cartesian parameterization
    if !cub.exp
        # updating weights 
        @threads for i = 1:cub.num_orbits
            cub.orbit_weights[i] = inverse_cartesian_weight(!cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
        end
        # updating parameters 
        @threads for i = 1:cub.num_params
            cub.params[i] = inverse_cartesian_param(!cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
        end
    end

    # updating parameterization indicator
    cub.exp = !cub.exp
end

"""
### remove_orbits!
removes as many orbits as possible from `cub`'s symmetry groups in `syms` according to the strategy
(orbit prioritization) and amount of effort (number of iterations) specified by the parameters while
the cubature being of at least degree `degree`; returns the number of lma iterations it took to 
obtain the final cubature

**Input**
* `cub`: a symmetric cubature 
* `degree`: cubature degree
* `syms`: symmetry groups where to remove the orbits from  
* `sym_priorities`: a vector where entry i corresponds to the priority of symmetry group `syms`[i]
* `sym_orbits_prioritization`: function for prioritizing orbits within a symmetry group
* `sym_orbits_priority_strength`: indicates the strenght of prioritization whithin the symmetry groups
* `prioriotize_small_weights`: indicates whether to prioritize small weights
* `skippable_syms`: contains bundles of  symmetry groups to skip once fully explored
* `tol`: lma convergence tolerance
* `max_iter`: maximum number of lma iterations to spend on the removal of an orbit
* `conv_check_freq`: number of iterations after which we check lma convergence rate 
* `conv_check_slope`: 
* `hist`: indicates whether to print a summary of the elimination process
* `verbose`: indicates whether to print details about elimination process as it happens 

**Output
* `total_iter`: the number of lma iterations it took to obtain final cubature 

"""
function remove_orbits!(
    cub::SymmetricCubature{T},
    degree::Int,
    syms::Vector{Int},
    sym_priorities::Vector{T},
    within_sym_prioritization::Function;
    within_sym_prioritization_strength::T=1.5,
    prioriotize_small_weights::Bool=true,
    skippable_syms::Vector{Vector{Int}}=[Int[]],
    tol::T=100 * machine_precision(T),
    max_iter::Int=1000,
    conv_check_freq::Int=100,
    conv_check_slope::T=0.5,
    hist::Bool=true,
    verbose::Bool=false
) where {T}

    @assert (length(sym_priorities) == length(syms)) "syms and sym_priorities arguments must have the same length"
    for i in eachindex(syms)
        @assert (1 <= syms[i] <= length(cub.num_sym_orbits)) "there is an invalid symmetry group in syms argument"
    end
    for sym_bundle in skippable_syms
        for sym in sym_bundle
            @assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group in skippable symmetries"
        end
    end
    @assert (0 <= conv_check_slope) "convergence frequence check slope must be non negative"

    # logging process
    hist ? println("degree $degree: removing from groups $syms with initial number of nodes = $(cub.num_nodes)") : nothing

    # initializing the total number of iterations
    total_iter::Int = 0

    # initializing the number of explored orbits 
    num_explored_sym_orbits::Vector{Int} = zeros(Int, length(cub.num_sym_orbits))
    # computing orbit prioritization
    orbit_priorities = prioritize_orbits(cub, syms, prioriotize_small_weights, sym_priorities, within_sym_prioritization,
        within_sym_prioritization_strength)

    # removing orbits 
    while sum(num_explored_sym_orbits) < sum(cub.num_sym_orbits[syms]) && 1 < cub.num_orbits
        # finding the orbit to remove 
        sym, sym_orbit = sub_orbit_info(cub, syms, partialsortperm(orbit_priorities, sum(num_explored_sym_orbits) + 1))
        # orbit's params, for verbose purposes 
        # first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit) 
        # params = cub.params[first_param_idx:last_param_idx]
        # logging process
        verbose ? print("\tsym = $sym => exp = $(cub.exp), ") : nothing
        # removing the orbit
        cub_copy = deepcopy(cub)
        remove_orbit!(cub_copy, sym, sym_orbit)
        # rearranging orbits and weights 
        iter, res, inversion_error = levenberg_marquardt!(cub_copy, degree; tol=tol, max_iter=max_iter,
            conv_check_freq=conv_check_freq + Int(floor(conv_check_slope * (cub_copy.num_params + cub_copy.num_orbits))),
            hist=verbose, verbose=false)
        # updatin the number of iterations
        total_iter += iter
        # switching parameterization if inversion error occurs
        if inversion_error && cub_copy.exp == true
            # switching parameterization
            switch_parameterization!(cub_copy)
            # logging process
            verbose ? print("\t\t   exp = $(cub_copy.exp), ") : nothing
            # rearranging orbits and weights 
            iter, res, inversion_error = levenberg_marquardt!(cub_copy, degree; tol=tol, max_iter=max_iter - iter,
                conv_check_freq=conv_check_freq + Int(floor(conv_check_slope * (cub_copy.num_params + cub_copy.num_orbits))),
                hist=verbose, verbose=false)
            # updatin the number of iterations
            total_iter += iter
            # switching parameterization
            switch_parameterization!(cub_copy)
        end

        if res < tol
            # updating cubature
            cub.num_orbits = cub_copy.num_orbits
            cub.num_sym_orbits = cub_copy.num_sym_orbits
            cub.num_nodes = cub_copy.num_nodes
            cub.num_params = cub_copy.num_params
            cub.params = cub_copy.params
            cub.orbit_weights = cub_copy.orbit_weights
            # logging process
            verbose ? println("number of nodes = $(cub.num_nodes)") : nothing
            # resetting the number of explored orbits 
            num_explored_sym_orbits = zeros(Int, length(cub.num_sym_orbits))
            # updating priorities 
            orbit_priorities = prioritize_orbits(cub, syms, prioriotize_small_weights, sym_priorities, within_sym_prioritization,
                within_sym_prioritization_strength)
        else
            # updating the number of explored orbits 
            num_explored_sym_orbits[sym] += 1
            # removing fully explored skippable syms 
            for sym_bundle in skippable_syms
                if sym in sym_bundle && sum(num_explored_sym_orbits[sym_bundle]) == sum(cub.num_sym_orbits[sym_bundle])
                    # removing fully explored symmetry groups from syms and their priorities
                    sym_idx::Int8 = 1
                    while sym_idx <= length(syms)
                        syms[sym_idx] in sym_bundle ? (deleteat!(sym_priorities, sym_idx); deleteat!(syms, sym_idx)) : sym_idx += 1
                    end
                    # updating the number of explored orbits
                    num_explored_sym_orbits[sym_bundle] .= 0
                    # updating priorities 
                    orbit_priorities = prioritize_orbits(cub, syms, prioriotize_small_weights, sym_priorities,
                        within_sym_prioritization, within_sym_prioritization_strength)
                end
            end
        end
    end

    hist ? println("degree $degree: final number of nodes = $(cub.num_nodes), after $total_iter iterations") : nothing

    return total_iter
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
        params[i] = (T(1.0) - 2 * T(MARGIN + 1) * machine_precision(T)) * rand(T) + T(MARGIN + 1) * machine_precision(T)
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
        params[i] = (T(1.0) - 2 * T(MARGIN + 1) * machine_precision(T)) * rand(T) + T(MARGIN + 1) * machine_precision(T)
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
        params[i] = (T(1.0) - 2 * T(MARGIN + 1) * machine_precision(T)) * rand(T) + T(MARGIN + 1) * machine_precision(T)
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
        params[i] = (T(1.0) - 2 * T(MARGIN + 1) * machine_precision(T)) * rand(T) + T(MARGIN + 1) * machine_precision(T)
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
function add_orbit!(cub::Square{T}, sym::Int, params::Array{T,1}, weight::T) where {T}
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

function add_orbit!(cub::Cube{T}, sym::Int, params::Array{T,1}, weight::T) where {T}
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

function add_orbit!(cub::Pyramid{T}, sym::Int, params::Array{T,1}, weight::T) where {T}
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

function add_orbit!(cub::Prism{T}, sym::Int, params::Array{T,1}, weight::T) where {T}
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


"""
### collapse_orbit


**Input**
* `cub`: symmetric cubature 
* `sym`: orbit's symmetry group
* `sym_orbit`: orbit's local index
* `threshold`: determines eligible symmetry groups for collapse

**Output**
* `collapse_syms`: symmetry groups eligible for collapse
* `collapse_params`: parameters of collapsed orbits 
* `collapse_weights`: weights of collapsed weights

"""
function collapse_orbit(cub::Square{T}, sym::Int, sym_orbit::Int, threshold::T) where {T}
    @assert (1 <= sym <= NUM_SYM_SQR) "invalid symmetry group"
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "invalid symmetry group orbit"
    @assert (0 <= threshold) "threshold must be non negative"

    # Initializing collapse info
    collapse_syms = Vector{Int}()
    collapse_params = Vector{Vector{T}}()

    # orbit info
    orbit = brief_orbit_info(cub, sym, sym_orbit)
    weight = cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
    params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)

    if 2 <= sym <= 3 && cub.num_sym_orbits[1] == 0
        if params[1] < threshold
            # adding collapse info for S1
            push!(collapse_syms, 1)
            push!(collapse_params, Vector{T}())
        end
    end
    if sym == 4
        if params[end] - prod(params) < threshold
            # adding collapse info for S3
            push!(collapse_syms, 3)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
        if prod(params) < threshold
            # adding collapse info for S2
            push!(collapse_syms, 2)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(prod(params) + params[end]) / 2]; exp_trans_param=cub.exp_trans_param))
        end
    end

    # collapse weights 
    collapse_weights = zeros(T, length(collapse_syms))
    for i in eachindex(collapse_weights)
        new_weight = (NUM_SYM_ORBIT_NODES_SQR[sym] / NUM_SYM_ORBIT_NODES_SQR[collapse_syms[i]]) * weight
        collapse_weights[i] = inverse_cartesian_weight(cub.exp, new_weight; exp_trans_param=cub.exp_trans_param)
    end

    return collapse_syms, collapse_params, collapse_weights
end

function collapse_orbit(cub::Cube{T}, sym::Int, sym_orbit::Int, threshold::T) where {T}
    @assert (1 <= sym <= NUM_SYM_CUBE) "invalid symmetry group"
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "invalid symmetry group orbit"
    @assert (0 <= threshold) "threshold must be non negative"

    # Initializing collapse info
    collapse_syms = Vector{Int}()
    collapse_params = Vector{Vector{T}}()

    # orbit info
    orbit = brief_orbit_info(cub, sym, sym_orbit)
    weight = cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
    params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)

    if 2 <= sym <= 4 && cub.num_sym_orbits[1] == 0
        if params[1] < threshold
            # adding collapse info for S1
            push!(collapse_syms, 1)
            push!(collapse_params, Vector{T}())
        end
    end
    if sym == 5
        if prod(params) < threshold
            # adding collapse info for S2
            push!(collapse_syms, 2)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
        if params[end] - prod(params) < threshold
            # adding collapse info for S4
            push!(collapse_syms, 4)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(prod(params) + params[2]) / 2]; exp_trans_param=cub.exp_trans_param))
        end
    end
    if sym == 6
        if params[1] < params[2] && params[1] < threshold
            # adding collapse info for S2
            push!(collapse_syms, 2)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
        if abs(params[1] - params[2]) < threshold
            # adding collapse info for S3
            push!(collapse_syms, 3)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(params[1] + params[2]) / 2]; exp_trans_param=cub.exp_trans_param))
        end
        if params[2] < params[1] && params[2] < threshold
            # adding collapse info for S4
            push!(collapse_syms, 4)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, sort(params)[2:end]; exp_trans_param=cub.exp_trans_param))
        end
    end
    if sym == 7
        if prod(params[2:end]) - prod(params) < threshold
            # adding collapse info for S6
            push!(collapse_syms, 6)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(prod(params) + prod(params[2:end])) / 2, params[end]]; exp_trans_param=cub.exp_trans_param))
        end
        if params[end] - prod(params[2:end]) < threshold
            # adding collapse info for S6
            push!(collapse_syms, 6)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(prod(params[2:end]) + params[end]) / 2, prod(params)]; exp_trans_param=cub.exp_trans_param))
        end
        if params[1] < threshold
            # adding collapse info for S5
            push!(collapse_syms, 5)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
    end

    # collapse weights 
    collapse_weights = ones(T, length(collapse_syms))
    for i in eachindex(collapse_weights)
        new_weight = (NUM_SYM_ORBIT_NODES_CUBE[sym] / NUM_SYM_ORBIT_NODES_CUBE[collapse_syms[i]]) * weight
        collapse_weights[i] = inverse_cartesian_weight(cub.exp, new_weight; exp_trans_param=cub.exp_trans_param)
    end

    return collapse_syms, collapse_params, collapse_weights
end

function collapse_orbit(cub::Pyramid{T}, sym::Int, sym_orbit::Int, threshold::T) where {T}
    @assert (1 <= sym <= NUM_SYM_PYR) "invalid symmetry group"
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "invalid symmetry group orbit"
    @assert (0 <= threshold) "threshold must be non negative"

    # Initializing collapse info
    collapse_syms = Vector{Int}()
    collapse_params = Vector{Vector{T}}()

    # orbit info
    orbit = brief_orbit_info(cub, sym, sym_orbit)
    weight = cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
    params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)

    if 2 <= sym <= 3
        if params[1] * (1 - params[end]) < threshold
            # adding collapse info for S1
            push!(collapse_syms, 1)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
    end
    if sym == 4
        if (params[2] - prod(params[1:2])) * (1 - params[end]) < threshold
            # adding collapse info for S3
            push!(collapse_syms, 3)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, [(params[2] + prod(params[1:2])) / 2, params[end]]; exp_trans_param=cub.exp_trans_param))
        end
        if prod(params[1:2]) * (1 - params[end]) < threshold
            # adding collapse info for S2
            push!(collapse_syms, 2)
            push!(collapse_params,
                inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
        end
    end

    # collapse weights 
    collapse_weights = ones(T, length(collapse_syms))
    for i in eachindex(collapse_weights)
        new_weight = (NUM_SYM_ORBIT_NODES_PYR[sym] / NUM_SYM_ORBIT_NODES_PYR[collapse_syms[i]]) * weight
        collapse_weights[i] = inverse_cartesian_weight(cub.exp, new_weight; exp_trans_param=cub.exp_trans_param)
    end

    return collapse_syms, collapse_params, collapse_weights
end

function collapse_orbit(cub::Prism{T}, sym::Int, sym_orbit::Int, threshold::T) where {T}
    @assert (1 <= sym <= NUM_SYM_PRI) "invalid symmetry group"
    @assert (1 <= sym_orbit <= cub.num_sym_orbits[sym]) "invalid symmetry group orbit"
    @assert (0 <= threshold) "threshold must be non negative"

    # Initializing collapse info
    collapse_syms = Vector{Int}()
    collapse_params = Vector{Vector{T}}()

    # orbit info
    orbit = brief_orbit_info(cub, sym, sym_orbit)
    weight = cartesian_weight(cub.exp, cub.orbit_weights[orbit]; exp_trans_param=cub.exp_trans_param)
    first_param_idx, last_param_idx, _, _ = orbit_info(cub, sym, sym_orbit)
    params = cartesian_param.(cub.exp, cub.params[first_param_idx:last_param_idx]; exp_trans_param=cub.exp_trans_param)

    if sym == 2
        if params[1] < threshold && cub.num_sym_orbits[1] == 0
            # adding collapse info for S1
            push!(collapse_syms, 1)
            push!(collapse_params, Vector{T}())
        end
    elseif sym == 3
        if abs(params[1] / 2 - 1 / 3) < threshold && cub.num_sym_orbits[1] == 0
            # adding collapse info for S1
            push!(collapse_syms, 1)
            push!(collapse_params, Vector{T}())
        end
    elseif sym == 4
        if abs(params[1] / 2 - 1 / 3) < threshold
            # adding collapse info for S2
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, params[2:end]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 2)
            catch e
                @show e
            end
        end
        if params[2] < threshold
            # adding collapse info for S3
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, params[1:1]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 3)
            catch e
                @show e
            end
        end
    elseif sym == 5
        # orbit's barycentric coordinates on the xy plane
        bary_coords = sort(T[params[1]/3, params[2]/2, 1-(params[1]/3)-(params[2]/2)])

        if bary_coords[2] - bary_coords[1] < threshold
            # adding collapse info for S3
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, [sum(bary_coords[1:2])]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 3)
            catch e
                @show e
            end
        end
        if bary_coords[3] - bary_coords[2] < threshold
            # adding collapse info for S3
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, [sum(bary_coords[2:end])]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 3)
            catch e
                @show e
            end
        end
    elseif sym == 6
        # orbit's barycentric coordinates on the xy plane
        bary_coords = sort(T[params[1]/3, params[2]/2, 1-params[1]/3-params[2]/2])

        if bary_coords[2] - bary_coords[1] < threshold
            # adding collapse info for S4
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, [sum(bary_coords[1:2]), params[end]]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 4)
            catch e
                @show e
            end
        end
        if bary_coords[3] - bary_coords[2] < threshold
            # adding collapse info for S4
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, [sum(bary_coords[2:3]), params[end]]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 4)
            catch e
                @show e
            end
        end
        if params[end] < threshold
            # adding collapse info for S5
            try
                push!(collapse_params,
                    inverse_cartesian_param.(cub.exp, params[1:2]; exp_trans_param=cub.exp_trans_param))
                push!(collapse_syms, 5)
            catch e
                @show e
            end
        end
    end

    # collapse weights 
    collapse_weights = ones(T, length(collapse_syms))
    for i in eachindex(collapse_weights)
        new_weight = (NUM_SYM_ORBIT_NODES_PRI[sym] / NUM_SYM_ORBIT_NODES_PRI[collapse_syms[i]]) * weight
        collapse_weights[i] = inverse_cartesian_weight(cub.exp, new_weight; exp_trans_param=cub.exp_trans_param)
    end

    return collapse_syms, collapse_params, collapse_weights
end


"""
### CubatureManipulation.collapse_sym_orbits!
attempts to collapse each orbit of `cub` in the `sym` symmetry group and updates `cub`
whenever a collapse is successful (converges)

**Input**
* `cub`: symmetric cubature
* `degree`: cubature degree
* `sym`: symmetry group of orbit 
* `threshold`: indicates when to collpse
* `tol`: cubature convergence tolerance
* `max_iter`: maximum number of lma iterations to spend on the collapse of an orbit
* `conv_check_freq`: number of iterations after which we check lma convergence rate
* `hist`: indicates whether to print a summary of the collapse process
* `verbose`: indicates whether to print details about collapse process as it happens

"""
function collapse_sym_orbits!(
    cub::SymmetricCubature{T},
    degree::Int,
    sym;
    threshold::T=1e-1,
    tol::T=100 * machine_precision(T),
    max_iter::Int=500,
    conv_check_freq::Int=50,
    hist::Bool=true,
    verbose::Bool=false
) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (1 <= sym <= length(cub.num_sym_orbits)) "invalid symmetry group"
    @assert (0 <= tol) "tolerance must be non negative"

    # documenting collapse 
    hist ? println("pre-collapse of S$sym: $(cub.num_nodes) nodes") : nothing

    # number of lma iterations 
    num_iter = 0

    sym_orbit = 1
    while sym_orbit <= cub.num_sym_orbits[sym]
        # recording current number of nodes
        num_nodes = cub.num_nodes
        # candidate collapse orbits
        syms, collapse_params, collapse_weights = collapse_orbit(cub, sym, sym_orbit, threshold)
        # documenting collapse
        0 < length(syms) && verbose ? print("\tsym_orbit = $sym_orbit: ") : nothing
        # attempting collapse
        for i in eachindex(syms)
            # making a copy of the cubature with the current orbit removed
            cub_copy = deepcopy(cub)
            remove_orbit!(cub_copy, sym, sym_orbit)
            # documenting collapse
            1 < i && verbose ? print("\t\t       ") : nothing
            verbose ? print("-> S$(syms[i]), ") : nothing
            # adding collapse orbit
            add_orbit!(cub_copy, syms[i], collapse_params[i], collapse_weights[i])
            # optimizing
            iter, res, inversion_error = levenberg_marquardt!(cub_copy, degree; tol=tol, max_iter=max_iter,
                conv_check_freq=conv_check_freq, hist=verbose, verbose=false)
            num_iter += iter

            if inversion_error && cub_copy.exp == true
                # switching parameterization
                switch_parameterization!(cub_copy)
                # logging process
                verbose ? print("\t\t\t\t") : nothing
                # rearranging orbits and weights 
                iter, res, inversion_error = levenberg_marquardt!(cub_copy, degree; tol=tol, max_iter=max_iter - iter,
                    conv_check_freq=conv_check_freq, hist=verbose, verbose=false)
                # updatin the number of iterations
                num_iter += iter
                # switching parameterization
                switch_parameterization!(cub_copy)
            end

            if res < tol
                # updating cubature
                cub.num_orbits = cub_copy.num_orbits
                cub.num_sym_orbits = cub_copy.num_sym_orbits
                cub.num_nodes = cub_copy.num_nodes
                cub.num_params = cub_copy.num_params
                cub.params = cub_copy.params
                cub.orbit_weights = cub_copy.orbit_weights
                # documenting collapse 
                verbose ? println("num_nodes = $(cub.num_nodes) ⬇️") : nothing

                break
            end

        end

        # moving on to the next orbit
        cub.num_nodes < num_nodes ? sym_orbit = 1 : sym_orbit += 1
    end

    hist ? println("post-collapse of S$sym: $(cub.num_nodes) nodes after $num_iter lma iterations") : nothing
    return num_iter
end

end