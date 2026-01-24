module SymmetricPositiveInteriorCubatures

include("symmetriccubatures.jl")
using .SymmetricCubatures
export SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights, set_weights!,
    set_parameters!, orbit_info, brief_orbit_info, machine_precision, MARGIN

include("cubaturetesting.jl")
using .CubatureTesting
export test_domain, test_accuracy, integral_mesh_element, integral_mesh, approximate_integral

include("cubaturesolver.jl")
using .CubatureSolver
export levenberg_marquardt!

include("cubaturefiling.jl")
using .CubatureFiling
export compact_file, expanded_file, get_cubature_sqr, get_cubature_cube, get_cubature_pyr, get_cubature_pri,
    global_benchmark_file, local_benchmark_file, get_cubature_tri, get_cubature_tet, get_cubature_sqr_wv,
    get_cubature_cube_js, get_cubature_pri_js, get_cubature_pyr_js

include("cubaturemanipulation.jl")
using .CubatureManipulation
export scale_weights, remove_orbit!, make_rand_orbit, add_orbit!, prioritize_sym_orbits_v1!, remove_orbits!,
    prioritize_sym_orbits_v2!, prioritize_sym_orbits_v11!, prioritize_sym_orbits_v21!, prioritize_sym_orbits_v3!,
    prioritize_sym_orbits_v31!, prioritize_sym_orbits_v32!, prioritize_sym_orbits_v4!, prioritize_sym_orbits_v41!,
    prioritize_sym_orbits_v42!, prioritize_sym_orbits_v12!, prioritize_sym_orbits_v110!, prioritize_sym_orbits_v111!,
    prioritize_sym_orbits_v112!, prioritize_sym_orbits_v33!, prioritize_sym_orbits_cm!, prioritize_sym_orbits_cm_rev!,
    prioritize_sym_orbits_cm_rev1!, collapse_orbit, collapse_sym_orbits!, prioritize_sym_orbits_v113!

include("initialguesses.jl")
using .InitialGuesses
export tensor_cubature_sqr, tensor_cubature_cube, tensor_cubature_pyr, tensor_cubature_pri, add_tet_orbits!,
    add_tri_orbits!, tensor_cubature_tri, geometric_cubature_pyr_v1, geometric_cubature_pyr_v2

end