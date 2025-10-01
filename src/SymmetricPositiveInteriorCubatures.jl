module SymmetricPositiveInteriorCubatures

include("symmetriccubatures.jl")
using .SymmetricCubatures 
export SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights, set_weights!, 
       set_parameters!, orbit_info, brief_orbit_info, machine_precision

include("cubaturetesting.jl")
using .CubatureTesting
export test_domain, test_accuracy

include("cubaturesolver.jl")
using .CubatureSolver
export levenberg_marquardt!

include("cubaturefiling.jl")
using .CubatureFiling
export compact_file, expanded_file, get_cubature_sqr, get_cubature_cube, get_cubature_pyr, get_cubature_pri,
       global_benchmark_file, local_benchmark_file, get_cubature_tri, get_cubature_tet

include("cubaturemanipulation.jl")
using .CubatureManipulation
export scale_weights, remove_orbit!, make_rand_orbit, add_orbit!, prioritize_sym_orbits_v1!, remove_orbits!,
       prioritize_sym_orbits_v2!, prioritize_sym_orbits_v11!, prioritize_sym_orbits_v21!

include("initialguesses.jl")
using .InitialGuesses
export tensor_cubature_sqr, tensor_cubature_cube, tensor_cubature_pyr, tensor_cubature_pri, add_tet_orbits_v2!,
       add_tri_orbits_v2!, geometric_cubature_pyr, tensor_cubature_tri

end