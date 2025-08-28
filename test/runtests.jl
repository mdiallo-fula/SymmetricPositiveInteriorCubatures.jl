using SymmetricPositiveInteriorCubatures
using Test

T = Float64 
tol = 100*eps(typeof(real(zero(T))))

num_sym_orbits = [1, 0, 0, 0] 
cub_sqr = Square{T}(num_sym_orbits=num_sym_orbits, exp=false)

@testset "SymmetricPositiveInteriorCubatures.jl" begin
    # Write your tests here.
    @test cub_sqr.num_sym_orbits == num_sym_orbits
    @test test_domain(cub_sqr) == true
    @test test_accuracy(cub_sqr, 1, tol) == false
    levenberg_marquardt!(cub_sqr, 1)
    @test test_accuracy(cub_sqr, 1, tol) == true

end
