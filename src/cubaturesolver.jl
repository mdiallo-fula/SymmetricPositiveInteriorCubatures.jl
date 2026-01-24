module CubatureSolver

export levenberg_marquardt!

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights, calc_jacobian,
    set_parameters!, set_weights!, machine_precision, MARGIN
using ..CubatureTesting
using Base.Threads

import SummationByParts.OrthoPoly: jacobipoly, diffjacobipoly
import LinearAlgebra: Diagonal, diagm, norm, diag, pinv

"""
### CubatureSolver.legendre_poly{T}
returns the values of the legendre polynomial of degree `N` when evaluated at `x`

**Input**
* `x`: points where to evaluate the legendre polynomial 
* `N`: degree of the legendre polynomial 

**Output**
* Array{T}: values of the legendre polynomial evaluated at `x`

"""
function legendre_poly(x::Array{T}, N::Int) where {T<:Number}
    @assert (0 <= N) "polynomial degree must be non-negative"

    return jacobipoly(x, T(0.0), T(0.0), N)
end

"""
### CubatureSolver.diff_legendre_poly{T}
returns the values of the derivative of the legendre polynomial of degree `N` when evaluated at `x`

**Input**
* `x`: points where to evaluate the derivative of the legendre polynomial 
* `N`: degree of the legendre polynomial 

**Output**
* Array{T}: values of the derivative of the legendre polynomial evaluated at `x`

"""
function diff_legendre_poly(x::Array{T}, N::Int) where {T<:Number}
    @assert (0 <= N) "polynomial degree must be non-negative"

    return diffjacobipoly(x, T(0.0), T(0.0), N)
end

########## Square

"""
### CubatureSolver.ψ_square{T}
returns the value of the degree `i`+`j` polynomial from an orthogonal basis (see Witherden) of polynomials 
of degree at least `i`+`j` on the square

**Input**
* `nodes`: a 2xN array of nodes where N is the number of nodes
* `i`, `j`: `i`+`j` is the degree of the polynomial

**Output**
* Array{T, 1}: the values of the polynomial at `nodes`

"""
function ψ_square(nodes::Array{T}, i::Int, j::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j) "i and j must be non-negative"
    @assert (size(nodes, 1) == 2) "number of rows of nodes array must be 2, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]

    return legendre_poly(x, i) .* legendre_poly(y, j)
end

"""
### CubatureSolver.∇ψ_square{T}
returns the values of the gradient of ψ_square at `nodes` 

**Input**
* `nodes`: a 2xN array of nodes where N is the number of nodes
* `i`, `j`: `i`+`j` is the degree of the polynomial

**Output**
* `dψdx`, `dψdy`: values of the gradient of ψ_square at `nodes` 

"""
function ∇ψ_square(nodes::Array{T}, i::Int, j::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j) "i and j must be non-negative"
    @assert (size(nodes, 1) == 2) "number of rows of nodes array must be 2, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]

    # computing the partial derivatives
    dψdx = diff_legendre_poly(x, i) .* legendre_poly(y, j)
    dψdy = legendre_poly(x, i) .* diff_legendre_poly(y, j)

    return dψdx, dψdy
end

"""
### CubatureSolver.index2polynomial_sqr
returns the exponents identifying the `idx`th polynomial in the square's objective basis of degree `degree`

**Input**
* `degree`: degree of objective basis 
* `idx`: polynomial index

**Output**
`x_degree`, `y_degree`: degrees associated with x and y variables, respectively

"""
function index2polynomial_sqr(degree::Int, idx::Int)
    @assert (0 <= degree) "degree must be non negative"
    @assert (1 <= idx <= Int((floor(degree / 4) + 1) * (floor(degree / 2) - floor(degree / 4) + 1))) "polynomial index is out of range"

    for i = 0:2:Int(floor(degree ÷ 2))
        # number of polynomials with x_degree <= i 
        num_xdeg_leq_i = ((i ÷ 2) + 1) * ((degree ÷ 2) - (i ÷ 2) + 1)

        if idx <= num_xdeg_leq_i
            # degree associated with x variable
            x_degree = i
            # number of polynomials with x_degree = i 
            num_xdeg_eq_i = (degree ÷ 2) - i + 1
            # degree associated with variable y
            y_degree = x_degree + 2 * (idx - (num_xdeg_leq_i - num_xdeg_eq_i) - 1)

            return x_degree, y_degree
        end
    end
end

"""
### CubatureSolver.vandermonde_square{T} 
returns the vandermonde matrix for a degree `q` cubature on the square with points `nodes`

**Input**
* `q`: degree of cubature 
* `nodes`: nodes of the cubature
* `compute_grad`: indicates whether compute the gradient of the vandermonde matrix

**Output**
* `V`: vandermonde matrix 
* `dVdx`, `dVdy`: partial derivatives of the vandermonde matrix

"""
function vandermonde_square(q::Int, nodes::Array{T}; compute_grad=true) where {T<:Number}
    @assert (0 <= q) "the cubature's degree must be non negative"

    # number of columns (polynomials) of the vandermonde matrix 
    num_cols = Int((floor(q / 4) + 1) * (floor(q / 2) - floor(q / 4) + 1))

    # initializing the vandermonde matrix and its partial derivatives 
    V = zeros(T, (size(nodes, 2), num_cols))
    dVdx = zeros(T, (size(nodes, 2), num_cols))
    dVdy = zeros(T, (size(nodes, 2), num_cols))

    # updaing the vandermonde matrix and its partials
    @threads for col = 1:num_cols
        # getting the polynomial with index = col
        x_degree, y_degree = index2polynomial_sqr(q, col)
        # computing column for Vandermonde matrix and its gradient
        V[:, col] = ψ_square(nodes, x_degree, y_degree)
        if compute_grad
            dψdx, dψdy = ∇ψ_square(nodes, x_degree, y_degree)
            dVdx[:, col] = dψdx
            dVdy[:, col] = dψdy
        end
    end

    return V, dVdx, dVdy
end

########## Cube 

"""
### CubatureSolver.ψ_cube{T}
returns the value of the degree `i`+`j`+`k` polynomial from an orthogonal basis (see Witherden) of polynomials 
of degree at least `i`+`j`+`k` on the cube

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* Array{T, 1}: the values of the polynomial at `nodes`

"""
function ψ_cube(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]
    # z coordinates of the nodes
    z = nodes[3, :]

    return legendre_poly(x, i) .* legendre_poly(y, j) .* legendre_poly(z, k)
end

"""
### CubatureSolver.∇ψ_cube{T}
returns the values of the gradient of ψ_cube at `nodes` 

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* `dψdx`, `dψdy`, `dψdz`: values of the gradient of ψ_cube at `nodes` 

"""
function ∇ψ_cube(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]
    # z coordinates of the nodes
    z = nodes[3, :]

    # computing the partial derivatives
    dψdx = diff_legendre_poly(x, i) .* legendre_poly(y, j) .* legendre_poly(z, k)
    dψdy = legendre_poly(x, i) .* diff_legendre_poly(y, j) .* legendre_poly(z, k)
    dψdz = legendre_poly(x, i) .* legendre_poly(y, j) .* diff_legendre_poly(z, k)

    return dψdx, dψdy, dψdz
end

"""
### CubatureSolver.vandermonde_cube{T}
returns the vandermonde matrix for a degree `q` cubature on the cube with points `nodes`

**Input**
* `q`: degree of cubature 
* `nodes`: nodes of the cubature
* `compute_grad`: indicates whether compute the gradient of the vandermonde matrix

**Output**
* `V`: vandermonde matrix 
* `dVdx`, `dVdy`, `dVdz`: partial derivatives of the vandermonde matrix

"""
# function vandermonde_cube(q::Int, nodes::Array{T}; compute_grad::Bool=true) where {T<:Number}
#  	@assert (0 <= q) "the cubature's degree must be non negative"

# 	# determining the number of columns (equations) of the vandermonde matrix
# 	num_cols::Int = 0 
#     for i=0:2:Int(floor(q/3))
#         # number of polynomials with degree in y and z <= q-i 
#         num_poly_yz = Int((floor((q - i) / 4) + 1) * (floor((q - i) / 2) - floor((q - i) / 4) + 1))
#         # number of polynomials with degree in y < degree in x 
#         num_y_less_x = Int((i÷2)*(floor((q - i)/2) - (i÷2) + 2))
#         # adding polynomials with degree in x = i 
#         num_cols += num_poly_yz - num_y_less_x
#     end

# 	# initializing Vandermonde and derivatives with the first column
# 	V = zeros(T, (size(nodes, 2), num_cols))
# 	dVdx = zeros(T, (size(nodes, 2), num_cols))
# 	dVdy = zeros(T, (size(nodes, 2), num_cols))
# 	dVdz = zeros(T, (size(nodes, 2), num_cols))

# 	# updating Vandermonde and derivative
# 	num_prev_cols = 0 # number of columns already updated
# 	for i = 0:2:Int(floor(q/3))
#         # number of polynomials with degree in y and z <= q-i 
#         num_poly_yz = Int((floor((q - i) / 4) + 1) * (floor((q - i) / 2) - floor((q - i) / 4) + 1))
#         # number of polynomials with degree in y < degree in x 
#         num_y_less_x = Int((i÷2)*(floor((q - i)/2) - (i÷2) + 2))

# 		@threads for col_xy = num_y_less_x+1:num_poly_yz
#             # getting degrees associated with y and z
#             y_degree, z_degree = index2polynomial_sqr(q-i, col_xy)

#             V[:, num_prev_cols+col_xy-num_y_less_x] = ψ_cube(nodes, i, y_degree, z_degree)
#             if compute_grad
#                 dψdx, dψdy, dψdz = ∇ψ_cube(nodes, i, y_degree, z_degree)
#                 dVdx[:, num_prev_cols+col_xy-num_y_less_x] = dψdx
#                 dVdy[:, num_prev_cols+col_xy-num_y_less_x] = dψdy
#                 dVdz[:, num_prev_cols+col_xy-num_y_less_x] = dψdz
#             end
# 		end
#         # adding the number of updated columns
#         num_prev_cols += num_poly_yz - num_y_less_x
# 	end

# 	return V, dVdx, dVdy, dVdz
# end

function vandermonde_cube(q::Int, nodes::Array{T}; compute_grad::Bool=true) where {T<:Number}
    @assert (0 <= q) "the cubature's degree must be non negative"

    # determining the number of columns (equations) of the vandermonde matrix
    num_cols::Int = 0
    for i = 0:2:Int(floor(q / 3))
        # number of polynomials with degree in y and z <= q-i 
        num_poly_yz = Int((floor((q - i) / 4) + 1) * (floor((q - i) / 2) - floor((q - i) / 4) + 1))
        # number of polynomials with degree in y < degree in x 
        num_y_less_x = Int((i ÷ 2) * (floor((q - i) / 2) - (i ÷ 2) + 2))
        # adding polynomials with degree in x = i 
        num_cols += num_poly_yz - num_y_less_x
    end

    # initializing Vandermonde and derivatives with the first column
    V = zeros(T, (size(nodes, 2), num_cols))
    dVdx = zeros(T, (size(nodes, 2), num_cols))
    dVdy = zeros(T, (size(nodes, 2), num_cols))
    dVdz = zeros(T, (size(nodes, 2), num_cols))

    # building an array of polynomial degrees
    polynomials = Vector{Tuple{Int,Int,Int}}(undef, num_cols)
    poly_idx = 1
    for i = 0:2:q
        for j = i:2:q-i
            for k = j:2:q-i-j
                polynomials[poly_idx] = (i, j, k)
                poly_idx += 1
            end
        end
    end

    # updating Vandermonde and derivative
    @threads for col in eachindex(polynomials)
        i, j, k = polynomials[col]
        V[:, col] = ψ_cube(nodes, i, j, k)
        if compute_grad
            dψdx, dψdy, dψdz = ∇ψ_cube(nodes, i, j, k)
            dVdx[:, col] .= dψdx
            dVdy[:, col] .= dψdy
            dVdz[:, col] .= dψdz
        end
    end

    return V, dVdx, dVdy, dVdz
end

########## Pyramid

"""
### CubatureSolver.ψ_pyramid{T}
returns the value of the degree `i`+`j`+`k` polynomial from an orthogonal basis (see Witherden) of polynomials 
of degree at least `i`+`j`+`k` on the pyramid

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* Array{T, 1}: the values of the polynomial at `nodes`

"""
function ψ_pyramid(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    a = (2 * nodes[1, :]) ./ (1 .- nodes[3, :])
    b = (2 * nodes[2, :]) ./ (1 .- nodes[3, :])
    c = nodes[3, :]

    return 2 .* legendre_poly(a, i) .* legendre_poly(b, j) .* jacobipoly(c, 2.0 * (T(i) + T(j) + 1.0), 0.0, k) .* ((1 .- c) .^ (i + j))
end

"""
### CubatureSolver.∇ψ_pyramid{T}
returns the values of the gradient of ψ_pyramid at `nodes` 

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* `dψdx`, `dψdy`, `dψdz`: values of the gradient of ψ_pyramid at `nodes` 

"""
# function ∇ψ_pyramid(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
#     @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
#     @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

#     a = (2*nodes[1,:]) ./ (1 .- nodes[3,:])
#     b = (2*nodes[2,:]) ./ (1 .- nodes[3,:])
#     c = nodes[3,:]

#     # computing the partial derivatives
#     dψdx = 2 .* diff_legendre_poly(a,i) .* legendre_poly(b,j) .* jacobipoly(c,T(2*(i+j+1)),0.0,k) .* ((1 .- c) .^ (i+j))
#     dψdy = 2 .* legendre_poly(a,i) .* diff_legendre_poly(b,j) .* jacobipoly(c,T(2*(i+j+1)),0.0,k) .* ((1 .- c) .^ (i+j))
#     dψdz = 2 .* legendre_poly(a,i) .* legendre_poly(b,j) .* ((diffjacobipoly(c,T(2*(i+j+1)),0.0,k) .* ((1 .- c) .^ (i+j))) - (jacobipoly(c,T(2*(i+j+1)),0.0,k) .* (i+j) .* ((1 .- c) .^ (i+j-1))))

#     return dψdx, dψdy, dψdz
# end

function ∇ψ_pyramid(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    x = nodes[1, :]
    y = nodes[2, :]
    z = nodes[3, :]

    a = (2 * x) ./ (1 .- z)
    b = (2 * y) ./ (1 .- z)
    c = z

    # computing the partial derivatives
    dψdx = 4 .* diff_legendre_poly(a, i) .* legendre_poly(b, j) .* jacobipoly(c, T(2 * (i + j + 1)), 0.0, k) .* ((1 .- c) .^ (i + j - 1))
    dψdy = 4 .* legendre_poly(a, i) .* diff_legendre_poly(b, j) .* jacobipoly(c, T(2 * (i + j + 1)), 0.0, k) .* ((1 .- c) .^ (i + j - 1))
    dψdz = 2 * (
        2 * ((x .* diff_legendre_poly(a, i) .* legendre_poly(b, j)) + (y .* legendre_poly(a, i) .* diff_legendre_poly(b, j))) .*
        jacobipoly(c, T(2 * (i + j + 1)), 0.0, k) .* ((1 .- c) .^ (i + j - 2)) +
        legendre_poly(a, i) .* legendre_poly(b, j) .*
        ((diffjacobipoly(c, T(2 * (i + j + 1)), 0.0, k) .* ((1 .- c) .^ (i + j))) - (jacobipoly(c, T(2 * (i + j + 1)), 0.0, k) .* (i + j) .* ((1 .- c) .^ (i + j - 1))))
    )

    return dψdx, dψdy, dψdz
end

"""
### CubatureSolver.vandermonde_pyramid{T}
returns the vandermonde matrix for a degree `q` cubature on the pyramid with points `nodes`

**Input**
* `q`: degree of cubature 
* `nodes`: nodes of the cubature
* `compute_grad`: indicates whether compute the gradient of the vandermonde matrix

**Output**
* `V`: vandermonde matrix 
* `dVdx`, `dVdy`, `dVdz`: partial derivatives of the vandermonde matrix

"""
# function vandermonde_pyramid(q::Int, nodes::Array{T}; compute_grad::Bool=true) where {T<:Number}
#  	@assert (0 <= q) "the cubature's degree must be non negative"

# 	# determining the number of equations
# 	num_cols = 0 
# 	for k=0:q
# 		num_cols += Int((floor((q - k) / 4) + 1) * (floor((q - k) / 2) - floor((q - k) / 4) + 1))
# 	end

# 	# initializing Vandermonde and derivatives with the first column
# 	V = zeros(T, (size(nodes, 2), num_cols))
# 	dVdx = zeros(T, (size(nodes, 2), num_cols))
# 	dVdy = zeros(T, (size(nodes, 2), num_cols))
# 	dVdz = zeros(T, (size(nodes, 2), num_cols))

# 	# updating Vandermonde and derivative
# 	num_prev_cols = 0 # number of columns already updated
# 	for k=0:q
# 		k > 0 ? num_prev_cols += Int((floor((q - k + 1) / 4) + 1) * (floor((q - k + 1) / 2) - floor((q - k + 1) / 4) + 1)) : nothing
# 		@threads for xy_col = 1:Int((floor((q-k) / 4) + 1) * (floor((q-k) / 2) - floor((q-k) / 4) + 1))
#             col = num_prev_cols + xy_col
#             x_degree, y_degree = index2polynomial_sqr(q-k, xy_col)
#             V[:, col] = ψ_pyramid(nodes, x_degree, y_degree, k)
#             if compute_grad
#                 dψdx, dψdy, dψdz = ∇ψ_pyramid(nodes, x_degree, y_degree, k)
#                 dVdx[:, col] = dψdx
#                 dVdy[:, col] = dψdy
#                 dVdz[:, col] = dψdz
#             end
# 		end
# 	end

# 	return V, dVdx, dVdy, dVdz
# end

function vandermonde_pyramid(q::Int, nodes::Array{T}; compute_grad::Bool=true) where {T<:Number}
    @assert (0 <= q) "the cubature's degree must be non negative"

    # determining the number of equations
    num_cols = 0
    for k = 0:q
        num_cols += Int((floor((q - k) / 4) + 1) * (floor((q - k) / 2) - floor((q - k) / 4) + 1))
    end

    # initializing Vandermonde and derivatives with the first column
    V = zeros(T, (size(nodes, 2), num_cols))
    dVdx = zeros(T, (size(nodes, 2), num_cols))
    dVdy = zeros(T, (size(nodes, 2), num_cols))
    dVdz = zeros(T, (size(nodes, 2), num_cols))

    # building an array of polynomial degrees
    polynomials = Vector{Tuple{Int,Int,Int}}(undef, num_cols)
    poly_idx = 1
    for i = 0:2:q
        for j = i:2:q-i
            for k = 0:q-i-j
                polynomials[poly_idx] = (i, j, k)
                poly_idx += 1
            end
        end
    end

    # updating Vandermonde and derivative
    @threads for col in eachindex(polynomials)
        i, j, k = polynomials[col]
        V[:, col] = ψ_pyramid(nodes, i, j, k)
        if compute_grad
            dψdx, dψdy, dψdz = ∇ψ_pyramid(nodes, i, j, k)
            dVdx[:, col] = dψdx
            dVdy[:, col] = dψdy
            dVdz[:, col] = dψdz
        end
    end

    return V, dVdx, dVdy, dVdz
end

########## Prism

"""
### CubatureSolver.ψ_prism{T}
returns the value of the degree `i`+`j`+`k` polynomial from an orthogonal basis (see Witherden) of polynomials 
of degree at least `i`+`j`+`k` on the prism

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* Array{T, 1}: the values of the polynomial at `nodes`

"""
function ψ_prism(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]
    # z coordinates of the nodes
    z = nodes[3, :]

    a = (2 .* (1 .+ x) ./ (1 .- y)) .- 1.0

    return sqrt(T(2)) .* legendre_poly(a, i) .* jacobipoly(y, T(2i + 1.0), T(0.0), j) .* legendre_poly(z, k) .* ((1 .- y) .^ i)
end

"""
### CubatureSolver.∇ψ_prism{T}
returns the values of the gradient of ψ_prism at `nodes` 

**Input**
* `nodes`: a 3xN array of nodes where N is the number of nodes
* `i`, `j`, `k`: `i`+`j`+`k` is the degree of the polynomial

**Output**
* `dψdx`, `dψdy`, `dψdz`: values of the gradient of ψ_prism at `nodes` 

"""
function ∇ψ_prism(nodes::Array{T}, i::Int, j::Int, k::Int) where {T<:Number}
    @assert (0 <= i && 0 <= j && 0 <= k) "invalid arguments: i, j, and k must be non-negative"
    @assert (size(nodes, 1) == 3) "number of rows of nodes array must be 3, one for each coordinate"

    # x coordinates of the nodes
    x = nodes[1, :]
    # y coordinates of the nodes
    y = nodes[2, :]
    # z coordinates of the nodes
    z = nodes[3, :]

    a = (2 .* (1 .+ x) ./ (1 .- y)) .- 1.0

    # computing partial derivatives
    dψdx =
        sqrt(T(2)) .* diff_legendre_poly(a, i) .* (2 ./ (1 .- y)) .*
        jacobipoly(y, T(2i + 1.0), T(0.0), j) .* legendre_poly(z, k) .* (1 .- y) .^ i
    dψdy =
        sqrt(T(2)) .* legendre_poly(z, k) .* (
            (
                diff_legendre_poly(a, i) .* (2 .* (1 .+ x) ./ (1 .- y) .^ 2) .*
                jacobipoly(y, T(2i + 1.0), T(0.0), j) .* (1 .- y) .^ i
            ) .+ (
                legendre_poly(a, i) .* diffjacobipoly(y, T(2i + 1.0), T(0.0), j) .*
                (1 .- y) .^ i
            ) .+ (
                legendre_poly(a, i) .* jacobipoly(y, T(2i + 1.0), T(0.0), j) .*
                (-i .* (1 .- y) .^ (i - 1))
            )
        )
    dψdz =
        sqrt(T(2)) .* legendre_poly(a, i) .* jacobipoly(y, T(2i + 1.0), T(0.0), j) .*
        diff_legendre_poly(z, k) .* (1 .- y) .^ i

    return dψdx, dψdy, dψdz
end

"""
### CubatureSolver.index2polynomial_pri
returns the exponents identifying the `idx`th polynomial in the prism's objective basis of degree `degree`

**Input**
* `degree`: degree of objective basis 
* `idx`: polynomial index

**Output**
`x_degree`, `y_degree`, `z_degree`: degrees specifying objective polynomials

"""
function index2polynomial_pri(degree::Int, idx::Int)
    @assert (0 <= degree) "degree must be non negative"
    @assert (1 <= idx <= Int((floor(degree / 2) + 1) * ((6 * (floor(degree / 2) + 1) * (degree - floor(degree / 2) + 1)) - ((3degree - 2floor(degree / 2) + 5) * floor(degree / 2))) / 6)) "polynomial index is out of range"

    for k = 0:2:degree
        # number of polynomials with z_degree <= k
        num_zdeg_leq_k = Int(((k ÷ 2) + 1) * (6 * (floor(degree / 2) + 1) * (degree - floor(degree / 2) + 1) - (3degree - k + 5) * (k ÷ 2)) / 6)

        if idx <= num_zdeg_leq_k
            z_degree = k
            # number of polynomials with z_degree < k
            num_zdeg_less_k = Int((k ÷ 2) * (6 * (floor(degree / 2) + 1) * (degree - floor(degree / 2) + 1) - (3degree - k + 7) * (k ÷ 2 - 1)) / 6)

            for i = 0:Int(floor((degree - k) / 2))
                # number of polynomials with x_degree <= i for x_degree = k 
                num_xdeg_leq_i = (i + 1) * (degree - k - i + 1)

                if idx <= num_zdeg_less_k + num_xdeg_leq_i
                    x_degree = i
                    # number of polynomials with x_degree < i for x_degree = k 
                    num_xdeg_less_i = i * (degree - k - i + 2)
                    # degree associated with y
                    y_degree = x_degree + (idx - (num_zdeg_less_k + num_xdeg_less_i) - 1)

                    return x_degree, y_degree, z_degree
                end
            end
        end
    end
end

"""
### CubatureSolver.vandermonde_prism{T}
returns the vandermonde matrix of othonormal polymials on the prism of degree up to `q` evaluated 
at `nodes`; also returns the gradient of the vandermonde matrix if necessary

**Input**
* `nodes`: points for the vandermonde matrix
* `q`: highest degree of polynomials in the vandermonde matrix
* `compute_grad`: indicates whether the gradient of the vandermonde matrix should be evaluated 

**Output**
* `V`: the vandermonde matrix 
* `dVdx`, `dVdy`, `dVdz`: gradient of the vandermonde matrix

"""
# function vandermonde_prism(q::Int, nodes::Array{T}; compute_grad::Bool = true) where {T<:Number}
#     @assert (0 <= q) "invalid degree: argument q must be non-negative"

#     # number of non zero values that k can be in Witherthen's paper, equation (19)
#     N_k = Int(floor(q / 2))
#     # number of columns of the vandermonde matrix (size of the objective basis, equation (19) in Witherthen's paper)
#     num_cols = Int((N_k + 1) * ((6 * (N_k + 1) * (q - N_k + 1)) - ((3q - 2N_k + 5) * N_k)) / 6)

#     # initializing the vandermonde matrix
#     V = zeros(T, (size(nodes, 2), num_cols))
#     dVdx = zeros(T, (size(nodes, 2), num_cols))
#     dVdy = zeros(T, (size(nodes, 2), num_cols))
#     dVdz = zeros(T, (size(nodes, 2), num_cols))

#     # updating the vandermonde matrix 
#     @threads for col = 1:num_cols
#         # getting polynomial corresponding to column col
#         i, j, k = index2polynomial_pri(q, col)
#         V[:, col] .= ψ_prism(nodes, i, j, k)
#         if compute_grad
#             dψdx, dψdy, dψdz = ∇ψ_prism(nodes, i, j, k)
#             dVdx[:, col] .= dψdx
#             dVdy[:, col] .= dψdy
#             dVdz[:, col] .= dψdz
#         end
#     end

#     return V, dVdx, dVdy, dVdz
# end

function vandermonde_prism(q::Int, nodes::Array{T}; compute_grad::Bool=true) where {T<:Number}
    @assert (0 <= q) "invalid degree: argument q must be non-negative"

    # number of non zero values that k can be in Witherthen's paper, equation (19)
    N_k = Int(floor(q / 2))
    # number of columns of the vandermonde matrix (size of the objective basis, equation (19) in Witherthen's paper)
    num_cols = Int((N_k + 1) * ((6 * (N_k + 1) * (q - N_k + 1)) - ((3q - 2N_k + 5) * N_k)) / 6)

    # initializing the vandermonde matrix
    V = zeros(T, (size(nodes, 2), num_cols))
    dVdx = zeros(T, (size(nodes, 2), num_cols))
    dVdy = zeros(T, (size(nodes, 2), num_cols))
    dVdz = zeros(T, (size(nodes, 2), num_cols))

    # building an array of polynomial degrees
    polynomials = Vector{Tuple{Int,Int,Int}}(undef, num_cols)
    poly_idx = 1
    for k = 0:2:q
        for i = 0:q-k
            for j = i:q-k-i
                polynomials[poly_idx] = (i, j, k)
                poly_idx += 1
            end
        end
    end
    @assert(num_cols == poly_idx - 1)

    # updating the vandermonde matrix 
    @threads for col = 1:num_cols
        i, j, k = polynomials[col]
        V[:, col] = ψ_prism(nodes, i, j, k)
        if compute_grad
            dψdx, dψdy, dψdz = ∇ψ_prism(nodes, i, j, k)
            dVdx[:, col] .= dψdx
            dVdy[:, col] .= dψdy
            dVdz[:, col] .= dψdz
        end
    end

    return V, dVdx, dVdy, dVdz
end

########## Optimization

"""
### CubatureSolver.cubature_residual{T}
returns an array of the difference between approximate and exact value of each polynomial in the objective
basis of a degree `q` cubature

**Input**
* `cub`: a symmetric cubature
* `q`: cubature's degree 
* `compute_grad`: indicates whether to compute the gradient of the cubature residual

**Output**
* `F`, `dF`: cubature residual and its gradient

"""
function cubature_residual(cub::Square{T}, q::Int; compute_grad::Bool=true) where {T}

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # area of the square 
    area::T = 4.0

    # vandermonde matrix and its partial derivatives 
    V, dVdx, dVdy = vandermonde_square(q, nodes, compute_grad=compute_grad)

    # residual 
    F = V' * weights
    F[1] -= area * ψ_square([T(0); T(0)], 0, 0)[1]

    # residual's gradient
    compute_grad ? dF = [dVdx' * Diagonal(weights) dVdy' * Diagonal(weights) V'] : dF = T[]

    return F, dF
end

function cubature_residual(cub::Cube{T}, q::Int; compute_grad::Bool=true) where {T}

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # volume of the cube 
    volume::T = 8.0

    # vandermonde matrix and its partial derivatives 
    V, dVdx, dVdy, dVdz = vandermonde_cube(q, nodes, compute_grad=compute_grad)

    # residual 
    F = V' * weights
    F[1] -= volume * ψ_cube([T(0); T(0); T(0)], 0, 0, 0)[1]

    # residual's gradient
    compute_grad ? dF = [dVdx' * Diagonal(weights) dVdy' * Diagonal(weights) dVdz' * Diagonal(weights) V'] : dF = T[]

    return F, dF
end

function cubature_residual(cub::Pyramid{T}, q::Int; compute_grad::Bool=true) where {T}

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # volume of the cube 
    volume::T = T(8) / T(3)

    # vandermonde matrix and its partial derivatives 
    V, dVdx, dVdy, dVdz = vandermonde_pyramid(q, nodes, compute_grad=compute_grad)

    # residual 
    F = V' * weights
    F[1] -= volume * ψ_pyramid([T(0); T(0); T(0)], 0, 0, 0)[1]

    # residual's gradient
    compute_grad ? dF = [dVdx' * Diagonal(weights) dVdy' * Diagonal(weights) dVdz' * Diagonal(weights) V'] : dF = T[]

    return F, dF
end

function cubature_residual(cub::Prism{T}, q::Int; compute_grad::Bool=true) where {T}

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # volume of the cube 
    volume::T = 4.0

    # vandermonde matrix and its partial derivatives 
    V, dVdx, dVdy, dVdz = vandermonde_prism(q, nodes, compute_grad=compute_grad)

    # residual 
    F = V' * weights
    F[1] -= volume * ψ_prism([T(0); T(0); T(0)], 0, 0, 0)[1]

    # residual's gradient
    compute_grad ? dF = [dVdx' * Diagonal(weights) dVdy' * Diagonal(weights) dVdz' * Diagonal(weights) V'] : dF = T[]

    return F, dF
end

"""
### CubatureSolver.step_scaler!{T}
returns the maximal scaler of an lma step to stay within a cubature's domain; whenever a step takes a variable 
outside of the domain and the variable was already too close to the boundary, the step is set to 0

**Input**
* `cub`: a symmetric cubature
* `mask`: indices of variables of interest
* `v`: cubature's orbit parameters and weights
* `dv`: step 

**Output**
* `scaler`: the step's scaler to within the domain 

"""
function step_scaler!(cub::SymmetricCubature{T}, mask::Array{Int,1}, v::Array{T,1}, dv::Array{T,1}) where {T}
    @assert (length(v) == length(dv) == cub.num_params + cub.num_orbits) "variable and variable step arguments must have as many entries as the cubature's number of orbit parameters and weights"

    # initializing the scaler to no scaling
    scaler::T = 1.0

    # margin: how far from the boundary we are staying 
    ϵ = machine_precision(T)

    # parameter bounds 
    min, max = T[T(MARGIN)*ϵ, 1-T(MARGIN)ϵ]

    # weight lower bound 
    w_min::T = 0

    # adjusting step scaler to stay within the domain
    for i in mask
        # parameters 
        if i <= cub.num_params
            # v[i] == max ? (@show i, v[i]) : nothing
            # undershoot
            if v[i] + (scaler * dv[i]) < min
                alpha = ((min + ϵ) - v[i]) / dv[i]
                # alpha = (min - v[i]) / dv[i]
                alpha <= 0.0 ? dv[i] = 0.0 : scaler = alpha
                1 < alpha ? (@show v[i], dv[i], "p-under") : nothing
            end
            # overshoot
            if max < v[i] + (scaler * dv[i])
                alpha = ((max - ϵ) - v[i]) / dv[i]
                # alpha = (max - v[i]) / dv[i]
                alpha <= 0.0 ? dv[i] = 0.0 : scaler = alpha
                1 < alpha ? (@show v[i], dv[i], "p-over") : nothing
            end
            # weights 
        else
            if v[i] + (scaler * dv[i]) < w_min
                alpha = ((w_min + ϵ) - v[i]) / dv[i]
                # alpha = (w_min - v[i]) / dv[i]
                alpha <= 0.0 ? dv[i] = 0.0 : scaler = alpha
                1 < alpha ? (@show v[i], dv[i], "w-under") : nothing
            end
        end
    end

    @assert (0 < scaler <= 1) "resulting scaler must be in (0, 1]"

    return scaler
end

"""
### CubatureSolver.levenberg_marquardt!{T}
changes cubature parameters and weights according to Levenberg Marquardt algorithm to find a configuration 
that is below desired tolerance, and returns the final error and number of iterations it took to get there

**Input**
* `cub`: a symmetric cubature 
* `q`: the degree of the cubature 
* `mask`: indices indicates the parameters and weights that can vary 
* `tol`: cubature error tolerance 
* `nu`: initial value of lma trust parameter 
* `max_iter`: maximal number of iterations lma should run 
* `conv_check_freq`: convergence rate is checked after every `conv_check_freq` iterations
* `hist`: indicates whether to show information about algorithm stoppage in case it fails to converge
* `verbose`: indicates whether to show detailed info on the progression of the algorithm

**Output**
* `iter`: number of iterations after which the algorithm stopped
* `res`: error of the final cubature over objective basis 

"""
function levenberg_marquardt!(
    cub::SymmetricCubature{T},
    q::Int;
    mask::Array{Int,1}=[i for i = 1:cub.num_params+cub.num_orbits],
    tol::T=100 * machine_precision(T),
    nu::T=T(1e0),
    max_iter::Int=500,
    conv_check_freq::Int=30,
    hist::Bool=true,
    verbose::Bool=false
) where {T}

    @assert (0 <= tol) "error tolerance must be non negative"
    @assert (0 < nu) "initial trust parameter must be positive"
    @assert (0 <= max_iter) "maximum number of iterations must be non negative"
    @assert (0 < conv_check_freq) "frequence of convergence rate check must be positive"
    # @assert (test_domain(cub; params=true)) "initial cubature must have interior nodes and non-negative weights"

    # matrix inversion error indicator
    matrix_inversion_error = false

    # number of iterations completed 
    iter = 0

    # residual of cubature and its gradient 
    F, dF = cubature_residual(cub, q)
    res = init_res = norm(F)

    # documenting the iteration
    if verbose
        println("LMA: solve cubature")
        println("\titer $iter: residual norm = $(Float64(res))")
    end

    # initial cubature is good enough ?
    res < tol ? (return iter, res, matrix_inversion_error) : nothing

    # collecting parameters and orbits of cubature 
    v = zeros(T, cub.num_params + cub.num_orbits)
    v[1:cub.num_params] = cub.params
    v[cub.num_params+1:end] = cub.orbit_weights

    # initializing the step 
    dv = zeros(T, length(v))

    while iter < max_iter
        iter += 1

        # computing the step 
        J = dF * calc_jacobian(cub)
        H = (J' * J) + nu * diagm(diag(J' * J))
        g = -J' * F
        try
            # dv[mask] = H[mask, mask] \ g[mask]
            dv[mask] = pinv(H[mask, mask], machine_precision(T)) * g[mask]
        catch e
            # hist ? println("lma failed after $iter iterations due to matrix inversion error $e: res=$(Float64(res))") : nothing
            hist ? println("lma failed after $iter iterations due to matrix inversion error: res = $(Float64(res))") : nothing
            return iter, res, !matrix_inversion_error
        end

        # updating the variables 
        cub.exp ? v += dv : (scaler::T = step_scaler!(cub, mask, v, dv); v += scaler * dv)

        # updating cubature 
        set_parameters!(cub, v[1:cub.num_params])
        set_weights!(cub, v[cub.num_params+1:end])
        # computing new cubature's residual
        F_new, dF_new = cubature_residual(cub, q)
        res_new = norm(F_new)

        # documenting the iteration
        if verbose
            cub.exp ? println("\titer $iter: residual norm = $(Float64(res_new))") :
            println("\titer $iter: residual norm = $(Float64(res_new)), step scaler = $(Float64(scaler))")
        end

        if res_new < res
            res = res_new
            # cubature is good enough 
            res < tol ? (return iter, res, matrix_inversion_error) : nothing
            # updating the cubature's residual vector and its derivative 
            F = F_new
            dF = dF_new
            # decreasing the trust parameter 
            nu /= 5.0
        else
            # taking a step back 
            cub.exp ? v -= dv : v -= scaler * dv
            set_parameters!(cub, v[1:cub.num_params])
            set_weights!(cub, v[cub.num_params+1:end])
            # increasing the trust parameter 
            nu *= 5.0
        end

        # checking the convergence rate 
        if iter % conv_check_freq == 0
            if init_res / res < 10^(iter ÷ conv_check_freq)
                hist ? println("lma stopped at iteration $iter due to slow convergence rate: res = $(Float64(res))") : nothing
                return iter, res, matrix_inversion_error
            end
        end

    end

    hist ? println("lma failed to converge after $iter iterations: res = $(Float64(res))") : nothing
    return iter, res, matrix_inversion_error
end

end