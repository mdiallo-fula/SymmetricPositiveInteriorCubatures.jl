module CubatureTesting

export test_accuracy, test_domain, integral_mesh_element, integral_mesh, approximate_integral

using ..SymmetricCubatures: SymmetricCubature, Square, Cube, Pyramid, Prism, calc_nodes, calc_weights, cartesian_param,
    cartesian_weight

using Base.Threads

"""
### CubatureTesting.monomial_integral_sqr{T}
returns the integration of a monomial over the square 

**Input**
* `type`: integral value's type
* `x_degree`: monomial degree in x 
* `y_degree`: monomial degree in y

**Output**
* `exact_integral`: the exact integral of the monomial over the square

"""
function monomial_integral_sqr(type::Type{T}, x_degree::Int, y_degree::Int) where {T<:Number}
    @assert (0 <= x_degree && 0 <= y_degree) "monomial's x and y degrees must be non negative"

    exact_integral::type = 0

    if x_degree % 2 == 0 && y_degree % 2 == 0
        exact_integral = type(4) / type((x_degree + 1) * (y_degree + 1))
    end

    return exact_integral
end

"""
### monomial_integral_cube{T}
returns the integration of a monomial over the cube 

**Input**
* `type`: integral value's type
* `x_degree`: monomial degree in x 
* `y_degree`: monomial degree in y
* `z_degree`: monomial degree in z

**Output**
* `exact_integral`: the exact integral of the monomial over the cube

"""
function monomial_integral_cube(type::Type{T}, x_degree::Int, y_degree::Int, z_degree::Int) where {T<:Number}
    @assert (0 <= x_degree && 0 <= y_degree && 0 <= z_degree) "monomial's x, y, and z degrees must be non negative"

    exact_integral::type = 0

    if x_degree % 2 == 0 && y_degree % 2 == 0 && z_degree % 2 == 0
        exact_integral = type(8) / type((x_degree + 1) * (y_degree + 1) * (z_degree + 1))
    end

    return exact_integral
end

"""
### monomial_integral_pyr{T}
returns the integration of a monomial over the pyramid 

**Input**
* `type`: integral value's type
* `x_degree`: monomial degree in x 
* `y_degree`: monomial degree in y
* `z_degree`: monomial degree in z

**Output**
* `exact_integral`: the exact integral of the monomial over the pyramid

"""
function monomial_integral_pyr(type::Type{T}, x_degree::Int, y_degree::Int, z_degree::Int) where {T<:Number}
    @assert (0 <= x_degree && 0 <= y_degree && 0 <= z_degree) "monomial's x, y, and z degrees must be non negative"

    exact_integral::type = 0

    if x_degree % 2 == 0 && y_degree % 2 == 0
        if z_degree % 2 == 0
            for r = 0:2:x_degree+y_degree+2
                exact_integral += T(2 * binomial(x_degree + y_degree + 2, r)) / T(z_degree + r + 1)
            end
        else
            for r = 1:2:x_degree+y_degree+2
                exact_integral -= T(2 * binomial(x_degree + y_degree + 2, r)) / T(z_degree + r + 1)
            end
        end
        exact_integral /= T((x_degree + 1) * (y_degree + 1) * 2^(x_degree + y_degree))
    end

    return exact_integral
end

"""
### monomial_integral_pri{T}
returns the integration of a monomial over the prism 

**Input**
* `type`: integral value's type
* `x_degree`: monomial degree in x 
* `y_degree`: monomial degree in y
* `z_degree`: monomial degree in z

**Output**
* `exact_integral`: the exact integral of the monomial over the prism

"""
function monomial_integral_pri(type::Type{T}, x_degree::Int, y_degree::Int, z_degree::Int) where {T<:Number}
    @assert (0 <= x_degree && 0 <= y_degree && 0 <= z_degree) "monomial's x, y, and z degrees must be non negative"

    exact_integral::T = 0

    if z_degree % 2 == 0
        exact_integral += (T(1 - (-1)^(x_degree + y_degree + 2)) / T(x_degree + y_degree + 2)) - (T(1 - (-1)^(y_degree + 1)) / T(y_degree + 1))
        exact_integral *= T(2 * (-1)^(x_degree + 1)) / T((z_degree + 1) * (x_degree + 1))
    end

    return exact_integral
end

"""
### approx_monomial_integral
returns a cubature's approximation of a monomial's integral 

**Input**
* `cub`: a symmetric cubature
* `x_degree`, `y_degree`: x and y degrees of monomial 
* `z_degree`: z degree of monomial - not needed for square domain 

**Output**
* `approx_integral`: approximation of monomial's integral over cubature domain 

"""
function approx_monomial_integral(cub::Square{T}, x_degree::Int, y_degree::Int) where {T}
    @assert (0 <= x_degree && 0 <= y_degree) "monomial's x and y degrees must be non negative"

    approx_integral::T = 0.0

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    approx_integral += sum(weights .* (nodes[1, :] .^ x_degree) .* (nodes[2, :] .^ y_degree))

    return approx_integral
end

function approx_monomial_integral_2D(nodes::Array{T}, weights::Vector{T}, x_degree::Int, y_degree::Int) where {T}
    @assert (0 <= x_degree && 0 <= y_degree) "monomial's x and y degrees must be non negative"

    approx_integral::T = sum(weights .* (nodes[1, :] .^ x_degree) .* (nodes[2, :] .^ y_degree))

    return approx_integral
end

function approx_monomial_integral(cub::Union{Cube{T},Pyramid{T},Prism{T}}, x_degree::Int, y_degree::Int, z_degree::Int) where {T}
    @assert (0 <= x_degree && 0 <= y_degree && 0 <= z_degree) "monomial's x, y and z degrees must be non negative"

    approx_integral::T = 0.0

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    approx_integral += sum(weights .* (nodes[1, :] .^ x_degree) .* (nodes[2, :] .^ y_degree) .* (nodes[3, :] .^ z_degree))

    return approx_integral
end

function approx_monomial_integral_3D(nodes::Array{T}, weights::Vector{T}, x_degree::Int, y_degree::Int, z_degree::Int) where {T}
    @assert (0 <= x_degree && 0 <= y_degree) "monomial's x and y degrees must be non negative"

    approx_integral::T = sum(weights .* (nodes[1, :] .^ x_degree) .* (nodes[2, :] .^ y_degree) .* (nodes[3, :] .^ z_degree))

    return approx_integral
end


"""
### test_accuracy
returns true iff the cubature aprroximation error of each monomial of degree up to `degree` is less `tol`

**Input**
* `cub`: symmetric cubature
* `degree`: degree of cubature 
* `tol`: maximal allowed error
* `verbose`: indicates whether to provide info about error tolerance violation

**Output**
* Bool: true iff cubature error over polynomial space is less than `tol`

"""
function test_accuracy(cub::Square{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree / 2))
        for j = i:degree-i
            approx = approx_monomial_integral(cub, i, j)
            exact = monomial_integral_sqr(T, i, j)
            if tol <= abs(approx - exact)
                verbose ? println("🛑 error for x^$(i)y^$(j) is $(abs(approx - exact)) 🛑") : nothing
                return false
            end
        end
    end

    return true
end

function test_accuracy_sqr(nodes::Array{T}, weights::Vector{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree / 2))
        for j = i:degree-i
            approx = approx_monomial_integral_2D(nodes, weights, i, j)
            exact = monomial_integral_sqr(T, i, j)
            if tol <= abs(approx - exact)
                verbose ? println("🛑 error for x^$(i)y^$(j) is $(abs(approx - exact)) 🛑") : nothing
                return false
            end
        end
    end

    return true
end

function test_accuracy(cub::Cube{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree / 3))
        for j = i:Int(floor((degree - i) / 2))
            for k = j:degree-i-j
                approx = approx_monomial_integral(cub, i, j, k)
                exact = monomial_integral_cube(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

function test_accuracy_cube(nodes::Array{T}, weights::Vector{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree / 3))
        for j = i:Int(floor((degree - i) / 2))
            for k = j:degree-i-j
                approx = approx_monomial_integral_3D(nodes, weights, i, j, k)
                exact = monomial_integral_cube(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

function test_accuracy(cub::Pyramid{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree - k) / 2))
            for j = i:degree-i-k
                approx = approx_monomial_integral(cub, i, j, k)
                exact = monomial_integral_pyr(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

function test_accuracy_pyr(nodes::Array{T}, weights::Vector{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree - k) / 2))
            for j = i:degree-i-k
                approx = approx_monomial_integral_3D(nodes, weights, i, j, k)
                exact = monomial_integral_pyr(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

function test_accuracy(cub::Prism{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree - k) / 2))
            for j = i:degree-i-k
                approx = approx_monomial_integral(cub, i, j, k)
                exact = monomial_integral_pri(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

function test_accuracy_pri(nodes::Array{T}, weights::Vector{T}, degree::Int, tol::T; verbose::Bool=false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree - k) / 2))
            for j = i:degree-i-k
                approx = approx_monomial_integral_3D(nodes, weights, i, j, k)
                exact = monomial_integral_pri(T, i, j, k)
                if tol <= abs(approx - exact)
                    verbose ? println("🛑 error for x^$(i)y^$(j)z^$(k) is $(abs(approx - exact)) 🛑") : nothing
                    return false
                end
            end
        end
    end

    return true
end

"""
### test_domain
returns true iff a cubature is non negative (weights) interior (nodes)

**Input**
* `cub`: symmetric cubature 
* `params`: indicates whether to test domain using orbit parameters instead of node coordinates
* `verbose`: indicates whether to provide info about domain violation

**Output**
* Bool: true iff cubature is non negative interior 

"""
function test_domain(cub::Square{T}; params::Bool=false, verbose::Bool=false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1, n]
            y = nodes[2, n]
            if 1 <= abs(x) || 1 <= abs(y)
                verbose ? println("🛑 node $n with coordinates ($x, $y) is outside the domain 🛑") : nothing
                return false
            end
            # positive weight
            if weights[n] < 0.0
                verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
                return false
            end
            # zero weight
            if weights[n] == 0.0
                verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
            end
        end
    end

    return true
end

function test_domain_sqr(nodes::Array{T}, weights::Vector{T}; verbose::Bool=false) where {T}

    for n in eachindex(weights)
        # interior node
        x = nodes[1, n]
        y = nodes[2, n]
        if 1 <= abs(x) || 1 <= abs(y)
            verbose ? println("🛑 node $n with coordinates ($x, $y) is outside the domain 🛑") : nothing
            return false
        end
        # positive weight
        if weights[n] < 0.0
            verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
            return false
        end
        # zero weight
        if weights[n] == 0.0
            verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
        end
    end

    return true
end

function test_domain(cub::Cube{T}; params::Bool=false, verbose::Bool=false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1, n]
            y = nodes[2, n]
            z = nodes[3, n]
            if 1 <= abs(x) || 1 <= abs(y) || 1 <= abs(z)
                verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
                return false
            end
            # positive weight
            if weights[n] < 0.0
                verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
                return false
            end
            # zero weight
            if weights[n] == 0.0
                verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
            end
        end
    end

    return true
end

function test_domain_cube(nodes::Array{T}, weights::Vector{T}; verbose::Bool=false) where {T}

    for n in eachindex(weights)
        # interior node
        x = nodes[1, n]
        y = nodes[2, n]
        z = nodes[3, n]
        if 1 <= abs(x) || 1 <= abs(y) || 1 <= abs(z)
            verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
            return false
        end
        # positive weight
        if weights[n] < 0.0
            verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
            return false
        end
        # zero weight
        if weights[n] == 0.0
            verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
        end
    end

    return true
end

function test_domain(cub::Pyramid{T}; params::Bool=false, verbose::Bool=false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1, n]
            y = nodes[2, n]
            z = nodes[3, n]
            if 1 <= abs(z) || (1 - z) / 2 <= abs(x) || (1 - z) / 2 <= abs(y)
                verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
                return false
            end
            # positive weight
            if weights[n] < 0.0
                verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
                return false
            end
            # zero weight
            if weights[n] == 0.0
                verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
            end
        end
    end

    return true
end

function test_domain_pyr(nodes::Array{T}, weights::Vector{T}; verbose::Bool=false) where {T}

    for n in eachindex(weights)
        # interior node
        x = nodes[1, n]
        y = nodes[2, n]
        z = nodes[3, n]
        if 1 <= abs(z) || (1 - z) / 2 <= abs(x) || (1 - z) / 2 <= abs(y)
            verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
            return false
        end
        # positive weight
        if weights[n] < 0.0
            verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
            return false
        end
        # zero weight
        if weights[n] == 0.0
            verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
        end
    end

    return true
end

function test_domain(cub::Prism{T}; params::Bool=false, verbose::Bool=false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param=cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param=cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1, n]
            y = nodes[2, n]
            z = nodes[3, n]
            if 1 <= abs(z) || 1 <= abs(y) || x <= -1 || -y <= x
                verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
                return false
            end
            # positive weight
            if weights[n] < 0.0
                verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
                return false
            end
            # zero weight
            if weights[n] == 0.0
                verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
            end
        end
    end

    return true
end

function test_domain_pri(nodes::Array{T}, weights::Vector{T}; verbose::Bool=false) where {T}

    for n in eachindex(weights)
        # interior node
        x = nodes[1, n]
        y = nodes[2, n]
        z = nodes[3, n]
        if 1 <= abs(z) || 1 <= abs(y) || x <= -1 || -y <= x
            verbose ? println("🛑 node $n with coordinates ($x, $y, $z) is outside the domain 🛑") : nothing
            return false
        end
        # positive weight
        if weights[n] < 0.0
            verbose ? println("🛑 node $n has negative weight: $(weights[n]) 🛑") : nothing
            return false
        end
        # zero weight
        if weights[n] == 0.0
            verbose ? println("⚠️ node $n has zero weight - REMOVE it ⚠️") : nothing
        end
    end

    return true
end


"""
### approximate_integral
returns the approximation of `integrand`'s integral over a standard domain using the cubature `cub`

**Input**
* `cub`: symmetric cubature
* `integrand`: function to be integrated

**Output**
* `cub_integral`: integral approximation of `integrand` by `cub`

"""
function approximate_integral(cub::SymmetricCubature{T}, integrand::Function) where {T}

    # cubature nodes and weights 
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # computing integral approximation
    cub_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:cub.num_nodes])

    return cub_integral
end

function approximate_integral(nodes::Array{T}, weights::Vector{T}, integrand::Function) where {T}

    # computing integral approximation
    cub_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:length(weights)])

    return cub_integral
end

"""
### integral_mesh_element
returns integral of `integrand` over a hypercube (2d and 3d) mesh element using the cubature `cub`;
the mesh element itself will be partitioned using the reference element of the cubature

**Input**
* `cub`: symmetric cubature 
* `integrand`: function to integrate
* `nx`: number of element along x
* `ny`: number of element along y 
* `nz`: number of element along z [3d only]
* `x_idx`: element index along x
* `y_idx`: element index along y 
* `z_idx`: element index along z [3d only]

**Output**
* `element_integral`: `integrand`'s integral over the mesh element using `cub`
"""
function integral_mesh_element(cub::Square{T}, integrand::Function, nx::Int, ny::Int, x_idx::Int, y_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)

    # stretch transformation from reference to mesh element 
    stretch::Matrix{T} = [Δx/T(2) T(0); T(0) Δy/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy]

    # cubature on reference element
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # cubature on the mesh element
    nodes = (stretch * nodes) .+ element_center
    weights *= Δx * Δy / T(4)

    # computing integral 
    element_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:cub.num_nodes])

    return element_integral
end

function integral_mesh_element_sqr(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, x_idx::Int, y_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)

    # stretch transformation from reference to mesh element 
    stretch::Matrix{T} = [Δx/T(2) T(0); T(0) Δy/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy]

    # cubature on the mesh element
    nodes = (stretch * nodes) .+ element_center
    weights *= Δx * Δy / T(4)

    # computing integral 
    element_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:length(weights)])

    return element_integral
end

function integral_mesh_element(cub::Cube{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element 
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0);
        T(0) Δy/T(2) T(0);
        T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # cubature on reference element
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # cubature on the mesh element
    nodes = (stretch * nodes) .+ element_center
    weights *= Δx * Δy * Δz / T(8)

    # computing integral 
    element_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:cub.num_nodes])

    return element_integral
end

function integral_mesh_element_cube(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element 
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0);
        T(0) Δy/T(2) T(0);
        T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # cubature on the mesh element
    nodes = (stretch * nodes) .+ element_center
    weights *= Δx * Δy * Δz / T(8)

    # computing integral 
    element_integral::T = sum(weights .* [integrand(nodes[:, i]) for i = 1:length(weights)])

    return element_integral
end

function integral_mesh_element(cub::Pyramid{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element (cube)
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0); T(0) Δy/T(2) T(0); T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element (cube)
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # transformation from standard pyramid to pyramid with base on -z
    dow_shift::Vector{T} = [0, 0, -1]
    z_scale::Matrix{T} = [1 0 0; 0 1 0; 0 0 T(1)/T(2)]

    # transformation from pyramid with base on -z to the one on +z
    minus_z_plus_z::Matrix{T} = [1 0 0; 0 -1 0; 0 0 -1]
    # transformation from pyramid with base on -z to the one on -y
    minus_z_minus_y::Matrix{T} = [1 0 0; 0 0 1; 0 -1 0]
    # transformation from pyramid with base on -z to the one on +y
    minus_z_plus_y::Matrix{T} = [1 0 0; 0 0 -1; 0 1 0]
    # transformation from pyramid with base on -z to the one on -x
    minus_z_minus_x::Matrix{T} = [0 0 1; 0 1 0; -1 0 0]
    # transformation from pyramid with base on -z to the one on -x
    minus_z_plus_x::Matrix{T} = [0 0 -1; 0 1 0; 1 0 0]

    # cubature on reference element
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # weights on cubic mesh element
    weights *= Δx * Δy * Δz / T(8)

    # computing integral on mesh pyramid mesh element with base on -z
    element_integral::T = sum(weights .* [integrand((stretch * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +z
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_z * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)
    # computing integral on mesh pyramid mesh element with base on -y
    element_integral += sum(weights .* [integrand((stretch * minus_z_minus_y * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +y
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_y * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)
    # computing integral on mesh pyramid mesh element with base on -x
    element_integral += sum(weights .* [integrand((stretch * minus_z_minus_x * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +x
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_x * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:cub.num_nodes]) / T(2)

    return element_integral
end

function integral_mesh_element_pyr(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element (cube)
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0); T(0) Δy/T(2) T(0); T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element (cube)
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # transformation from standard pyramid to pyramid with base on -z
    dow_shift::Vector{T} = [0, 0, -1]
    z_scale::Matrix{T} = [1 0 0; 0 1 0; 0 0 T(1)/T(2)]

    # transformation from pyramid with base on -z to the one on +z
    minus_z_plus_z::Matrix{T} = [1 0 0; 0 -1 0; 0 0 -1]
    # transformation from pyramid with base on -z to the one on -y
    minus_z_minus_y::Matrix{T} = [1 0 0; 0 0 1; 0 -1 0]
    # transformation from pyramid with base on -z to the one on +y
    minus_z_plus_y::Matrix{T} = [1 0 0; 0 0 -1; 0 1 0]
    # transformation from pyramid with base on -z to the one on -x
    minus_z_minus_x::Matrix{T} = [0 0 1; 0 1 0; -1 0 0]
    # transformation from pyramid with base on -z to the one on -x
    minus_z_plus_x::Matrix{T} = [0 0 -1; 0 1 0; 1 0 0]

    # weights on cubic mesh element
    weights *= Δx * Δy * Δz / T(8)

    # computing integral on mesh pyramid mesh element with base on -z
    element_integral::T = sum(weights .* [integrand((stretch * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +z
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_z * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)
    # computing integral on mesh pyramid mesh element with base on -y
    element_integral += sum(weights .* [integrand((stretch * minus_z_minus_y * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +y
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_y * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)
    # computing integral on mesh pyramid mesh element with base on -x
    element_integral += sum(weights .* [integrand((stretch * minus_z_minus_x * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)
    # computing integral on mesh pyramid mesh element with base on +x
    element_integral += sum(weights .* [integrand((stretch * minus_z_plus_x * z_scale * (nodes[:, i] .+ dow_shift)) .+ element_center) for i = 1:length(weights)]) / T(2)

    return element_integral
end

function integral_mesh_element(cub::Prism{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element (cube)
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0); T(0) Δy/T(2) T(0); T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element (cube)
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # transformation from the prism's reference element to the prism with base (1,1,-1), (-1,1,-1), (1,-1,-1)
    prism_trans::Matrix{T} = [0 -1 0; -1 0 0; 0 0 1]

    # cubature on reference element
    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    # nodes on cube centered at O with same dimensions as mesh element cube 
    nodes = stretch * nodes
    # weights on the mesh element
    weights *= Δx * Δy * Δz / T(8)

    # computing integral on reference prism 
    element_integral::T = sum(weights .* [integrand(nodes[:, i] .+ element_center) for i = 1:cub.num_nodes])
    # adding integral on the with base (1,1,-1), (-1,1,-1), (1,-1,-1)
    element_integral += sum(weights .* [integrand((prism_trans * nodes[:, i]) .+ element_center) for i = 1:cub.num_nodes])

    return element_integral
end

function integral_mesh_element_pri(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int, x_idx::Int, y_idx::Int, z_idx::Int) where {T}
    @assert (0 < x_idx <= nx) "element index along x must between 1 and nx"
    @assert (0 < y_idx <= ny) "element index along y must between 1 and ny"
    @assert (0 < z_idx <= nz) "element index along z must between 1 and nz"

    # element dimensions: 2 is the side length of the overall domain
    Δx::T = T(2) / T(nx)
    Δy::T = T(2) / T(ny)
    Δz::T = T(2) / T(nz)

    # stretch transformation from reference to mesh element (cube)
    stretch::Matrix{T} = [Δx/T(2) T(0) T(0); T(0) Δy/T(2) T(0); T(0) T(0) Δz/T(2)]
    # mesh element's center, for translation transformation form reference to mesh element (cube)
    element_center::Vector{T} = [T(-1) + T(x_idx - 0.5) * Δx, T(-1) + T(y_idx - 0.5) * Δy, T(-1) + T(z_idx - 0.5) * Δz]

    # transformation from the prism's reference element to the prism with base (1,1,-1), (-1,1,-1), (1,-1,-1)
    prism_trans::Matrix{T} = [0 -1 0; -1 0 0; 0 0 1]

    # nodes on cube centered at O with same dimensions as mesh element cube 
    nodes = stretch * nodes
    # weights on the mesh element
    weights *= Δx * Δy * Δz / T(8)

    # computing integral on reference prism 
    element_integral::T = sum(weights .* [integrand(nodes[:, i] .+ element_center) for i = 1:length(weights)])
    # adding integral on the with base (1,1,-1), (-1,1,-1), (1,-1,-1)
    element_integral += sum(weights .* [integrand((prism_trans * nodes[:, i]) .+ element_center) for i = 1:length(weights)])

    return element_integral
end

"""
### approximate_integral_mesh


**Input**
* `cub`: symmetric cubature 
* `integrand`: function to be integrated
* `nx`: number of subintervals along x 
* `ny`: number of subintervals along y 
* `nz`: number of subintervals along z [only for 3D]

**Output**
* `mesh_integral`: integral approximation of `integrand` over hypercube (only 2D and 3D)

"""
function integral_mesh(cub::Square{T}, integrand::Function, nx::Int, ny::Int) where {T}
    @assert (0 < nx && 0 < ny) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            mesh_integral += integral_mesh_element(cub, integrand, nx, ny, i, j)
        end
    end

    return mesh_integral
end

function integral_mesh_sqr(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int) where {T}
    @assert (0 < nx && 0 < ny) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            mesh_integral += integral_mesh_element_sqr(nodes, weights, integrand, nx, ny, i, j)
        end
    end

    return mesh_integral
end

function integral_mesh(cub::Union{Cube{T},Pyramid{T},Prism{T}}, integrand::Function, nx::Int, ny::Int, nz::Int) where {T}
    @assert (0 < nx && 0 < ny && 0 < nz) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            for k = 1:nz
                mesh_integral += integral_mesh_element(cub, integrand, nx, ny, nz, i, j, k,)
            end
        end
    end

    return mesh_integral
end

function integral_mesh_cube(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int) where {T}
    @assert (0 < nx && 0 < ny && 0 < nz) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            for k = 1:nz
                mesh_integral += integral_mesh_element_cube(nodes, weights, integrand, nx, ny, nz, i, j, k,)
            end
        end
    end

    return mesh_integral
end

function integral_mesh_pyr(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int) where {T}
    @assert (0 < nx && 0 < ny && 0 < nz) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            for k = 1:nz
                mesh_integral += integral_mesh_element_pyr(nodes, weights, integrand, nx, ny, nz, i, j, k,)
            end
        end
    end

    return mesh_integral
end

function integral_mesh_pri(nodes::Array{T}, weights::Vector{T}, integrand::Function, nx::Int, ny::Int, nz::Int) where {T}
    @assert (0 < nx && 0 < ny && 0 < nz) "there must be at least 1 subinterval along each axis"

    # initializing integral approximation
    mesh_integral::T = 0.0

    # updating integral approximation 
    for i = 1:nx
        for j = 1:ny
            for k = 1:nz
                mesh_integral += integral_mesh_element_pri(nodes, weights, integrand, nx, ny, nz, i, j, k,)
            end
        end
    end

    return mesh_integral
end

end