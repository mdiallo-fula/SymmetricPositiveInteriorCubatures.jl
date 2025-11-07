module CubatureTesting

export test_accuracy, test_domain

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
                exact_integral += type(2 * binomial(x_degree+y_degree+2, r)) / type(z_degree + r + 1)
            end
        else 
            for r = 1:2:x_degree+y_degree+2
                exact_integral -= type(2 * binomial(x_degree+y_degree+2, r)) / type(z_degree + r + 1)
            end
        end
        exact_integral /= type((x_degree + 1) * (y_degree + 1) * 2^(x_degree + y_degree))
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
        exact_integral += (type(1 - (-1)^(x_degree + y_degree + 2)) / type(x_degree + y_degree + 2)) - (type(1 - (-1)^(y_degree + 1)) / type(y_degree + 1))
        exact_integral *= type(2 * (-1)^(x_degree + 1)) / type((z_degree + 1) * (x_degree + 1))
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

    approx_integral += sum(weights .* (nodes[1,:].^x_degree) .* (nodes[2, :].^y_degree))

    return approx_integral
end

function approx_monomial_integral(cub::Union{Cube{T}, Pyramid{T}, Prism{T}}, x_degree::Int, y_degree::Int, z_degree::Int) where {T}
    @assert (0 <= x_degree && 0 <= y_degree && 0 <= z_degree) "monomial's x, y and z degrees must be non negative"

    approx_integral::T = 0.0

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    approx_integral += sum(weights .* (nodes[1,:].^x_degree) .* (nodes[2, :].^y_degree) .* (nodes[3, :].^z_degree))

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
function test_accuracy(cub::Square{T}, degree::Int, tol::T; verbose::Bool = false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree/2))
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

function test_accuracy(cub::Cube{T}, degree::Int, tol::T; verbose::Bool = false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for i = 0:Int(floor(degree/3))
        for j = i:Int(floor((degree-i)/2))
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

function test_accuracy(cub::Pyramid{T}, degree::Int, tol::T; verbose::Bool = false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree-k)/2))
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

function test_accuracy(cub::Prism{T}, degree::Int, tol::T; verbose::Bool = false) where {T}
    @assert (0 <= degree) "cubature degree must be non negative"
    @assert (0 <= tol) "tolerance must be non negative"

    for k = 0:degree
        for i = 0:Int(floor((degree-k)/2))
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
function test_domain(cub::Square{T}; params::Bool = false, verbose::Bool = false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param = cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param = cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false 
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1,n]
            y = nodes[2,n]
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

function test_domain(cub::Cube{T}; params::Bool = false, verbose::Bool = false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param = cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param = cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false 
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1,n]
            y = nodes[2,n]
            z = nodes[3,n]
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

function test_domain(cub::Pyramid{T}; params::Bool = false, verbose::Bool = false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param = cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param = cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false 
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1,n]
            y = nodes[2,n]
            z = nodes[3,n]
            if 1 <= abs(z) || (1-z)/2 <= abs(x) || (1-z)/2 <= abs(y)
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

function test_domain(cub::Prism{T}; params::Bool = false, verbose::Bool = false) where {T}

    nodes = calc_nodes(cub)
    weights = calc_weights(cub)

    if params
        # checking orbit parameters
        for i = 1:cub.num_params
            cart_param = cartesian_param(cub.exp, cub.params[i]; exp_trans_param = cub.exp_trans_param)
            if !(0.0 < cart_param < 1.0)
                verbose ? println("🛑 parameter $i ($cart_param) is out of range 🛑") : nothing
                return false
            end
        end
        # checking orbit weights
        for i = 1:cub.num_orbits
            cart_weight = cartesian_weight(cub.exp, cub.orbit_weights[i]; exp_trans_param = cub.exp_trans_param)
            if cart_weight < 0.0
                verbose ? println("🛑 orbit $i has negative weight ($cart_weight) 🛑") : nothing
                return false 
            end
        end
    else
        for n = 1:cub.num_nodes
            # interior node
            x = nodes[1,n]
            y = nodes[2,n]
            z = nodes[3,n]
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

end