"Volume terms in weak form, with the flux interpolated at the nodes."
struct WeakForm end

"Volume terms in strong form, with the flux derivative built from a symmetric two-point flux."
struct FluxDifferencing{F}
    two_point_flux::F
end

"""
    DGSEM(equation, p, elements; domain, boundary, volume_form, numerical_flux, capturing, positivity)

Nodal discontinuous Galerkin discretisation of degree `p` on a uniform mesh. Solutions are matrices
`u[node, element]`, whose entries are vectors for a system. The nodes double as quadrature points,
which makes the mass matrix diagonal but integrates products only up to degree 2p - 1 exactly.
"""
struct DGSEM{E,B,V,F,T,C,W,P}
    equation::E
    basis::LobattoBasis
    elements::Int
    domain::Tuple{Float64,Float64}
    boundary::B
    volume_form::V
    numerical_flux::F
    weak_derivative::Matrix{Float64}
    face_flux::Vector{T}
    capturing::C
    work::W
    positivity::P
end

function DGSEM(equation, p, elements; domain = (0.0, 2pi), boundary = Periodic(), volume_form = WeakForm(),
               numerical_flux = local_lax_friedrichs, capturing = NoCapturing(), positivity = NoPositivity())
    basis = LobattoBasis(p)
    return DGSEM(equation, basis, elements, Float64.(domain), boundary, volume_form, numerical_flux,
                 weak_derivative(basis), zeros(state_type(equation), elements + 1), capturing,
                 workspace(capturing, equation, basis, elements), positivity)
end

# Maps the nodal values of the flux to the volume terms of the weak form.
function weak_derivative(basis)
    w, D = basis.weights, basis.derivative
    return [w[j] * D[j, i] / w[i] for i in eachindex(w), j in eachindex(w)]
end

element_size(dg::DGSEM) = (dg.domain[2] - dg.domain[1]) / dg.elements

"Physical coordinates of the reference points `s` in every element."
function coordinates(dg::DGSEM, s = dg.basis.nodes)
    h = element_size(dg)
    return [dg.domain[1] + h * (e - 1 + (1 + si) / 2) for si in s, e in 1:dg.elements]
end

"""
    rhs!(du, u, dg)

Time derivative of the nodal values, including what the shock-capturing method adds to it.
"""
function rhs!(du, u, dg::DGSEM)
    plain_rhs!(du, u, dg)
    return capture!(du, u, dg, dg.capturing)
end

# The time only matters where the boundaries depend on it, which they do not in one dimension.
rhs!(du, u, dg::DGSEM, t) = rhs!(du, u, dg)

function plain_rhs!(du, u, dg::DGSEM)
    (; equation, elements, face_flux, numerical_flux) = dg
    last_node = size(u, 1)
    # face_flux[e] is the flux through the left face of element e, and face_flux[e+1] through the right.
    @inbounds for e in 1:elements
        face_flux[e] = numerical_flux(equation, left_neighbour(u, e, dg), u[1, e])
    end
    face_flux[end] = dg.boundary isa Periodic ? face_flux[1] :
                     numerical_flux(equation, u[last_node, elements], right_neighbour(u, elements, dg))
    scale = 2 / element_size(dg)
    first_weight, last_weight = dg.basis.weights[1], dg.basis.weights[end]
    @inbounds for e in 1:elements
        left = face_flux[e]
        right = face_flux[e+1]
        left_jump, right_jump = volume_terms!(du, u, e, left, right, dg, dg.volume_form)
        du[1, e] += left_jump / first_weight
        du[last_node, e] -= right_jump / last_weight
        for i in axes(u, 1)
            du[i, e] *= scale
        end
    end
    return du
end

# Both forms fill du[:, e] and return what the face terms have to add: the numerical flux itself in
# the weak form, its difference to the interior flux in the strong form.
@inline function volume_terms!(du, u, e, left, right, dg, ::WeakForm)
    K = dg.weak_derivative
    @inbounds for i in axes(u, 1)
        du[i, e] = zero(eltype(du))
    end
    @inbounds for j in axes(u, 1)
        f = flux(dg.equation, u[j, e])
        for i in axes(u, 1)
            du[i, e] += K[i, j] * f
        end
    end
    return left, right
end

@inline function volume_terms!(du, u, e, left, right, dg, form::FluxDifferencing)
    D = dg.basis.derivative
    @inbounds for i in axes(u, 1)
        total = zero(eltype(du))
        for j in axes(u, 1)
            total += D[i, j] * form.two_point_flux(dg.equation, u[i, e], u[j, e])
        end
        du[i, e] = -2 * total
    end
    return left - flux(dg.equation, u[1, e]), right - flux(dg.equation, u[end, e])
end
