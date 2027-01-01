# Shared by the tests in two dimensions.

using LinearAlgebra
using Random
using ShockCatch: Euler, Euler2D, ModalViscosity, NoCapturing, SlopeLimiter, SubcellBlending, conservative, mirror, turn
using StaticArrays

const PLANE = Euler2D()
const LINE = Euler()
const PLANE_METHODS = (NoCapturing(), SlopeLimiter(0.5), ModalViscosity(1, -2, 1), SubcellBlending(0.5))
swap(u) = turn(Val(2), u)
wild_state(rng) = conservative(PLANE, 0.1 + 2rand(rng), 3randn(rng), 3randn(rng), 0.1 + 2rand(rng))
# Nodal values that stay admissible when they are limited.
calm_state(rng) = conservative(PLANE, 1 + 0.2rand(rng), 0.5 + 0.2rand(rng), -0.3 + 0.2rand(rng), 1 + 0.2rand(rng))
calm_field(rng, N, elements) = [calm_state(rng) for _ in 1:N, _ in 1:N, _ in 1:elements[1], _ in 1:elements[2]]
# The flow reflected about the diagonal, and about the line x = 0.
transposed(u) = swap.(permutedims(u, (2, 1, 4, 3)))
reflected(u) = mirror.(reverse(u; dims = (1, 3)))
largest_norm(u) = maximum(norm, u)
limited_rhs(u, dg, t = 0.0) = (v = limit!(copy(u), dg, t); rhs!(similar(v), v, dg, t))
