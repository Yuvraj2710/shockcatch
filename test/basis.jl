using FastGaussQuadrature: gausslobatto
using LinearAlgebra
using ShockCatch: LobattoBasis, interpolation_matrix

@testset "Lobatto basis, p = $p" for p in 1:8
    basis = LobattoBasis(p)
    x, w, D = basis.nodes, basis.weights, basis.derivative
    quadrature_error(k) = abs(sum(w .* x .^ k) - (iseven(k) ? 2 / (k + 1) : 0))

    @test maximum(quadrature_error, 0:2p-1) < 1e-14
    # Exactness must stop there. Otherwise the nodes would not be Lobatto nodes.
    @test quadrature_error(2p) > 1e-5

    nodes, weights = gausslobatto(p + 1)
    @test maximum(abs, x - nodes) < 1e-15
    @test maximum(abs, w - weights) < 1e-14

    for k in 0:p
        @test maximum(abs, D * x .^ k - (k == 0 ? zero(x) : k * x .^ (k - 1))) < 1e-12
    end

    # Summation by parts, the discrete integration by parts behind conservation and stability.
    Q = Diagonal(w) * D
    boundary = Diagonal([-1; zeros(p - 1); 1])
    @test maximum(abs, Q + Q' - boundary) < 1e-14

    s = range(-1, 1, 11)
    @test maximum(abs, interpolation_matrix(basis, s) * x .^ p - s .^ p) < 1e-14
end

@test_throws ArgumentError LobattoBasis(0)
