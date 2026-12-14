# Testes das normas do erro (erro_L2, erro_H1) e da ordem de convergência.
# Para elementos lineares de Lagrange, a teoria prevê ordem 2 na norma L2 e ordem 1 na norma H1.

# Os nomes dos campos (∇u, ∇v, u, v) vêm da interface pseudo_a do pacote.
function pseudo_a_poisson(alfa, beta)
    return function (termos_equacao)
        (; ∇u, ∇v, u, v) = termos_equacao
        return beta * dot(u, v) + alfa * dot(∇u, ∇v)
    end
end

function convergencia_1D()
    alfa, beta = 1.0, 1.0
    f = x -> (alfa * pi^2 + beta) * sin(pi * x)
    u = x -> sin(pi * x)
    grad_u = x -> pi * cos(pi * x)

    a, b = 0, 1
    baseType = BaseTypes.linearLagrange

    function monta_malha(NX)
        fronteira = Fease.monta_fronteira_1D_uniforme(a, b, NX[1])
        return Fease.monta_malha_1D_uniforme(baseType, NX[1], a, b, fronteira)
    end

    NE = 2 .^ (3:6)
    EL2 = zeros(length(NE))
    EH1 = zeros(length(NE))
    p_L2, p_H1 = convergence_test!(EL2, EH1, NE, 1, monta_malha, pseudo_a_poisson(alfa, beta), f, u, grad_u)

    return EL2, EH1, p_L2, p_H1
end

function convergencia_2D()
    alfa, beta = 1.0, 1.0
    f = (x1, x2) -> (2 * alfa * pi^2 + beta) * sin(pi * x1) * sin(pi * x2)
    u = (x1, x2) -> sin(pi * x1) * sin(pi * x2)
    grad_u = (x1, x2) -> (pi * cos(pi * x1) * sin(pi * x2), pi * sin(pi * x1) * cos(pi * x2))

    a = (0.0, 0.0)
    b = (1.0, 1.0)
    baseType = BaseTypes.linearLagrange

    function monta_malha(NX)
        contorno = reduce(vcat, Fease.getQuadSideNodes.(NX[1], NX[2], 1:4))
        nos_prescritos = [unique(contorno)]
        fronteira = Fease.monta_fronteira_2D_uniforme(a, b, NX[1], NX[2], nos_prescritos)
        return Fease.monta_malha_2D_uniforme(baseType, NX[1], NX[2], 1, fronteira)
    end

    NE = 2 .^ (2:4)
    EL2 = zeros(length(NE))
    EH1 = zeros(length(NE))
    p_L2, p_H1 = convergence_test!(EL2, EH1, NE, 2, monta_malha, pseudo_a_poisson(alfa, beta), f, u, grad_u)

    return EL2, EH1, p_L2, p_H1
end

@testset "convergencia.jl" begin
    @testset "ordem_convergencia" begin
        @test isapprox(ordem_convergencia([1.0, 0.25, 0.0625], [1, 2, 4]), [2.0, 2.0])
        @test isapprox(ordem_convergencia([1.0, 0.5], [10, 20]), [1.0])
        @test isnan(ordem_convergencia([1.0, 0.0], [1, 2])[1])
    end

    @testset "1D: ordem 2 em L2 e 1 em H1" begin
        EL2, EH1, p_L2, p_H1 = convergencia_1D()
        @test all(EL2 .> 0) && all(EH1 .> 0)
        @test all(EH1 .>= EL2)
        @test issorted(EL2; rev=true) && issorted(EH1; rev=true)
        @test isapprox(p_L2[end], 2.0; atol=0.05)
        @test isapprox(p_H1[end], 1.0; atol=0.05)
    end

    @testset "2D: ordem 2 em L2 e 1 em H1" begin
        EL2, EH1, p_L2, p_H1 = convergencia_2D()
        @test all(EL2 .> 0) && all(EH1 .> 0)
        @test all(EH1 .>= EL2)
        @test isapprox(p_L2[end], 2.0; atol=0.05)
        @test isapprox(p_H1[end], 1.0; atol=0.05)
        # Valor de referência da Tabela 1 do resumo (malha 16 x 16).
        @test isapprox(EL2[end], 1.8360e-3; rtol=1e-3)
        @test isapprox(EH1[end], 1.2589e-1; rtol=1e-3)
    end

    @testset "convergence_test! só L2 continua igual ao erro_L2 da versão L2+H1" begin
        alfa, beta = 1.0, 1.0
        f = x -> (alfa * pi^2 + beta) * sin(pi * x)
        u = x -> sin(pi * x)
        a, b = 0, 1
        monta_malha(NX) = Fease.monta_malha_1D_uniforme(BaseTypes.linearLagrange, NX[1], a, b,
            Fease.monta_fronteira_1D_uniforme(a, b, NX[1]))
        NE = 2 .^ (3:6)
        E = zeros(length(NE))
        p = convergence_test!(E, NE, 1, monta_malha, pseudo_a_poisson(alfa, beta), f, u)
        EL2, _, p_L2, _ = convergencia_1D()
        @test isapprox(E, EL2)
        @test isapprox(p, p_L2)
    end
end
