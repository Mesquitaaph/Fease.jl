function single_run_1D(example; ne=2^3)
    run_values = examples_1D(example)

    a, b = 0, 1

    baseType = BaseTypes.linearLagrange

    fronteira = Fease.monta_fronteira_1D_uniforme(a, b, ne)

    malha = Fease.monta_malha_1D_uniforme(baseType, ne, a, b, fronteira)

    C = solve_sys_poisson(run_values, malha)

    return C
end

@testset "caso1D.jl" begin
    correct_result_ex1 = [0.018379439835948527
        0.03508858369021478
        0.048430969064432186
        0.05665739050754408
        0.057938496919442535
        0.05033613330919126
        0.031772978053653186]
    @test single_run_1D(1) ≈ correct_result_ex1

    correct_result_ex2 = [0.3831328931456573
        0.7079372764182132
        0.9249646268234876
        1.0011744976201078
        0.9249646268234876
        0.7079372764182131
        0.38313289314565724]
    @test single_run_1D(2) ≈ correct_result_ex2

    # Referência analítica nos nós internos da malha do livro
    ne = 20
    x_nos_internos = collect(range(0.0, 1.0; length=ne+1))[2:(end-1)]

    # Exemplo 3: problema original do livro
    run_values_ex3 = examples_1D(3)
    resultado_ex3 = single_run_1D(3; ne=ne)
    referencia_ex3 = run_values_ex3.u.(x_nos_internos)

    @test maximum(abs.(resultado_ex3 - referencia_ex3)) < 1e-4

    # Exemplo 4: adaptação com coeficiente convectivo variável
    run_values_ex4 = examples_1D(4)
    resultado_ex4 = single_run_1D(4; ne=ne)
    referencia_ex4 = run_values_ex4.u.(x_nos_internos)

    @test maximum(abs.(resultado_ex4 - referencia_ex4)) < 1e-4

end
