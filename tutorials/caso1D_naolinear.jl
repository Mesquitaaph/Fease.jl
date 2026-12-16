using Fease
using LinearAlgebra
using Plots

function caso_1D_naolinear()
    # Define o número de sub-intervalos no eixo horizontal e vertical, respectivamente.
    Nx1 = 2^3

    # Define o tipo da base de funções interpoladoras do subespaço aproximado Vₘ.
    baseType = BaseTypes.linearLagrange

    # Define extremos do intervalo da malha.
    a, b = 0, 1

    # Define a fronteira prescrita homogênea
    fronteira = Fease.monta_fronteira_1D_uniforme(a, b, Nx1)

    # Define a malha com os valores atribuídos acima.
    malha = Fease.monta_malha_1D_uniforme(baseType, Nx1, a, b, fronteira)

    # Define os parâmetros da eq. a ser resolvida.
    example = 1
    run_values, g′ = examples_1D_nao_linear(example)

    # Monta e resolve o sistema não linear via método de Picard.
    c = solve_sys_nao_linear_poisson(run_values, malha, g′)

    # Imprime solução aproximada.
    show(c)

    # Plota solução aproximada.
    plot_solucao_aproximada(c, malha, false)

    println("\n Feche o plot e pressione Enter pra continuar...")
    readline()

    # TODO: Completar com o estudo de convergência de erro
end

caso_1D_naolinear()