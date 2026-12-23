module Fease

# Dependencias do modulo
using
      BenchmarkTools, GaussQuadrature, Plots, BandedMatrices, Printf,
      DataFrames, Latexify, Statistics, SparseArrays, LinearAlgebra, Random,
      JuliaFormatter, CairoMakie

export format_num, measure_func, test_revise

export Malha, Fronteira, monta_malha_1D_uniforme, monta_malha_2D_uniforme,
       malha2D_adiciona_ruido,
       monta_malha_2D_foco, montaEQ_2D_Mult

export examples_1D, examples_1D_nao_linear, examples_2D, RunValues, TermosEquacao

export BaseTypes, LocalBases, monta_base

export montaK_geral, montaF_geral, solve_sys, solve_sys_poisson,
       monta_u_aproximada, solve_sys_nao_linear, solve_sys_nao_linear_poisson

export dot

export plot_malha_2D, plot_solucao_aproximada

export erro_L2, convergence_test!

export format, showEQ

include("utils.jl")

include("bases.jl")

include("malha.jl")

include("examples.jl")

include("phis.jl")

include("generalizado.jl")

include("convergence.jl")

include("plots.jl")

include("testes/include_testes.jl")

include("ali.jl")

end
