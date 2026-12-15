"""
    plot_solucao_aproximada(c::Array, malha::Malha, gif::Bool = false)

A partir da solução do sistema e a malha, plota a solução aproximada. 
No caso do espaço ser bidimensional é possível atribuir `gif = true` para que o plot seja um gif animado com visão 360⁰.

# Parâmetros
- `c::Array`: O vetor contendo a solução do sistema linear.
- `malha::Malha`: A malha sob a qual está sendo solucionado o problema.
- `gif::Bool = false`: Flag para plotar o gráfico como um gif animado.

# Retorno
Não há retorno, porém dá `display` no gráfico plotado.

# Exemplo
```@example

```
"""
function plot_solucao_aproximada(c::Array, malha::Malha, gif::Bool=false)
    ENV["QT_QPA_PLATFORM"] = "xcb"
    uh = monta_u_aproximada(c, malha)

    (; a, b, n_dim) = malha

    X = ()
    for dim in 1:n_dim
        X = (X..., range(a[dim], b[dim], length=40))
    end

    ST = (:path, :surface)

    # create a plot with 3 subplots and a custom layout
    p = Plots.plot(X..., uh, st=ST[n_dim])
    if !gif
        return display(p)
    end

    n = 100
    @gif for i in range(0, stop=360, length=n)

        # induce a slight oscillating camera angle sweep, in degrees (azimuth, altitude)
        Plots.plot!(p[1], camera=(i, 40))
        display(p)
    end
end


"""
    plot_solucao_1D(run_values::RunValues, malha::Malha)

Resolve um problema unidimensional e plota a solução aproximada.

# Parâmetros
- `run_values::RunValues`: Dados que definem o problema.
- `malha::Malha`: Malha utilizada na discretização.

# Retorno
- `C`: Vetor de coeficientes nodais da solução.
"""
function plot_solucao_1D(run_values::RunValues, malha::Malha)
    malha.n_dim == 1 || throw(ArgumentError("A função aceita apenas problemas unidimensionais."))

    C = solve_sys_poisson(run_values, malha)

    plot_solucao_aproximada(C, malha)

    return C
end


"""
    plot_malha_2D(malha::Malha)

Plota o gráfico que representa a malha.

# Parâmetros
- `malha::Malha`: A malha sob a qual está sendo solucionado o problema.

# Retorno
Dá `display` no gráfico plotado.

# Exemplo
```@example

```
"""
function plot_malha_2D(
    malha::Malha
)
    # Cria uma nova figura
    fig = Plots.plot(legend=false, aspect_ratio=:equal,
        xticks=0:0.25:1,  # Defina os ticks do eixo x
        yticks=0:0.25:1)  # Defina os ticks do eixo y

    (; coords, LG, ne) = malha
    (X₁, X₂) = coords
    # Adiciona os nós da malha
    Plots.scatter!(X₁, X₂, markersize=4, color=:blue)

    # Adiciona as linhas de contorno dos elementos
    for e in 1:ne
        # Obtém os índices dos nós do elemento `e`
        i₁, i₂, i₃, i₄ = LG[:, e]

        # Adiciona as linhas de contorno do elemento `e`
        Plots.plot!([X₁[i₁], X₁[i₂], X₁[i₄], X₁[i₃], X₁[i₁]],
            [X₂[i₁], X₂[i₂], X₂[i₄], X₂[i₃], X₂[i₁]], color=:black)
    end

    return display(fig)
end
