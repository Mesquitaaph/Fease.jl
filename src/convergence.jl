"""
    erro_L2(malha::Malha, u, C)

Calcula o erro integral entre a solução analítica e a solução aproximada encontrada pelo método, na norma L2.

# Parâmetros
- `malha::Malha`: Malha onde o problema foi resolvido.
- `u::Function`: Solução analítica do problema.
- `C::Vector{Float64}`: Vetor de coeficientes da solução do sistema linear.

# Retorno
- `EL2::Float64`: Erro integral na norma L2.
"""
function erro_L2(malha::Malha, u, C)
    npg = 5

    (; ne, n_dim, base) = malha

    # Avalia as funções de base e seus gradientes nos pontos de Gauss
    phi_pontos, P, W = quadratura_ϕ(base, npg, n_dim)
    grad_phi, P, W = quadratura_∇ϕ(base, npg, n_dim)

    # Os nós prescritos apontam para a posição neq + 1, que vale zero
    d = [C..., 0.0]

    EL2 = 0.0
    for e in 1:ne
        eqs_idx, coords_elem = elem_coords(malha::Malha, e::Int)
        for ponto in 1:length(P)  # todos os pontos de Gauss (npg^n_dim)
            phi_e = phi_pontos[ponto, :]
            x = mudanca_variavel_xξ(coords_elem, phi_e, n_dim)
            M, detJ = jacobiano(n_dim, coords_elem, grad_phi, ponto)
            @assert detJ > 0 "O determinante jacobiano deve ser positivo"
            peso = prod(W[ponto])

            uh = 0.0
            for a in 1:(2^n_dim)
                uh += d[eqs_idx[a]] * phi_e[a]
            end
            EL2 += peso * (u(x...) - uh)^2 * detJ
        end
    end

    return sqrt(EL2)
end

"""
    erro_H1(malha::Malha, u, grad_u, C)

Calcula o erro entre a solução analítica e a aproximada na norma H1:
`||u - uh||_H1 = sqrt(||u - uh||_L2^2 + ||grad u - grad uh||_L2^2)`.

# Parâmetros
- `malha::Malha`: Malha onde o problema foi resolvido.
- `u::Function`: Solução analítica do problema.
- `grad_u::Function`: Gradiente da solução analítica (em 1D pode devolver um número; em 2D, uma tupla ou vetor).
- `C::Vector{Float64}`: Vetor de coeficientes da solução do sistema linear.

# Retorno
- `EH1::Float64`: Erro integral na norma H1.
"""
function erro_H1(malha::Malha, u, grad_u, C)
    npg = 5

    (; ne, n_dim, base) = malha

    phi_pontos, P, W = quadratura_ϕ(base, npg, n_dim)
    grad_phi, P, W = quadratura_∇ϕ(base, npg, n_dim)

    d = [C..., 0.0]

    soma_valor = 0.0      # integral de (u - uh)^2
    soma_gradiente = 0.0  # integral de |grad u - grad uh|^2
    for e in 1:ne
        eqs_idx, coords_elem = elem_coords(malha::Malha, e::Int)
        for ponto in 1:length(P)
            phi_e = phi_pontos[ponto, :]
            x = mudanca_variavel_xξ(coords_elem, phi_e, n_dim)
            M, detJ = jacobiano(n_dim, coords_elem, grad_phi, ponto)
            @assert detJ > 0 "O determinante jacobiano deve ser positivo"
            peso = prod(W[ponto])

            # Gradiente da base no elemento real: (M')^-1 vezes o gradiente no elemento padrão
            uh = 0.0
            grad_uh = zeros(n_dim)
            for a in 1:(2^n_dim)
                i = eqs_idx[a]
                uh += d[i] * phi_e[a]
                grad_phi_ref = [grad_phi[k][ponto, a] for k in 1:n_dim]
                grad_uh .+= d[i] .* (M' \ grad_phi_ref)  # elemento real
            end
            grad_u_x = grad_u(x...)  # gradiente exato
            dif_gradiente = 0.0  # |grad u - grad uh|^2
            for k in 1:n_dim
                dif_gradiente += (grad_u_x[k] - grad_uh[k])^2
            end
            soma_valor += peso * (u(x...) - uh)^2 * detJ
            soma_gradiente += peso * dif_gradiente * detJ
        end
    end

    return sqrt(soma_valor + soma_gradiente)
end

"""
    ordem_convergencia(E, NE; tol = 1e-12)

Calcula a ordem de convergência entre malhas seguidas:
`p[i-1] = log(E[i-1] / E[i]) / log(NE[i] / NE[i-1])`.
Devolve `NaN` quando algum dos dois erros é menor que `tol`, ou seja, zero na prática.

# Parâmetros
- `E::Vector{Float64}`: Erros de cada malha.
- `NE::AbstractVector`: Número de elementos por direção de cada malha.
- `tol`: Erro abaixo desse valor é tratado como zero (padrão `1e-12`).

# Retorno
- `p::Vector{Float64}`: Ordens entre malhas seguidas (um elemento a menos que `E`).
"""
function ordem_convergencia(E, NE; tol = 1e-12)
    p = zeros(length(E) - 1)

    for i in 2:length(E)
        if E[i - 1] > tol && E[i] > tol
            p[i - 1] = log(E[i - 1] / E[i]) /
                       log(NE[i] / NE[i - 1])
        else
            p[i - 1] = NaN
        end
    end

    return p
end

"""
    convergence_test!(E, NE, n_dim, monta_malha, pseudo_a, f, u)

Faz o estudo de convergência do erro na norma L2 para a equação com solução exata `u`.

# Parâmetros
- `E::Vector{Float64}`: Vetor onde ficam os erros de cada malha.
- `NE::AbstractVector`: Número de elementos por direção de cada malha.
- `n_dim::Int`: Número de dimensões do espaço.
- `monta_malha::Function`: Recebe os números de sub-intervalos e devolve a malha montada.
- `pseudo_a`: Operador bilinear a(u,v).
- `f::Function`: Lado direito da equação.
- `u::Function`: Solução analítica da equação.

# Retorno
Preenche `E` e devolve o vetor `p` com as ordens de convergência.
"""
function convergence_test!(E, NE, n_dim, monta_malha, pseudo_a, f, u)
    for i in 1:length(NE)
        malha = monta_malha(fill(NE[i], n_dim))
        C = solve_sys(f, malha, pseudo_a)
        E[i] = erro_L2(malha, u, C)
    end

    return ordem_convergencia(E, NE)
end

"""
    convergence_test!(EL2, EH1, NE, n_dim, monta_malha, pseudo_a, f, u, grad_u)

Faz o estudo de convergência nas normas L2 e H1, resolvendo o problema uma vez por malha.

# Parâmetros
- `EL2::Vector{Float64}`: Vetor onde ficam os erros na norma L2.
- `EH1::Vector{Float64}`: Vetor onde ficam os erros na norma H1.
- `NE::AbstractVector`: Número de elementos por direção de cada malha.
- `n_dim::Int`: Número de dimensões do espaço.
- `monta_malha::Function`: Recebe os números de sub-intervalos e devolve a malha montada.
- `pseudo_a`: Operador bilinear a(u,v).
- `f::Function`: Lado direito da equação.
- `u::Function`: Solução analítica da equação.
- `grad_u::Function`: Gradiente da solução analítica.

# Retorno
Preenche `EL2` e `EH1` e devolve `(p_L2, p_H1)`.
"""
function convergence_test!(EL2, EH1, NE, n_dim,
                           monta_malha, pseudo_a, f, u, grad_u)
    for i in 1:length(NE)
        malha = monta_malha(fill(NE[i], n_dim))
        C = solve_sys(f, malha, pseudo_a)
        EL2[i] = erro_L2(malha, u, C)
        EH1[i] = erro_H1(malha, u, grad_u, C)
    end

    return ordem_convergencia(EL2, NE),
           ordem_convergencia(EH1, NE)
end
