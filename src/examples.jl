"""
    struct RunValues

Valores que definem parâmetros de um problema.

# Campos
- `α::Float64`: Coeficiente α
- `β::Float64`: Coeficiente β
- `γ::Float64`: Coeficiente γ constante ou função da coordenada espacial.
- `f::Function`: Função que represnenta o lado direito da equação do problema.
- `u::Function`: Função que representa a solução analítica da equação do problema.
"""
struct RunValues
    α
    β
    γ
    f::Function
    u::Function
end

"""
    struct EquationTerms

Referências a termos da equação.

# Campos
- `u::`: Representa um dos pares do operador linear a(u,v).
- `v::`: Representa um dos pares do operador linear a(u,v).
- `∇u::`: Representa o gradiente de um dos pares do operador linear a(u,v).
- `∇v::`: Representa o gradiente de um dos pares do operador linear a(u,v).
- `x::`: Termo que permite representar um termo qualquer da equação que dependa de valores no domínio.
"""
struct TermosEquacao
    u
    v
    ∇u
    ∇v
    x
end

function Example(alpha, beta, gamma, a, b, u, u_x, f)
    return (alpha=alpha, beta=beta, gamma=gamma, a=a, b=b, u=u, u_x=u_x, f=f)
end

function examples_1D(case)
    function example1()
        alpha = 1.0
        beta = 1.0
        gamma = 0.0

        u(x) = x + (exp(-x) - exp(x)) / (exp(1.0) - exp(-1))
        u_x(x) = 1 - (exp(-x) + exp(x)) * (1 / (exp(1.0) - exp(-1)))
        f(x) = x

        return RunValues(alpha, beta, gamma, f, u)
    end

    function example2()
        alpha = 1.0
        beta = 1.0
        gamma = 0.0

        f(x) = (alpha * π^2 + beta) * sin(π * x)
        u(x) = sin(π * x)
        u_x(x) = 0

        return RunValues(alpha, beta, gamma, f, u)
    end
    # function example2()
    #   alpha = pi; beta = exp(1.0); gamma = 0.0; a = 0.0; b = 1.0;
    #   u(x) = sin(pi*x);
    #   u_x(x) = cos(pi*x)*pi; u_xx(x) = -sin(pi*x)*pi^2;
    #   f(x) = -alpha*u_xx(x) + beta*u(x)

    #   return Example(alpha, beta, gamma, a, b, u, u_x, f)
    # end


    function example3()
        alpha = 1.0
        beta = 1.0
        gamma = 0.0

        u(x) = x + (exp(-x) - exp(x)) / (exp(1.0) - exp(-1.0))
        f(x) = x

        return RunValues(alpha, beta, gamma, f, u)
    end

    function example4()
        alpha = 1.0
        beta = 1.0
        gamma(x) = 1 + x

        u(x) = x + (exp(-x) - exp(x)) / (exp(1.0) - exp(-1.0))
        du(x) = 1 - (exp(-x) + exp(x)) / (exp(1.0) - exp(-1.0))

        f(x) = x + gamma(x) * du(x)

        return RunValues(alpha, beta, gamma, f, u)
    end


    if case == 1
        return example1()
    elseif case == 2
        return example2()
    elseif case == 3
        return example3()
    elseif case == 4
        return example4()
    else
        error("Exemplo inexistente")
    end
end

function examples_2D(case)
    function example1()
        alpha = 1.0
        beta = 1.0
        gamma = 0.0
        f(x₁, x₂) = (2 * alpha * π^2 + beta) * sin(π * x₁) * sin(π * x₂)
        u(x₁, x₂) = sin(π * x₁) * sin(π * x₂)

        return RunValues(alpha, beta, gamma, f, u)
    end

    if case == 1
        return example1()
    else
        error("Exemplo inexistente")
    end
end
