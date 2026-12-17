# Estudo da Convergência do Erro - Poisson

Aqui apresentaremos um exemplo de estudo da convergência do erro, no caso da equação de Poisson, medindo o erro nas normas $L^2$ e $H^1$ e calculando a ordem de convergência numérica.

## Passo a passo

Começamos de forma análoga a [Equação de Poisson 2D](./poisson-2d.md)

```julia
using Fease
using Plots

baseType = BaseTypes.linearLagrange

a = (0.0, 0.0)
b = (1.0, 1.0)
```

Agora, para a montagem da malha, implementamos uma construtora de malha que dependa apenas da quantidade de intervalos nos eixos, no caso `NX`. Ela prescreve todo o contorno (condição de Dirichlet homogênea), como em `tutorials/caso2D.jl`.

```julia
# Função que recebe uma lista NX = [Nx1, Nx2] e retorna a malha montada com valores de baseType, a, b predefinidos
function monta_malha(NX)
  # Nós prescritos: todo o contorno do quadrado
  contorno = reduce(vcat, getQuadSideNodes.(NX[1], NX[2], 1:4))
  nos_prescritos = [unique(contorno)]

  fronteira = monta_fronteira_2D_uniforme(a, b, NX[1], NX[2], nos_prescritos)

  # Graus de liberdade do problema (de quantas variáveis independentes depende a solução u)
  n_graus_liberdade = 1

  return monta_malha_2D_uniforme(baseType, NX[1], NX[2], n_graus_liberdade, fronteira)
end
```

Em seguida, defina os parâmetros do problema, a solução exata `u` e o seu gradiente `grad_u`, que é usado no erro na norma $H^1$.

```julia
alfa = 1.0
beta = 1.0
f = (x1, x2) -> (2 * alfa * pi^2 + beta) * sin(pi * x1) * sin(pi * x2)
u = (x1, x2) -> sin(pi * x1) * sin(pi * x2)
grad_u = (x1, x2) -> (pi * cos(pi * x1) * sin(pi * x2), pi * sin(pi * x1) * cos(pi * x2))

# Define o pseudo operador linear a(u,v).
# Os nomes dos campos (∇u, ∇v, u, v) vêm da interface pseudo_a do pacote.
function pseudo_a(termos_equacao)
  (; ∇u, ∇v, u, v) = termos_equacao

  return beta * dot(u, v) + alfa * dot(∇u, ∇v)
end

n_dim = 2
```

## As normas do erro

Sendo $e = u - u_h$ o erro entre a solução exata e a aproximada, o pacote calcula

```math
\|e\|_{L^2} = \left( \int_\Omega e^2 \, dx \right)^{1/2}, \qquad
\|e\|_{H^1} = \left( \|e\|_{L^2}^2 + \int_\Omega |\nabla e|^2 \, dx \right)^{1/2}.
```

As integrais são feitas elemento a elemento, por quadratura de Gauss–Legendre com 5 pontos por eixo, no interior dos elementos (e não só nos nós, onde o erro é menor e daria uma ordem aparente maior que a verdadeira). Para uma malha já resolvida, com coeficientes `C = solve_sys(f, malha, pseudo_a)`:

```julia
EL2 = erro_L2(malha, u, C)
EH1 = erro_H1(malha, u, grad_u, C)
```

Em 1D, `grad_u` pode devolver um número (a derivada); em 2D, devolve uma tupla ou vetor com as duas derivadas parciais.

## A ordem de convergência

Admitindo $\|e\| \approx C h^p$, a ordem entre duas malhas consecutivas é

```math
p_i = \frac{\ln(E_{i-1}/E_i)}{\ln(h_{i-1}/h_i)} = \frac{\ln(E_{i-1}/E_i)}{\ln(N_i/N_{i-1})},
```

em que $N_i$ é o número de elementos por eixo da malha $i$. A função `ordem_convergencia(E, NE)` aplica essa fórmula e devolve um vetor com uma ordem a menos que `E`.

## Estudo completo

Realizaremos uma sequência de sistemas com malhas cujos números de elementos sejam potências de dois, crescentes. Nesse exemplo, trabalharemos com $2^2$ até $2^6$.

```julia
errsize = 6
NE = 2 .^ [2:1:errsize;]

H = 1 ./ NE # Considerando malhas com intervalos uniformes, a lista de intervalos para cada uma das quantidade de elementos em NE
EL2 = zeros(length(NE)) # Erros na norma L2, um por malha
EH1 = zeros(length(NE)) # Erros na norma H1, um por malha
```

A versão de `convergence_test!` com os dois vetores de erro resolve o problema em cada malha uma única vez, preenche `EL2` e `EH1` e devolve as ordens nas duas normas:

```julia
p_L2, p_H1 = convergence_test!(EL2, EH1, NE, n_dim, monta_malha, pseudo_a, f, u, grad_u)
```

Para elementos lineares, a teoria prevê $\|e\|_{L^2} = O(h^2)$ e $\|e\|_{H^1} = O(h)$, ou seja, `p_L2` tende a 2 e `p_H1` tende a 1. Para este problema, os valores esperados são:

| N × N | h | erro L2 | ordem L2 | erro H1 | ordem H1 |
|---|---|---|---|---|---|
| 4 × 4 | 0,25 | 2,9464e-2 | – | 5,0226e-1 | – |
| 8 × 8 | 0,125 | 7,3481e-3 | 2,004 | 2,5162e-1 | 0,997 |
| 16 × 16 | 0,0625 | 1,8360e-3 | 2,001 | 1,2589e-1 | 0,999 |
| 32 × 32 | 0,03125 | 4,5895e-4 | 2,000 | 6,2954e-2 | 1,000 |

Se só a norma $L^2$ interessar, a versão original continua disponível; ela preenche `E` e devolve as ordens:

```julia
E = zeros(length(NE))
p = convergence_test!(E, NE, n_dim, monta_malha, pseudo_a, f, u)
```

Em seguida, plotamos os erros `H`x`EL2` e `H`x`EH1` junto com as retas de referência `H²` e `H`, para verificarmos o paralelismo. Para isso, o plot é feito na escala logarítmica, de forma que a ordem vira a inclinação da reta.

```julia
plot(H, EL2, xaxis = :log10, yaxis = :log10, label = "erro L2", marker = :circle)
plot!(H, H .^ 2, label = "h²", linestyle = :dash)
plot!(H, EH1, label = "erro H1", marker = :square)
plot!(H, H, label = "h", linestyle = :dash)
```

![Estudo da Convergência do Erro - Poisson - Gráfico](../assets/plot-erro-poisson-2d.svg)

A figura acima mostra o estudo original, só na norma $L^2$.
