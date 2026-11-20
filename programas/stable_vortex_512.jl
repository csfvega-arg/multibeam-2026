
# Unstable optical vortices

#= 
In this example, we investigate the stability of a vortex. We consider the solution of (1.1) with a single beam (N = 1), σ = 1 and γ = 1, 
where the initial condition is given by 

u(r) = a (x + i y) exp(-(r/β)^2)

with a ∈ C and β ∈ R
=#

using StaticArrays, FFTW, LinearAlgebra, Plots, Base.Threads, DelimitedFiles, LaTeXStrings

# Dimensions

const L::Int64 = 128                                  # spatial discretization

#= # Definición de tipos

RMatrix = Matrix{Float64}                             # type of phi and G

CMatrix = Matrix{ComplexF64}                          # type of each componente of u: u_j

Beam = Vector{CMatrix}                                # type of u

function zerosbeam()
    Beam([zeros(ComplexF64,(L-1,L-1)) for _ in 1:N])
end     =#

# Density = Vector{RMatrix}                             # type of |u|²

# Coef = MVector{Float64}                               # type of coefficients: σ and γ

# Discretization parameters

R::Float64 = 40.0                                     # dimensions of the rectangle [-R,R] x [-R,R]

δ = 2*R/L                                             # spatial discretization

θ = π/(2*R)                                           # momentum discretization

# Mesh 

xl = -R+δ:δ:R-δ

ym = -R+δ:δ:R-δ

###################################################################################################

# Coefficients and initial data one beam

σ = 1.0

γ = 1.0

q = 2

# local vortex

ν = 500

a = 2.5

β = 3.5

u0 = zeros(ComplexF64, (L-1,L-1))

for l in 1:L-1
    for m in 1:L-1
        u0[l, m] = a * (xl[l] + 1.0im * ym[m]) * exp(-(xl[l]^2 + ym[m]^2)/β^2) 
    end
end

###################################################################################################

include("ModuleEvolutionOneBeam.jl") 

h = 0.04 # discretización temporal

t_run = 50. # tiempo de corrida

n_steps = round(Int, t_run/h)

archivo = "../articulo/graficos/ejemplo_512_20.dat"

open(archivo, "w") do file
    # Escribir comentarios con los parámetros de la corrida
    println(file, "# Ejemplo 5.1.2: vórtice estable")
    println(file, "#")
    println(file, "# Parámetros de discretización:")
    println(file, "# Tamaño del cuadrado: R = ", R)
    println(file, "# Discretización espacial: L = ", L)
    println(file, "#")
    println(file, "# Parámetros de las ecuaciones:")
    println(file, "# Parámetro nu = ", ν)
    println(file, "# Parámetro q = ", q)
    println(file, "# Parámetro sigma = ", σ)
    println(file, "# Parámetro gamma = ", γ)
    println(file, "#")
    println(file, "# Parámetros de los datos iniciales u0:")
    println(file, "# Parámetros a = ", a)
    println(file, "# Parámetros beta = ", β)
    println(file, "#")
    println(file, "# Parámetros de la corrida:")
    println(file, "# Tiempo de integración: T = ", t_run)
    println(file, "# Discretización temporal: h = ", h)
    println(file, "# Número de pasos: n = ", n_steps)
    println(file, "#")
end



@time usol = evol(n_steps, h, u0, linear, nonlinear, [0.0 11.3])

long = length(usol[1])

open(archivo, "a") do file
    # Escribir comentarios con los resultados de la corrida

    println(file, "# t, P, DeltaP/P0, H, Delta H/H0, rx, ry")

    for i in 1:long
        # Escribir las componentes de cada fila: t, P, Prel, H, Hrel, rx, ry
        println(file, usol[1][i], " ", δ^2*usol[2][i], " ", usol[2][i]./usol[2][1].-1, " ", usol[3][i], " ", usol[3][i]./usol[3][1].-1, " ", sqrt(usol[4][i][1]/(usol[2][i])), " ", sqrt(usol[4][i][2]/(usol[2][i])))
    end
end

#= beams1 = heatmap(ym,xl, abs.(transpose(usol[1])).^2, size = (220, 200), tickfontsize = 6)

beams2 = heatmap(ym,xl, abs.(transpose(usol[2])).^2, size = (200, 200), colorbar = false, tickfontsize = 6)

graf = [heatmap(ym,xl, (abs.(transpose(usol[1]))).^2), heatmap(ym, xl, (abs.(transpose(usol[2]))).^2)]

beams = plot(graf..., layout = (1,2), colorbar = true, size = (800, 400),tickfontsize = 5) =#

#= savefig(beams1, "beams1_200.pdf")
savefig(beams2, "beams2_200.pdf") =#


#= us::CMatrix = zeros(ComplexF64, (L-1,L-1))
for l in 1:L-1
    for m in 1:L-1
        us[l, m] = ψ(3, 4, xl[l], ym[m]) + 3 * ψ(21, 31, xl[l], ym[m])
    end
end =#