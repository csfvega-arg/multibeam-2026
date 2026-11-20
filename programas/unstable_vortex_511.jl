
# Unstable optical vortices

#= 
In this example, we investigate the stability of a vortex. We consider the solution of (1.1) with a single beam (N = 1), σ = 1 and γ = 1, 
where the initial condition is given by 

u(r) = a (x + i y) exp(-(r/β)^2)

with a ∈ C and β ∈ R
=#

using StaticArrays, FFTW, LinearAlgebra, Plots, Base.Threads

# Dimensions

const L::Int64 = 512                                  # spatial discretization

#= # Definición de tipos

RMatrix = Matrix{Float64}                             # type of phi and G

CMatrix = Matrix{ComplexF64}                          # type of each componente of u: u_j

Beam = Vector{CMatrix}                                # type of u

function zerosbeam()
    Beam([zeros(ComplexF64,(L-1,L-1)) for _ in 1:N])
end     =#

Density = Vector{RMatrix}                             # type of |u|²

Coef = MVector{Float64}                               # type of coefficients: σ and γ

# Discretization parameters

R::Float64 = 50.0                                     # dimensions of the rectangle [-R,R] x [-R,R]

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

ν = 0.5

a = 2.0

β = 2.5

u0 = zeros(ComplexF64, (L-1,L-1))

for l in 1:L-1
    for m in 1:L-1
        u0[l, m] = a * (xl[l] + 1.0im * ym[m]) * exp(-(xl[l]^2 + ym[m]^2)/β^2) 
    end
end

###################################################################################################

include("ModuleEvolutionOneBeam.jl") 

@time usol = evol(1200, 0.01, u0, linear, nonlinear, 0.0:0.2:12.0)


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