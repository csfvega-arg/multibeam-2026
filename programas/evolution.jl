using FFTW, LinearAlgebra, Plots, Base.Threads

# Dimensions

const N::Int64 = 1                                    # number of beams

const L::Int64 = 512                                  # spatial discretization

# Definición de tipos

RMatrix = Matrix{Float64}                             # type of phi and G

CMatrix = Matrix{ComplexF64}                          # type of each componente of u: u_j

Beam = Vector{CMatrix}                                # type of u

function zerosbeam()
    Beam([zeros(ComplexF64,(L-1,L-1)) for _ in 1:N])
end    


Density = Vector{RMatrix}                             # type of |u|²

Coef = Vector{Float64}                               # type of coefficients: σ and γ

# Discretization parameters

R::Float64 = 50.0                                     # dimensions of the rectangle [-R,R] x [-R,R]

δ = 2*R/L                                             # spatial discretization

θ = π/(2*R)                                           # momentum discretization

# Mesh 

xl = -R+δ:δ:R-δ

ym = -R+δ:δ:R-δ

using FFTW

struct DSTPlan
    U::Matrix{ComplexF64}
    plan::FFTW.cFFTWPlan
end

function create_dst_plan(L)
    U = zeros(ComplexF64, 2L, 2L)
    plan = plan_fft!(U; flags=FFTW.MEASURE)
    return DSTPlan(U, plan)
end

const DSTP = create_dst_plan(L)


###################################################################################################

# Problem with one beam

# Coefficients and initial data one beam

#= σ = [1.0]

γ = [1.0]

q = 2

# local vortex

ν = 500.0

a = [2.0]

β = [2.5]

# nonlocal vortex

# ν = 200 

# a = [2.5]

# β = [3.5]

u1::CMatrix = zeros(ComplexF64, (L-1,L-1))
for l in 1:L-1
    for m in 1:L-1
        #dif = [xl[l] ym[m]]
        #dist = sqrt(dot(dif,dif))
        u1[l, m] = a[1] * (xl[l] + 1.0im * ym[m]) * exp(-(xl[l]^2 + ym[m]^2)/β[1]^2) #gaussian(dist/β[1])
    end
end

u0 = [u1] =#

###################################################################################################

# Problem with two beams

σ = [1.0 1.0]

γ = [1.0 1.0]

ν = 500

q = 2

a = [3.0 3.0]

β = [4.5 4.5]

r = [10.0 0.0; -10.0 0.0]

v = [0.05 0.05; -0.05 -0.05]

function gaussian(x)
    return exp(-x^2)
end
   
u1::CMatrix = zeros(ComplexF64, (L-1,L-1))
for l in 1:L-1
    for m in 1:L-1
        dif = [xl[l]-r[1,1] ym[m]-r[1,2]]
        dist = sqrt(dot(dif,dif))
        u1[l, m] = a[1]*gaussian(dist/β[1])*exp(1.0im*dot(v[1,:], dif))
    end
end

u2::CMatrix = zeros(ComplexF64, (L-1,L-1))
for l in 1:L-1
    for m in 1:L-1
        dif = [xl[l]-r[2,1] ym[m]-r[2,2]]
        dist = sqrt(dot(dif,dif))
        u2[l, m] = a[1]*gaussian(dist/β[2])*exp(1.0im*dot(v[2,:], dif))
    end
end

u0 = [u1, u2] 

include("ModuleEvolution.jl") 

@time usol = evol(5, 0.01, u0, linear, nonlinear, 0.0:0.05:5)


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
end=#