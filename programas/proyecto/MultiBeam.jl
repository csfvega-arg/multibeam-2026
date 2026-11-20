using FFTW
using LinearAlgebra
using BenchmarkTools
using Printf

const N = 1
const L = 512

include("Constants.jl")
include("Structs.jl")
include("Functionals.jl")
include("DST.jl")
include("Splitting.jl")

######################## Datos ########################################################################################

u = [sin(2 * theta * (xl[l] + R)) * sin(3 * theta * (ym[m] + R)) + 0.0im for l in 1:dim, m in 1:dim];

a = 2.0

β = 2.5

function u_initial(x::Float64, y::Float64) 
    return a * (x + 1.0im * y) * exp(-(x^2 + y^2)/β^2)
end


u = [u_initial(xl[l], ym[m]) for l in 1:dim, m in 1:dim];

result = similar(u);
dst_u = dst2D_I!(u, result);
result2 = similar(u);
dst2_u = dst2D_I!(result, result2);
phi = Matrix{Float64}(undef, dim, dim);
@printf("\n\nDifference between u and DST^2 u: %.2e", maximum(abs.(u .- result2)))

#######################################################################################################################

