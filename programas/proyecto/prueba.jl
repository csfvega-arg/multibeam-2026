const L = 512
const dim = L - 1

using FFTW
using LinearAlgebra
using BenchmarkTools
using Printf
using LoopVectorization

include("constants.jl")
include("Structs.jl")
include("DSTBuffers.jl")
include("DST_nuevo.jl")
include("Functionals.jl")



# const app_buffers = Buffers.initialize_buffers(L)

# Prueba con matriz real conocida

u = [i + j + 1.0 for i in 1:dim, j in 1:dim]  # Matriz de prueba
result = similar(u)
dst2D_I!(u, result)
result2 = similar(u)
dst2D_I!(result, result2)

println("Matriz de entrada:")
display(u)
println("\nResultado DST-I 2D:")
display(result)
println("\nResultado DST-I 2D: dos veces")
display(real.(result2))

# Prueba con matriz compleja conocida

#u = [i + j + 1.0im for i in 1:dim, j in 1:dim]  # Matriz de prueba

u = [20. * sech(sqrt(x^2 + 4 * y^2)) + 0.0im for x in xl, y in ym]

phi = [2. * sech(sqrt(x^2 + 4 * y^2)) for x in xl, y in ym]

Lambda = Diagonal(zeros(ComplexF64,dim))

result = similar(u)
dst2D_I!(u, result)
result2 = similar(u)
dst2D_I!(result, result2)

println("Matriz de entrada:")
display(u)
println("\nResultado DST-I 2D:")
display(result)
println("\nResultado DST-I 2D: dos veces")
display(result2)
