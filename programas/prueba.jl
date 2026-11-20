module prueba

include("DSTBuffers.jl")
include("DSTOperations.jl")

using .DSTBuffers
using .DSTOperations

const L = 256
const dim = L - 1

const app_buffers = DSTBuffers.create_dst_buffers(L, 4)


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

u = [i + j + 1.0im for i in 1:dim, j in 1:dim]  # Matriz de prueba
result = similar(u)
dst1_2d!(u, result)
result2 = similar(u)
dst1_2d!(result, result2)

println("Matriz de entrada:")
display(u)
println("\nResultado DST-I 2D:")
display(result)
println("\nResultado DST-I 2D: dos veces")
display(result2)

end