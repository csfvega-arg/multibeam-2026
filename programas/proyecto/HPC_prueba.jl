using BenchmarkTools
using LinearAlgebra

sizes = [100,200,400,600,800,1000,1200,1500]

println("   n        GFLOPS")

for n in sizes

    A = rand(n,n)
    B = rand(n,n)

    t = @belapsed $A * $B

    gflops = 2n^3 / t / 1e9

    println(rpad(n,8), round(gflops,digits=2))

end

using LoopVectorization

u = rand(ComplexF64, (511, 511, 3))

I = zeros(Float64, (511, 511))

@turbo for j in 1:Ny, i in 1:Nx
    s = 0.0
    for n in 1:N
        s += abs2(u[i,j,n])
    end
    I[i,j] = s
end

@btime intensity!(I, u)