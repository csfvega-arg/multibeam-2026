# Base functions

function ψ(λ::Int64, μ::Int64, x::Float64, y::Float64)
    return sin(λ * θ * (x + R)) * sin(μ * θ * (y + R))
end

# Discrete Sine Transform

function dst(u)
    U = zeros(ComplexF64, (2*L, 2*L))
    f = 2:1:L
    b = 2*L:-1:L+2

    U[f, f] = -u
    U[f, b] =  u
    U[b, f] =  u
    U[b, b] = -u

    return 0.5 * fft(U)[2:L,2:L]/L
end
#= 
function dst(u::Beam)
    dstu = similar(u)
    for j in 1:N    
        dstu[j,1:dim,1:dim] = dst(u[j,1:dim,1:dim])
    end
    return dstu
end


function dst(u::RMatrix)
    return real.(dst(complex(u)))
end

# Matrices

function Λ(t::Union{Float64, ComplexF64})
    return Diagonal(exp.(-t * (1:L-1).^2))
end

G::RMatrix = zeros(Float64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        G[λ,μ] = 1.0 /(2 * q + ν * θ^2 * (λ^2 + μ^2))
    end
end

Δ::RMatrix = zeros(Float64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        Δ[λ,μ] = -θ^2 * (λ^2 + μ^2)
    end
end

# Operators

function linear(h::Float64, u_input::Beam)
    u_output = zerosbeam()
    for j in 1:N
        Lambda = Λ(0.5im * σ[j] * θ^2 * h)
        u_output[j] = dst(Lambda * dst(u_input[j]) * Lambda)
    end
    return u_output
end

function dstphi(u_input::Beam)
    w = zeros(Float64, (L-1,L-1))
    for j in 1:N
        w += γ[j] * abs.(u_input[j]).^2 
    end
    return G.*dst(w)
end

function phi(u_input::Beam)
    return dst(dstphi(u_input))
end

function power(j::Int64, u_input::Beam)     
    P = 0.0
    for l in 1:L-1
        for m in 1:L-1
            P += abs(u_input[j][l,m])^2
        end
    end 
    return P

end

function hamiltonian(j::Int64, u_input::Beam)
    ϕ = phi(u_input::Beam)
    v = dst(u_input[j])
    K = 0.0    
    for λ in 1:L-1
        for μ in 1:L-1
            K += 0.25 * σ[j] * θ^2 * (λ^2 + μ^2) * abs(v[λ,μ])^2
        end
    end   
    V = 0.0
    for l in 1:L-1
        for m in 1:L-1
            V += γ[j] * ϕ[l,m] * abs(u_input[j][l,m])^2
        end
    end 
    return [K, V, K - 0.5*V]
end

# Basic integrators

function nonlinear(h::Float64, u_input::Beam)
    u_output = zerosbeam()
    ϕ = phi(u_input)
    for j in 1:N
        Phi = exp.(2.0im * γ[j] * h * ϕ)
        u_output[j] = Phi .* u_input[j]
    end
    return u_output
end

function lietrotter(h::Float64, u_input::Beam, f, g)
    u_output = u_input
    u_output = f(h, u_output)
    u_output = g(h, u_output)
    return u_output
end

# Lie-Trotter composition

function lietrotter(s::Int64, h::Float64, u_input::Beam, f, g)
    hs = h/s
    u_output = u_input
    for i in 1:s
        u_output = f(hs, u_output)
        u_output = g(hs, u_output)
    end
    return u_output
end

# Time splitting methods: Serial

function tsm4(h::Float64, u_input::Beam, f, g)
    u1a = lietrotter(h, u_input, f, g)
    u1b = lietrotter(h, u_input, g, f)
    u2a = lietrotter(2, h, u_input, f, g)
    u2b = lietrotter(2, h, u_input, g, f)
    return Beam(2/3*(u2a + u2b) -1/6*(u1a + u1b))
end

function tsm6(h::Float64, u_input::Beam, f, g)
    u1a::Beam = lietrotter(h, u_input, f, g)
    u1b::Beam = lietrotter(h, u_input, g, f)
    u2a::Beam = lietrotter(2, h, u_input, f, g)
    u2b::Beam = lietrotter(2, h, u_input, g, f)
    u3a::Beam = lietrotter(3, h, u_input, f, g)
    u3b::Beam = lietrotter(3, h, u_input, g, f)
    return Beam(81/80 * (u3a + u3b) - 8/15 * (u2a + u2b) + 1/48 * (u1a + u1b))
end

function tsm8(h::Float64, u_input::Beam, f, g)
    u1a::Beam = lietrotter(h, u_input, f, g)
    u1b::Beam = lietrotter(h, u_input, g, f)
    u2a::Beam = lietrotter(2, h, u_input, f, g)
    u2b::Beam = lietrotter(2, h, u_input, g, f)
    u3a::Beam = lietrotter(3, h, u_input, f, g)
    u3b::Beam = lietrotter(3, h, u_input, g, f)
    u4a::Beam = lietrotter(4, h, u_input, f, g)
    u4b::Beam = lietrotter(4, h, u_input, g, f)
    return Beam(512/315 * (u4a + u4b) - 729/560 * (u3a + u3b) + 8/45 * (u2a + u2b) - 1/720 * (u1a + u1b))
end


function tsm12(h::Float64, u_input::Beam, f, g)
    u1a::Beam = lietrotter(h, u_input, f, g)
    u1b::Beam = lietrotter(h, u_input, g, f)
    u2a::Beam = lietrotter(2, h, u_input, f, g)
    u2b::Beam = lietrotter(2, h, u_input, g, f)
    u3a::Beam = lietrotter(3, h, u_input, f, g)
    u3b::Beam = lietrotter(3, h, u_input, g, f)
    u4a::Beam = lietrotter(4, h, u_input, f, g)
    u4b::Beam = lietrotter(4, h, u_input, g, f)
    u5a::Beam = lietrotter(5, h, u_input, f, g)
    u5b::Beam = lietrotter(5, h, u_input, g, f)
    u6a::Beam = lietrotter(6, h, u_input, f, g)
    u6b::Beam = lietrotter(6, h, u_input, g, f)
    u::Beam = Beam(8748/1925 * (u6a + u6b) - 9765625/1596672 * (u5a + u5b) + 32768/14175 * (u4a + u4b) 
    - 2187/8960 * (u3a + u3b) + 4/945 * (u2a + u2b) - 1/604800 * (u1a + u1b))
    return u
end

# Time splitting methods: Parallel

weights4 = [-1/6, 2/3]

function tsm4_p(h::Float64, u_input::Beam, f, g)
    results = Vector{Beam}(undef, 6) 
    @threads for i in 1:2
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Beam = zerosbeam()
    for i in 1:2
        u += weights4[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights6 = [1/48, -8/15, 81/80]

function tsm6_p(h::Float64, u_input::Beam, f, g)
    results = Vector{Beam}(undef, 6) 
    @threads for i in 1:3
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Beam = zerosbeam()
    for i in 1:3
        u += weights6[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights8 = [-1/720, 8/45, -729/560, 512/315]

function tsm8_p(h::Float64, u_input::Beam, f, g)
    results = Vector{Beam}(undef, 8) 
    @threads for i in 1:4
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Beam = zerosbeam()
    for i in 1:4
        u += weights8[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights12 = [-1/604800, 4/945, -2187/8960, 32768/14175, -9765625/1596672, 8748/1925]

function tsm12_p(h::Float64, u_input::Beam, f, g)
    results = Vector{Beam}(undef, 12) 
    @threads for i in 1:6
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Beam = zerosbeam()
    for i in 1:6
        u += weights12[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

# Multi-step evolution


function evol(s::Int64, h::Float64, u_input::Beam, f, g)
    u = copy(u_input)
    P = [power(1, u)]
    H = [hamiltonian(1, u)[3]]
    for i in 1:s
        u = tsm12_p(h, u, linear, nonlinear)
        push!(P, power(1, u))
        push!(H, hamiltonian(1, u)[3])
    end
    return [u, P, H]    
end


function evol(s::Int64, h::Float64, u_input::Beam, f, g, times)
    u = copy(u_input)
    P = [power(1, u)]
    H = [hamiltonian(1, u)[3]]
    T = [0.0]
    U = [u_input]
    vec_s = Int.(round.(1/h.*times))
    println(vec_s)
    for i in 1:s
        u = tsm12_p(h, u, linear, nonlinear)
        push!(P, power(1, u))
        push!(H, hamiltonian(1, u)[3])
        if i in vec_s
            push!(T, h*i)
            push!(U, u)
        end
    end
    push!(T, h*s)
    push!(U, u)
    return [P, H, T, U]    
end




 =#