function beam_zero!(u::Beam)
    for j in eachindex(u)
        fill!(u[j], 0)
    end
end

function beam_axpy!(α, x::Beam, y::Beam)
    for j in eachindex(x)
        @. y[j] += α * x[j]
    end
end




# Base functions

function ψ(λ::Int64, μ::Int64, x::Float64, y::Float64)
    return sin(λ * θ * (x + R)) * sin(μ * θ * (y + R))
end

# Discrete Sine Transform

struct DSTPlan
    U::Matrix{ComplexF64}
    plan::FFTW.cFFTWPlan
end

function DSTPlan(L)
    U = zeros(ComplexF64, 2L, 2L)
    plan = plan_fft!(U; flags=FFTW.MEASURE)
    return DSTPlan(U, plan)
end

function dst!(out::Matrix{ComplexF64}, 
              u::Matrix{ComplexF64}, 
              P::DSTPlan)

    U = P.U
    Lloc = size(u,1) + 1

    fill!(U, 0)

    f = 2:Lloc
    b = 2Lloc:-1:Lloc+2

    @views begin
        U[f,f] .= -u
        U[f,b] .=  u
        U[b,f] .=  u
        U[b,b] .= -u
    end

    mul!(U, P.plan, U)

    @views out .= (0.5/Lloc) .* U[2:Lloc, 2:Lloc]

    return nothing
end

function dst(u::Matrix{ComplexF64})
    out = similar(u)
    dst!(out, u, DSTP)
    return out
end



#= function dst(u::Matrix{ComplexF64})
    U = zeros(ComplexF64, (2*L, 2*L))
    f = 2:1:L
    b = 2*L:-1:L+2

    U[f, f] = -u
    U[f, b] =  u
    U[b, f] =  u
    U[b, b] = -u

    return 0.5 * fft(U)[2:L,2:L]/L
end =#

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
    return 2.0*G.*dst(w)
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

function rxy(j::Int64, u_input::Beam)
    rx = (ones(Float64,L-1))'*abs.(u_input[j]).^2*(xl.^2)
    ry = (xl.^2)'*abs.(u_input[j]).^2*(ones(Float64,L-1))
    return [rx ry]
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


#= function tsm12(h::Float64, u_input::Beam, f, g)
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
end =#

weights12 = [-1/604800, 4/945, -2187/8960, 
             32768/14175, -9765625/1596672, 8748/1925]

function tsm12_serial(h::Float64, u_input::Beam, f, g)

    u_out = zerosbeam()
    tmp   = zerosbeam()

    beam_zero!(u_out)

    for k in 1:6

        # f → g
        tmp .= lietrotter(k, h, u_input, f, g)
        beam_axpy!(weights12[k], tmp, u_out)

        # g → f
        tmp .= lietrotter(k, h, u_input, g, f)
        beam_axpy!(weights12[k], tmp, u_out)

    end

    return u_out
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

weights16 = [-1/1828915200, 16/637875, -177147/19712000, 524288/1403325, -6103515625/1494484992, 2834352/175175, -678223072849/26687232000, 8589934592/638512875]

function tsm16_p(h::Float64, u_input::Beam, f, g)
    results = Vector{Beam}(undef, 16) 
    @threads for i in 1:8
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Beam = zerosbeam()
    for i in 1:8
        u += weights16[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

# Multi-step evolution


function evol(s::Int64, h::Float64, u_input::Beam, f, g)
    u = copy(u_input)
    P = [power(1, u)]
    H = [hamiltonian(1, u)[3]]
    for i in 1:s
        u = tsm8_p(h, u, linear, nonlinear)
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
    Tu = [0.0]
    r = [rxy(1,u)]
    U = [u_input]
    vec_s = Int.(round.(1/h.*times))
    println(vec_s)
    for i in 1:s
        u = tsm_12(h, u, linear, nonlinear)
        push!(P, power(1, u))
        push!(H, hamiltonian(1, u)[3])
        push!(T, h*i)
        push!(r, rxy(1, u))
        if i in vec_s
            push!(Tu, h*i)
            push!(U, u)
        end
        println("t: ", h*i)
    end
    push!(Tu, h*s)
    push!(U, u)
    return [T, P, H, r, Tu, U]    
end

function sol2array(u)
    d = length(u)
    U = Array{ComplexF64}(undef, d, N, L-1, L-1)
    for i in 1:d
        for j in 1:N
            for l in 1:L-1
                for m in 1: L-1
                U[i,j,l,m] = u[i][j][l,m]
                end
            end
        end
    end
    return U
end


#= saveHDF5(filename::String, X)
    file = h5open(filename*".h5", "w")
    U = sol2array(X[5])
    write(file, "P", X[1])
    write(file, "H", X[2])
    #write(file, "rxy", X[3])
    write(file, "T", X[4])
    write(file, "U", U)
    close(file)
end
 =#


######################## Graficador ###########################################

nx = ny = 500

Rx = Ry = 12.0

δx = 2 * Rx / nx

δy = 2 * Ry / ny

x_graf = -Rx + δx : δx : Rx - δx

y_graf = -Ry + δy : δy : Ry - δy

Mx = [sin(λ * θ * (x_graf[l] + R)) for l in 1:nx-1, λ in 1:L-1]

My = [sin(μ * θ * (y_graf[m] + R)) for μ in 1:L-1, m in 1:ny-1]

function mapa_color(u, bar)
    
    u_fft = 2/L * dst(u)
    u_interp = abs.(Mx * u_fft * My)
    heatmap(y_graf, x_graf, u_interp', size = (220, 200), colorbar = bar, 
    c=cgrad([:blue, :white,:red, :yellow]),
    xticks=(-10:5:10),#cr =:jet, 
    yticks=(-10:5:10),
    tickfontsize = 5, aspect_ratio=:equal)
    
end

