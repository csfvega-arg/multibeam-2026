# Base functions

function ψ(λ::Int64, μ::Int64, x::Float64, y::Float64)
    return sin(λ * θ * (x + R)) * sin(μ * θ * (y + R))
end

# Discrete Sine Transform

function dst(u::Matrix{ComplexF64})
    U = zeros(ComplexF64, (2*L, 2*L))
    f = 2:1:L
    b = 2*L:-1:L+2

    U[f, f] = -u
    U[f, b] =  u
    U[b, f] =  u
    U[b, b] = -u

    return 0.5 * fft(U)[2:L,2:L]/L
end

function dst(ϕ::Matrix{Float64})
    return real.(dst(complex(ϕ)))
end

# Matrices

function Λ(t::Union{Float64, ComplexF64})
    return Diagonal(exp.(-t * (1:L-1).^2))
end

G = zeros(Float64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        G[λ,μ] = 1.0 /(2 * q + ν * θ^2 * (λ^2 + μ^2))
    end
end

Δ = zeros(Float64, (L-1,L-1))
for λ in 1:L-1
    for μ in 1:L-1
        Δ[λ,μ] = -θ^2 * (λ^2 + μ^2)
    end
end

# Operators

function linear(h::Float64, u_input::Matrix{ComplexF64})
    u_output = zeros(ComplexF64, (L-1,L-1))
    Lambda = Λ(0.5im * σ * θ^2 * h)
    u_output = dst(Lambda * dst(u_input) * Lambda)
    return u_output
end

function dstphi(u_input::Matrix{ComplexF64})
    w = γ .* abs.(u_input).^2 
    return 2.0*G.*dst(w)
end

function phi(u_input::Matrix{ComplexF64})
    return dst(dstphi(u_input))
end

function power(u_input::Matrix{ComplexF64})     
    P = 0.0
    for l in 1:L-1
        for m in 1:L-1
            P += abs(u_input[l,m])^2
        end
    end 
    return P
end

function hamiltonian(u_input::Matrix{ComplexF64})
    ϕ = phi(u_input)
    v = dst(u_input)
    K = 0.0    
    for λ in 1:L-1
        for μ in 1:L-1
            K += 0.25 * σ * θ^2 * (λ^2 + μ^2) * abs(v[λ,μ])^2
        end
    end   
    V = 0.0
    for l in 1:L-1
        for m in 1:L-1
            V += γ * ϕ[l,m] * abs(u_input[l,m])^2
        end
    end
    return [K, V, δ^2*(K - 0.5*V)]
end

function rxy(u_input::Matrix{ComplexF64})
    rx = (ones(Float64,L-1))'*abs.(u_input).^2*(xl.^2)
    ry = (xl.^2)'*abs.(u_input).^2*(ones(Float64,L-1))
    return [rx ry]
end

# Basic integrators

function nonlinear(h::Float64, u_input::Matrix{ComplexF64})
    u_output = zeros(ComplexF64, (L-1, L-1))
    ϕ = phi(u_input)
    Phi = exp.(2.0im * γ * h * ϕ)
    u_output = Phi .* u_input
    return u_output
end

function lietrotter(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u_output = u_input
    u_output = f(h, u_output)
    u_output = g(h, u_output)
    return u_output
end

# Lie-Trotter composition

function lietrotter(s::Int64, h::Float64, u_input::Matrix{ComplexF64}, f, g)
    hs = h/s
    u_output = u_input
    for i in 1:s
        u_output = f(hs, u_output)
        u_output = g(hs, u_output)
    end
    return u_output
end

# Time splitting methods: Serial

function tsm4(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u1a = lietrotter(h, u_input, f, g)
    u1b = lietrotter(h, u_input, g, f)
    u2a = lietrotter(2, h, u_input, f, g)
    u2b = lietrotter(2, h, u_input, g, f)
    return 2/3*(u2a + u2b) -1/6*(u1a + u1b)
end

function tsm6(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u1a::Matrix{ComplexF64} = lietrotter(h, u_input, f, g)
    u1b::Matrix{ComplexF64} = lietrotter(h, u_input, g, f)
    u2a::Matrix{ComplexF64} = lietrotter(2, h, u_input, f, g)
    u2b::Matrix{ComplexF64} = lietrotter(2, h, u_input, g, f)
    u3a::Matrix{ComplexF64} = lietrotter(3, h, u_input, f, g)
    u3b::Matrix{ComplexF64} = lietrotter(3, h, u_input, g, f)
    return 81/80 * (u3a + u3b) - 8/15 * (u2a + u2b) + 1/48 * (u1a + u1b)
end

function tsm8(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u1a::Matrix{ComplexF64} = lietrotter(h, u_input, f, g)
    u1b::Matrix{ComplexF64} = lietrotter(h, u_input, g, f)
    u2a::Matrix{ComplexF64} = lietrotter(2, h, u_input, f, g)
    u2b::Matrix{ComplexF64} = lietrotter(2, h, u_input, g, f)
    u3a::Matrix{ComplexF64} = lietrotter(3, h, u_input, f, g)
    u3b::Matrix{ComplexF64} = lietrotter(3, h, u_input, g, f)
    u4a::Matrix{ComplexF64} = lietrotter(4, h, u_input, f, g)
    u4b::Matrix{ComplexF64} = lietrotter(4, h, u_input, g, f)
    return 512/315 * (u4a + u4b) - 729/560 * (u3a + u3b) + 8/45 * (u2a + u2b) - 1/720 * (u1a + u1b)
end


function tsm12(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u1a::Matrix{ComplexF64} = lietrotter(h, u_input, f, g)
    u1b::Matrix{ComplexF64} = lietrotter(h, u_input, g, f)
    u2a::Matrix{ComplexF64} = lietrotter(2, h, u_input, f, g)
    u2b::Matrix{ComplexF64} = lietrotter(2, h, u_input, g, f)
    u3a::Matrix{ComplexF64} = lietrotter(3, h, u_input, f, g)
    u3b::Matrix{ComplexF64} = lietrotter(3, h, u_input, g, f)
    u4a::Matrix{ComplexF64} = lietrotter(4, h, u_input, f, g)
    u4b::Matrix{ComplexF64} = lietrotter(4, h, u_input, g, f)
    u5a::Matrix{ComplexF64} = lietrotter(5, h, u_input, f, g)
    u5b::Matrix{ComplexF64} = lietrotter(5, h, u_input, g, f)
    u6a::Matrix{ComplexF64} = lietrotter(6, h, u_input, f, g)
    u6b::Matrix{ComplexF64} = lietrotter(6, h, u_input, g, f)
    u::Matrix{ComplexF64} = 8748/1925 * (u6a + u6b) - 9765625/1596672 * (u5a + u5b) + 32768/14175 * (u4a + u4b) 
    - 2187/8960 * (u3a + u3b) + 4/945 * (u2a + u2b) - 1/604800 * (u1a + u1b)
    return u
end

# Time splitting methods: Parallel

weights4 = [-1/6, 2/3]

function tsm4_p(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    results = Vector{Matrix{ComplexF64}}(undef, 4) 
    @threads for i in 1:2
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Matrix{ComplexF64} = zeros(ComplexF64, (L-1,L-1))
    for i in 1:2
        u += weights4[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights6 = [1/48, -8/15, 81/80]

function tsm6_p(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    results = Vector{Matrix{ComplexF64}}(undef, 6) 
    @threads for i in 1:3
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Matrix{ComplexF64} = zeros(ComplexF64, (L-1,L-1))
    for i in 1:3
        u += weights6[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights8 = [-1/720, 8/45, -729/560, 512/315]

function tsm8_p(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    results = Vector{Matrix{ComplexF64}}(undef, 8) 
    @threads for i in 1:4
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Matrix{ComplexF64} = zeros(ComplexF64, (L-1,L-1))
    for i in 1:4
        u += weights8[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights12 = [-1/604800, 4/945, -2187/8960, 32768/14175, -9765625/1596672, 8748/1925]

function tsm12_p(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    results = Vector{Matrix{ComplexF64}}(undef, 12) 
    @threads for i in 1:6
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Matrix{ComplexF64} = zeros(ComplexF64, (L-1,L-1))
    for i in 1:6
        u += weights12[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

weights16 = [-1/1828915200, 16/637875, -177147/19712000, 524288/1403325, -6103515625/1494484992, 2834352/175175, -678223072849/26687232000, 8589934592/638512875]

function tsm16_p(h::Float64, u_input::Matrix{ComplexF64}, f, g)
    results = Vector{Matrix{ComplexF64}}(undef, 16) 
    @threads for i in 1:8
        # Se asignan las evaluaciones de la función 'lietrotter' para los diferentes casos
        results[2*i-1] = lietrotter(i, h, u_input, f, g)
        results[2*i] = lietrotter(i, h, u_input, g, f)
    end
    u::Matrix{ComplexF64} = zeros(ComplexF64, (L-1,L-1))
    for i in 1:8
        u += weights16[i] * (results[2*i-1] + results[2*i])
    end
    return u
end

# Multi-step evolution

function evol(s::Int64, h::Float64, u_input::Matrix{ComplexF64}, f, g)
    u = copy(u_input)
    P = [power(u)]
    H = [hamiltonian(u)[3]]
    for i in 1:s
        u = tsm6_p(h, u, linear, nonlinear)
        push!(P, power(u))
        push!(H, hamiltonian(u)[3])
    end
    return [u, P, H]    
end


function evol(s::Int64, h::Float64, u_input::Matrix{ComplexF64}, f, g, times)
    u = copy(u_input)
    P = [power(u)]
    H = [hamiltonian(u)[3]]
    T = [0.0]
    Tu = [0.0]
    r = [rxy(u)]
    U = [u_input]
    vec_s = Int.(round.(1/h.*times))
    println(vec_s)
    for i in 1:s
        u = tsm6_p(h, u, linear, nonlinear)
        push!(P, power(u))
        push!(H, hamiltonian(u)[3])
        push!(T, h*i)
        push!(r, rxy(u))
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
    U = Array{ComplexF64}(undef, d, L-1, L-1)
    for i in 1:d
        for l in 1:L-1
            for m in 1: L-1
            U[i, l,m] = u[i][l,m]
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

Rx = Ry = 9.0

δx = 2 * Rx / nx

δy = 2 * Ry / ny

x_graf = -Rx + δx : δx : Rx - δx

y_graf = -Ry + δy : δy : Ry - δy

Mx = [sin(λ * θ * (x_graf[l] + R)) for l in 1:nx-1, λ in 1:L-1]

My = [sin(μ * θ * (y_graf[m] + R)) for μ in 1:L-1, m in 1:ny-1]

function guardar_matriz(u, archivo = "../articulo/graficos/mapa_color.dat")
    u_fft = 2 / L * dst(u)
    u_interp = abs.(Mx * u_fft * My)
    open(archivo, "w") do file
        # Escribir comentarios con los parámetros de la corrida
        println(file, "# Ejemplo 5.1.2: vórtice estable")
        for j in 1:nx-1
            for k in 1:ny-1
                println(file, x_graf[j], " ", y_graf[k], " ", u_interp[j,k])
            end
        end
    end
end

archivo = "../articulo/graficos/mapa_color.dat"

open(archivo, "w") do file
    # Escribir comentarios con los parámetros de la corrida
    println(file, "# Ejemplo 5.1.2: vórtice estable")
end

function mapa_color(u, b = true)
    u_fft = 2 / L * dst(u)
    u_interp = abs.(Mx * u_fft * My)
    tick_vals = -8:4:8  # Valores de los ticks
    tick_labels = [L"{%$i}" for i in tick_vals]
    ticks_xy = (tick_vals, tick_labels)


    p = heatmap(
        y_graf, x_graf, u_interp',
        size = (400, 440),
        colorbar = b,
        c = cgrad([:blue, :white, :red, :yellow]),
        xticks = ticks_xy,
        yticks = ticks_xy,
        # xaxis = nothing,  # Desactiva el eje X (línea + label)
        # yaxis = nothing,  # Desactiva el eje Y (línea + label)
        # framestyle = :none,
        grid = false,
        titlefont = font(14, "Computer Modern"),  # Fuente LaTeX
        guidefont = font(14, "Computer Modern"),  # Fuente para ejes
        tickfont = font(14, "Computer Modern"),   # Fuente para ticks
        aspect_ratio = :equal
    )

    display(p)  # esto debería abrir el gráfico en una ventana (en Mac, Linux o Windows)
    
    return p
end

#= using Plots

function mapa_color(u, bar)
    u_fft = 2 / L * dst(u)
    u_interp = abs.(Mx * u_fft * My)

    tick_vals = -10:5:10  # Valores de los ticks

    # Usamos PGFPlotsX y LaTeX para los ticks
    xticks = [(x, L"$\displaystyle $ * string(x) * L"$") for x in tick_vals]
    yticks = [(x, L"$\displaystyle $ * string(x) * L"$") for x in tick_vals]

    p = heatmap(
        y_graf, x_graf, u_interp',
        size = (220, 200),
        colorbar = bar,
        c = cgrad([:blue, :white, :red, :yellow]),
        xticks = xticks,
        yticks = yticks,
        tickfontsize = 5,
        aspect_ratio = :equal
    )

    display(p)
    return p
end =#

archivo = "../articulo/graficos/ejemplo_512_uvsr.dat"

function perfil(r)
    open(archivo, "w") do file
        # Escribir comentarios con los parámetros de la corrida
        println(file, "# Ejemplo 5.1.2: vórtice estable")
        for l in 256:r
            println(file, xl[l], " ",  abs.(usol[6][1][256, l]), " ",  abs.(usol[6][2][256, l]), " ",  abs.(usol[6][3][256, l]))
        end
    end
end