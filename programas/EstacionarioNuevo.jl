using LinearAlgebra
using Plots
using FFTW
using Distributed
using BenchmarkTools
using Base.Threads
using JLD2
using Printf

# Parámetros de discretización

const N = 1  # B = N
const R = 20.0
const L = 128

const U_buffer = zeros(ComplexF64, 2L, 2L)
out = zeros(ComplexF64, L-1, L-1)
const fft_plan = plan_fft(U_buffer)

struct Beam
    u::Array{ComplexF64, 3}
    phi:: Matrix{Float64}
end


# Parámetros del problema
const nu = 500.0
const q = 2.0
const sigma = 1.0
const gamma = 1.0

#p = 440.0

include("ModuloEstacionario.jl")
include("ModuloNuevo.jl")

#Inicialización
function u_vor(x, y)
    return a * (x + im * y) * exp(- (x^2 + y^2) / beta^2)
    #return a/cosh(sqrt(x^2 + 4 * y^2)) + 0.0im
    #return a * beta * exp(- (x^2 + y^2) / beta^2)/sqrt(2)
end

function phi_vor(x, y)
    return 1 / (5 * q) * abs(u_vor(x, y))
end

function initialize_u_phi(u_e, phi_e, xl, ym)
    u0 = [u_e(x, y) for x in xl, y in ym]
    phi0 = [phi_e(x, y) for x in xl, y in ym]
    return u0, phi0
end

a, beta = 2.5, 3.5
#a = 20.0
u0, phi0 = initialize_u_phi(u_vor, phi_vor, xl, ym)
u0 = u0.+0.0im 
#phi0 = Phi_function(u0)

p = P(u0, phi0)


function simulate(u0, phi0, h, steps)
    t = 0.0
    T_sol = [t]   # Almacena tiempo
    U_sol = [u0]  # Almacena u
    Phi_sol = [phi0]  # Almacena u
    u_phi = (u0, phi0)

    t_start = time()  # Tiempo inicial

    for i in 1:steps
        t += h
        u, phi = tsm(h, u_phi)  # Usa la versión paralelizada de tsm
        push!(T_sol, t)
        push!(U_sol, u)
        push!(Phi_sol, phi)
        u_phi = (u,phi)
    end

    t_end = time()  # Tiempo final
    println("\nTiempo de CPU: $(t_end - t_start) s")

    return T_sol, U_sol, Phi_sol
end

function simulate(u0, phi0, h, steps, times)
    t = 0.0
    T_sol = [t]                    # Almacena tiempo
    U_sol = [u0]                   # Almacena u
    Phi_sol = [phi0]               # Almacena u
    u_phi = (u0, phi0)

    vec_s = Int.(round.(1/h.*times))

    P_sol = [P(u0,phi0)]
    E_sol = [E(u0,phi0)]
    J_sol = [J(u0,phi0)]
    R_sol = [rxy(u0)]

    t_start = time()               # Tiempo inicial de corrida

    for i in 1:steps
        t += h
        u, phi = tsm(h, u_phi)  # Usa la versión paralelizada de tsm
        push!(T_sol, t)
        push!(P_sol, P(u, phi ))
        push!(E_sol, E(u, phi ))
        push!(J_sol, J(u, phi ))
        push!(R_sol, rxy(u))
        if i in vec_s
            push!(U_sol, u)
            push!(Phi_sol, phi)
        end
        @printf "\nstep %4i , t: %.2e" i h*i
        u_phi = (u, phi)
    end
    
    u, phi = u_phi
    push!(U_sol, u)
    push!(Phi_sol, phi)
    
    t_end = time()  # Tiempo final
    println("\nTiempo de CPU: $(t_end - t_start) s")

    return T_sol, P_sol, E_sol, J_sol, R_sol, U_sol, Phi_sol
end


println("Tamaño de la región de integración: ", R)

println("Número de puntos de discretización: ", L-1)

println("Parámetros del cristal:")

println("ν: ", nu, " q: ", q)

print("Tiempo de integración: ")

input = readline()

tf = parse(Float64, input)  # Convierte la entrada a Float64

print("Paso temporal: ")

input = readline()

h = parse(Float64, input)  # Convierte la entrada a Float64

steps = Int(round(tf/h))

h = tf/steps

println("Número de pasos:", steps)

Solucion = simulate(u0, phi0, h, steps, (0.5:0.5:19.5));

nf = length(Solucion[5]) # ultima foto

tiempos = Solucion[1]

Pot = Solucion[2] #[P(Solucion[2][k],Solucion[3][k])/p-1 for k in 1:steps+1]

Ener = Solucion[3] #[E(Solucion[2][k],Solucion[3][k]) for k in 1:steps+1]

Jvar = Solucion[4] #[J(Solucion[2][k],Solucion[3][k]) for k in 1:steps+1]

Rx = Solucion[5]

gP = plot(tiempos, Pot, label="P", xlabel="t", ylabel="P(v)", title = "Gráficos de P", size = (width = 900, height = 600))

gE = plot(tiempos, Ener, label="E", xlabel="t", ylabel="E(v)", title = "Gráficos de E")

gJ = plot(tiempos, Jvar, label="J", xlabel="t", ylabel="J(v)", title = "Gráficos de J")

gR = plot(tiempos, Rx, label="rx", xlabel="t", ylabel="rx(v)", title = "Gráficos de rx")

plot(gP, gE, gJ, gR, layout=grid(4,1))

#= heatmap(ym,xl, abs.(transpose(Solucion[5][nf])), size = (200, 200), colorbar = false, cr =:jet, tickfontsize = 6) =#

mapa_color(Solucion[6][end], true)