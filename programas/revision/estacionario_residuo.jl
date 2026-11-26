# Sección 5.2 (revisión): flujo de gradiente con cálculo del residuo estacionario
#
#   R(t) = ( ||∂_t v||^2 + ||∂_t φ||^2 )^{1/2}      (Observación 3.2(b) del artículo)
#
# donde ∂_t v y ∂_t φ son los lados derechos de (grad_desc):
#   ∂_t v = 1/2 σ Δv + 2γ φ v + (E/P) v,     ∂_t φ = 1/2 ν Δφ - q φ + γ |v|^2.
# Los laplacianos se evalúan con la DST y las normas con la misma cuadratura que P y E.
#
# Uso (desde esta carpeta):
#   julia -t 4 estacionario_residuo.jl  h  tf  c  dato  salida.txt  [L  R]
#     h      paso temporal (en el artículo, 0.01)
#     tf     tiempo final (en el artículo, 16)
#     c      constante de φ0 = c|v0|; "opt" elige la c que minimiza J(v0, c|v0|)
#     dato   "vortice" (dato de la Sección 5.1.2) o "radial" (gaussiana de igual potencia)
#     salida archivo de texto con columnas: t  P  E  J  r_x  R(t)
#     L, R   (opcionales) grilla y dominio; por defecto L = 128, R = 20 como en el artículo
#
# Usa ModuloEstacionario.jl sin modificarlo (esquema externo de orden 8 y B de orden 6).

using LinearAlgebra, FFTW, Base.Threads, DelimitedFiles, Printf

const N = 1
const R = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 20.0
const L = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 128

struct Beam
    u::Array{ComplexF64, 3}
    phi::Matrix{Float64}
end

const nu = 500.0
const q = 2.0
const sigma = 1.0
const gamma = 1.0

include(joinpath(@__DIR__, "..", "ModuloEstacionario.jl"))

h    = parse(Float64, ARGS[1])
tf   = parse(Float64, ARGS[2])
carg = ARGS[3]
dato = ARGS[4]
salida = ARGS[5]

# Dato inicial
a, beta = 2.5, 3.5
if dato == "vortice"
    u0 = [a * (x + im * y) * exp(-(x^2 + y^2) / beta^2) for x in xl, y in ym]
elseif dato == "radial"
    atil = a * beta / sqrt(2)          # misma potencia que el vórtice
    u0 = [atil * exp(-(x^2 + y^2) / beta^2) + 0.0im for x in xl, y in ym]
else
    error("dato debe ser \"vortice\" o \"radial\"")
end

# Elección de c: J(v0, c|v0|) es cuadrático en c
Jc(c) = J(u0, c .* abs.(u0))
if carg == "opt"
    J0_, J1_, J2_ = Jc(0.0), Jc(1.0), Jc(2.0)
    d2 = (J2_ - 2J1_ + J0_) / 2
    b1 = -(J1_ - J0_ - d2)
    c = b1 / (2d2)
else
    c = parse(Float64, carg)
end
phi0 = c .* abs.(u0)
const p = P(u0, phi0)

# Laplaciano espectral con condiciones de Dirichlet
function lap(f::Matrix{ComplexF64})
    w = dst(f)
    return dst(-(Lap * w + w * Lap))
end
lap(f::Matrix{Float64}) = real(lap(f .+ 0.0im))

# Residuo estacionario (Observación 3.2(b))
function residuo(u::Matrix{ComplexF64}, phi::Matrix{Float64})
    ener = E(u, phi)
    rv   = 0.5 * sigma .* lap(u) .+ 2 * gamma .* phi .* u .+ (ener / p) .* u
    rphi = 0.5 * nu .* lap(phi) .- q .* phi .+ gamma .* abs2.(u)
    return sqrt(delta^2 * (sum(abs2, rv) + sum(abs2, rphi)))
end

@printf("dato = %s, c = %.4f, J(v0,phi0) = %.4f, P = %.4f\n", dato, c, J(u0, phi0), p)
J(u0, phi0) < 0 || println("ATENCIÓN: J(v0,phi0) >= 0")

steps = round(Int, tf / h)
h = tf / steps
u, phi = u0, phi0
filas = [0.0 P(u, phi) E(u, phi) J(u, phi) rxy(u) residuo(u, phi)]
t0 = time()
for i in 1:steps
    global u, phi = tsm(h, (u, phi))
    global filas = vcat(filas, [h*i P(u, phi) E(u, phi) J(u, phi) rxy(u) residuo(u, phi)])
    if i % max(1, steps ÷ 20) == 0
        @printf("t = %6.2f   J = %.6f   R = %.3e   (%.0f s)\n", h*i, filas[end, 4], filas[end, 6], time() - t0)
        flush(stdout)
    end
end
open(salida, "w") do io
    println(io, "# dato = $dato, c = $c, h = $h, tf = $tf, R = $R, L = $L")
    println(io, "# t  P  E  J  r_x  R(t)")
    writedlm(io, filas)
end
println("Listo: ", salida)
