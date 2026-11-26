# Corrida de evolución de un haz (vórtice n = 1) con ModuleEvolutionOneBeam.jl, para la revisión.
#
# Uso (desde esta carpeta):
#   julia -t 4 evolucion.jl  L  R  nu  a  beta  h  zf  orden  eps  m  prefijo
#     L, R          grilla de (L-1)x(L-1) puntos en [-R,R]^2
#     nu, a, beta   parámetro no local y dato inicial u0 = a (x+iy) exp(-r^2/beta^2)
#     h, zf, orden  paso, z final y orden del esquema (4, 6, 8, 12 o 16)
#     eps, m        perturbación controlada: u0 * (1 + eps*cos(m*alpha)); eps = 0 sin perturbar
#     prefijo       se escriben prefijo_serie.txt y prefijo_final.jld2
#
# prefijo_serie.txt tiene columnas: z  dP/P0  dH/H0  r_x  max|u|^2  A1 A2 A3 A4
# donde A_m es la amplitud relativa del modo azimutal m de |u|^2 sobre el círculo r = beta/sqrt(2).
# prefijo_final.jld2 guarda los coeficientes del desarrollo en senos de u(z final), para comparar grillas.

using FFTW, LinearAlgebra, Base.Threads, DelimitedFiles, Printf, JLD2

const L::Int64 = parse(Int, ARGS[1])
R::Float64 = parse(Float64, ARGS[2])
δ = 2*R/L
θ = π/(2*R)
xl = -R+δ:δ:R-δ
ym = -R+δ:δ:R-δ
σ = 1.0
γ = 1.0
q = 2
ν = parse(Float64, ARGS[3])
a = parse(Float64, ARGS[4])
β = parse(Float64, ARGS[5])
h = parse(Float64, ARGS[6]); zf = parse(Float64, ARGS[7]); ord = parse(Int, ARGS[8])
ε = parse(Float64, ARGS[9]); mpert = parse(Int, ARGS[10]); prefijo = ARGS[11]

u0 = zeros(ComplexF64, (L-1,L-1))
for l in 1:L-1, m in 1:L-1
    x, y = xl[l], ym[m]
    u0[l, m] = a * (x + 1.0im * y) * exp(-(x^2 + y^2)/β^2) * (1 + ε * cos(mpert * atan(y, x)))
end

macro L_str(s) s end   # sustituto de LaTeXStrings: el módulo solo lo usa al graficar
# Al cargarse, el módulo escribe ../articulo/graficos/mapa_color.dat: se carga desde una carpeta temporal
let tmp = mktempdir()
    mkpath(joinpath(tmp, "articulo", "graficos")); mkpath(joinpath(tmp, "x"))
    cd(() -> include(joinpath(@__DIR__, "..", "ModuleEvolutionOneBeam.jl")), joinpath(tmp, "x"))
end

esquemas = Dict(4=>tsm4_p, 6=>tsm6_p, 8=>tsm8_p, 12=>tsm12_p, 16=>tsm16_p)
tsm = esquemas[ord]

# Modos azimutales de |u|^2 sobre un círculo, evaluando el desarrollo en senos
K = 128
r0 = β/sqrt(2)
α = [2π*(k-1)/K for k in 1:K]
Sx = [sin(λ*θ*(r0*cos(t) + R)) for t in α, λ in 1:L-1]
Sy = [sin(μ*θ*(r0*sin(t) + R)) for t in α, μ in 1:L-1]
function modos(u)
    c = (2/L) .* dst(u)                       # coeficientes en la base de senos
    vals = [abs2(dot(Sx[k, :], c * Sy[k, :])) for k in 1:K]
    F = fft(vals)
    return [abs(F[m+1])/abs(F[1]) for m in 1:4]
end

n = round(Int, zf/h)
u = copy(u0); P0 = power(u); H0 = hamiltonian(u)[3]
fila(z, u) = [z (power(u)-P0)/P0 (hamiltonian(u)[3]-H0)/H0 sqrt(rxy(u)[1]/sum(abs2, u)) maximum(abs2.(u)) modos(u)...]
filas = fila(0.0, u)
t0 = time()
for i in 1:n
    global u = tsm(h, u, linear, nonlinear)
    global filas = vcat(filas, fila(h*i, u))
    if i % max(1, n ÷ 10) == 0
        @printf("z = %.2f  (%.0f s)\n", h*i, time()-t0); flush(stdout)
    end
end
open(prefijo * "_serie.txt", "w") do io
    println(io, "# L=$L R=$R nu=$ν a=$a beta=$β h=$h zf=$zf orden=$ord eps=$ε m=$mpert")
    println(io, "# z  dP/P0  dH/H0  r_x  max|u|^2  A1  A2  A3  A4")
    writedlm(io, filas)
end
jldsave(prefijo * "_final.jld2"; coef = (2/L) .* dst(u), L = L, R = R, z = zf)
println("Listo en ", round(time()-t0, digits=1), " s")
