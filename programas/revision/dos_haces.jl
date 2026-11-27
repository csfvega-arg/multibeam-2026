# Interacción de dos haces (Sección 5.1.3) con ModuleEvolution.jl, para verificar los parámetros de las
# Figs. fig: two_beams y fig: PyHtwo.
#
# Uso (desde esta carpeta):
#   julia -t NHILOS dos_haces.jl  L  R  h  zf  orden  perfil  prefijo  [mitad]
#     perfil: gauss (f(r) = exp(-r^2)) o sech (f(r) = sech(r))
#     mitad:  si se agrega, se usa phi a la mitad (como ModuleEvolution2.jl), para comparar
# Datos iniciales del pie de la figura: a = 3, beta = 4.5, r1 = -r2 = (10, 0), v1 = -v2 = (0.05, 0.05),
# nu = 500, q = 2, sigma = gamma = 1.
# Salidas:
#   prefijo_serie.txt: z, dP1/P1(0), dH/H(0) (H = hamiltonian(1, u)[3] del módulo, como en la figura),
#                      centroide (x, y) de |u1|^2, max|u1|
#   prefijo_z<z>.jld2: coeficientes de u1 y u2 en z = 100, 200 (y al final)

using FFTW, LinearAlgebra, Base.Threads, Printf, JLD2

const N::Int64 = 2
const L::Int64 = parse(Int, ARGS[1])
R::Float64 = parse(Float64, ARGS[2])
h = parse(Float64, ARGS[3]); zf = parse(Float64, ARGS[4]); orden = parse(Int, ARGS[5])
perfil = ARGS[6]; prefijo = ARGS[7]
mitad = length(ARGS) >= 8 && ARGS[8] == "mitad"

RMatrix = Matrix{Float64}
CMatrix = Matrix{ComplexF64}
Beam = Vector{CMatrix}
zerosbeam() = Beam([zeros(ComplexF64, (L-1, L-1)) for _ in 1:N])

δ = 2*R/L
θ = π/(2*R)
xl = -R+δ:δ:R-δ
ym = -R+δ:δ:R-δ

σ = [1.0, 1.0]; γ = [1.0, 1.0]; ν = 500.0; q = 2
a = 3.0; β = 4.5
rc = [10.0 0.0; -10.0 0.0]
vc = [0.05 0.05; -0.05 -0.05]
f(s) = perfil == "gauss" ? exp(-s^2) : sech(s)
u0 = Beam([[a * f(hypot(x - rc[j,1], y - rc[j,2])/β) *
            exp(1.0im*(vc[j,1]*(x - rc[j,1]) + vc[j,2]*(y - rc[j,2]))) for x in xl, y in ym] for j in 1:N])

include(joinpath(@__DIR__, "..", "ModuleEvolution.jl"))
const DSTP = DSTPlan(L)
# El dst del módulo usa un buffer global (DSTP.U) y no es seguro con varios hilos (los tsm*_p calculan
# en paralelo y se pisan el buffer: con -t 2 la solución da NaN). Se reemplaza por una versión que
# reserva su propio buffer, con la misma normalización.
function dst(u::Matrix{ComplexF64})
    U = zeros(ComplexF64, 2L, 2L)
    f = 2:L; b = 2L:-1:L+2
    @views begin
        U[f, f] .= -u; U[f, b] .= u; U[b, f] .= u; U[b, b] .= -u
    end
    return (0.5/L) .* fft(U)[2:L, 2:L]
end
mitad && (G .*= 0.5)

esquemas = Dict(4=>tsm4_p, 6=>tsm6_p, 8=>tsm8_p, 12=>tsm12_p, 16=>tsm16_p)
tsm = esquemas[orden]

function diagnostico(u)
    w = abs2.(u[1]); s = sum(w)
    xc = sum(w .* xl)/s
    yc = sum(w .* transpose(ym))/s
    return power(1, u), hamiltonian(1, u)[3], xc, yc, sqrt(maximum(w))
end

pasos = round(Int, zf/h)
P0, H0, = diagnostico(u0)
filas = [0.0 0.0 0.0 diagnostico(u0)[3:5]...]
u = u0
guardar = Dict(round(Int, 100/h) => 100, round(Int, 200/h) => 200, pasos => round(Int, zf))
t0 = time()
for n in 1:pasos
    global u = tsm(h, u, linear, nonlinear)
    P, H, xc, yc, mx = diagnostico(u)
    global filas = vcat(filas, [n*h (P - P0)/P0 (H - H0)/H0 xc yc mx])
    if haskey(guardar, n)
        jldsave(prefijo * "_z$(guardar[n]).jld2"; coef1 = (2/L) .* dst(u[1]), coef2 = (2/L) .* dst(u[2]), L = L, R = R, z = n*h)
    end
    if n % max(1, pasos ÷ 20) == 0
        @printf("z = %.2f  (%.0f s)  centro = (%.2f, %.2f)  max|u1| = %.3f\n", n*h, time() - t0, xc, yc, mx)
        flush(stdout)
    end
end
open(prefijo * "_serie.txt", "w") do io
    println(io, "# L=$L R=$R h=$h zf=$zf orden=$orden perfil=$perfil mitad=$mitad")
    println(io, "# z  dP1/P1  dH/H0  xc  yc  max|u1|")
    for i in 1:size(filas, 1)
        println(io, join(filas[i, :], "\t"))
    end
end
@printf("Listo en %.1f s\n", time() - t0)
