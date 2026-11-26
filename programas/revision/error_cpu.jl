# Error vs. tiempo de cálculo para distintos órdenes (Reviewer 1, punto 5), problema de la Sección 5.1.2.
#
# Uso (desde esta carpeta):
#   julia -t 8 error_cpu.jl  L  R  zf  nrep  salida.txt
# Para cada orden p = 2k (k = 1,...,8) y cada paso h se integra hasta z = zf, se mide el tiempo
# (mediana y desviación estándar de nrep repeticiones) y el error L^2 relativo respecto de una
# solución de referencia en la misma grilla (orden 16, h = 1/64).
# Columnas de salida: p  k  hilos  h  pasos  evaluaciones_por_paso  t_mediana  t_desvio  error
# Con k hilos disponibles, cada paso tarda lo que 2k subpasos de Lie-Trotter (Subsección 4.3).

using FFTW, LinearAlgebra, Base.Threads, DelimitedFiles, Printf, JLD2, Statistics

const L::Int64 = parse(Int, ARGS[1])
R::Float64 = parse(Float64, ARGS[2])
zf = parse(Float64, ARGS[3]); nrep = parse(Int, ARGS[4]); salida = ARGS[5]
δ = 2*R/L
θ = π/(2*R)
xl = -R+δ:δ:R-δ
ym = -R+δ:δ:R-δ
σ = 1.0; γ = 1.0; q = 2; ν = 500.0; a = 2.5; β = 3.5
u0 = [a * (x + 1.0im*y) * exp(-(x^2 + y^2)/β^2) for x in xl, y in ym]

macro L_str(s) s end   # sustituto de LaTeXStrings: el módulo solo lo usa al graficar
# Al cargarse, el módulo escribe ../articulo/graficos/mapa_color.dat: se carga desde una carpeta temporal
let tmp = mktempdir()
    mkpath(joinpath(tmp, "articulo", "graficos")); mkpath(joinpath(tmp, "x"))
    cd(() -> include(joinpath(@__DIR__, "..", "ModuleEvolutionOneBeam.jl")), joinpath(tmp, "x"))
end

# Orden 2 (k = 1): promedio de los dos Lie-Trotter
tsm2_p(h, u, f, g) = 0.5 .* (lietrotter(1, h, u, f, g) .+ lietrotter(1, h, u, g, f))
esquemas = Dict(2=>tsm2_p, 4=>tsm4_p, 6=>tsm6_p, 8=>tsm8_p, 12=>tsm12_p, 16=>tsm16_p)

function integrar(tsm, h, zf)
    u = copy(u0)
    for _ in 1:round(Int, zf/h)
        u = tsm(h, u, linear, nonlinear)
    end
    return u
end

println("hilos: ", nthreads())
integrar(tsm4_p, zf/2, zf)                       # compilación
uref = integrar(tsm16_p, 1/64, zf)
nref = norm(uref)

ordenes = [2, 4, 6, 8, 12, 16]
pasos_h = [0.5, 0.25, 0.125, 0.0625, 0.03125]
filas = zeros(0, 9)
for p in ordenes, h in pasos_h
    k = p ÷ 2
    tiempos = Float64[]
    local u
    for _ in 1:nrep
        t0 = time_ns()
        u = integrar(esquemas[p], h, zf)
        push!(tiempos, (time_ns() - t0)/1e9)
    end
    err = norm(u - uref)/nref
    global filas = vcat(filas, [p k nthreads() h round(Int, zf/h) k*(k+1) median(tiempos) std(tiempos) err])
    @printf("p=%2d h=%.5f  t=%.3f s (±%.3f)  error=%.2e\n", p, h, median(tiempos), std(tiempos), err)
    flush(stdout)
end
open(salida, "w") do io
    println(io, "# L=$L R=$R zf=$zf nrep=$nrep hilos=$(nthreads()); referencia: orden 16, h=1/64")
    println(io, "# p  k  hilos  h  pasos  evals_por_paso  t_mediana  t_desvio  error")
    writedlm(io, filas)
end
println("Listo: ", salida)
