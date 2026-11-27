# Error vs. tiempo de cálculo para distintos órdenes (Reviewer 1, punto 5), problema de la Sección 5.1.2.
#
# Uso (desde esta carpeta):
#   julia -t NHILOS error_cpu.jl  L  R  zf  nrep  salida.txt
# Métodos: Strang (S_A(h/2) S_B(h) S_A(h/2), referencia estándar de orden 2) y la extrapolación de
# Lie-Trotter de orden p = 2k (k = 1, 2, 3, 4, 6, 8; para k = 1 es el promedio de los dos Lie-Trotter).
# Pasos h = zf/2^j. Para cada método y cada h se integra hasta z = zf, se mide el tiempo (mediana,
# mínimo y desviación estándar de nrep repeticiones) y el error L^2 relativo respecto de una solución
# de referencia en la misma grilla. Para cada método se deja de achicar h cuando el error baja de 1e-12.
# Referencia: orden 8 con h = zf/256. (Con orden 16 los pesos de extrapolación amplifican el redondeo:
# 2*sum|c_i| = 119, contra 6 para orden 8.) Se informa además la distancia entre la referencia y otras
# dos soluciones muy precisas, que acota su error.
# Columnas de salida: metodo(0 = Strang)  p  k  hilos  h  pasos  evals_A  evals_B  t_mediana  t_min  t_desvio  error
# evals_A, evals_B: evaluaciones de cada subflujo por paso. Con k hilos, cada paso de la extrapolación
# tarda lo que 2k subpasos de Lie-Trotter (Subsección 4.3).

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
# Strang: S_A(h/2) S_B(h) S_A(h/2), con A el flujo lineal y B el no lineal
strang(h, u, f, g) = f(0.5*h, g(h, f(0.5*h, u)))
esquemas = Dict(2=>tsm2_p, 4=>tsm4_p, 6=>tsm6_p, 8=>tsm8_p, 12=>tsm12_p, 16=>tsm16_p)

function integrar(tsm, h, zf)
    u = copy(u0)
    for _ in 1:round(Int, zf/h)
        u = tsm(h, u, linear, nonlinear)
    end
    return u
end

println("hilos: ", nthreads())
integrar(tsm4_p, zf/2, zf); integrar(strang, zf/2, zf)      # compilación
uref = integrar(tsm8_p, zf/256, zf)
nref = norm(uref)
for (p, j) in ((6, 8), (12, 7))
    @printf("distancia entre la referencia y orden %d con h = zf/%d: %.2e\n", p, 2^j,
            norm(integrar(esquemas[p], zf/2^j, zf) - uref)/nref)
end
flush(stdout)

metodos = [(0, 2), (1, 2), (1, 4), (1, 6), (1, 8), (1, 12), (1, 16)]   # (0, 2) = Strang
filas = zeros(0, 12)
for (tipo, p) in metodos
    k = p ÷ 2
    esquema = tipo == 0 ? strang : esquemas[p]
    eA, eB = tipo == 0 ? (2, 1) : (k*(k+1), k*(k+1))
    for j in 2:9
        h = zf/2^j
        tiempos = Float64[]
        local u
        for _ in 1:nrep
            t0 = time_ns()
            u = integrar(esquema, h, zf)
            push!(tiempos, (time_ns() - t0)/1e9)
        end
        err = norm(u - uref)/nref
        global filas = vcat(filas, [tipo p k nthreads() h 2^j eA eB median(tiempos) minimum(tiempos) std(tiempos) err])
        @printf("%s p=%2d h=%.5f  t=%.3f s (min %.3f, ±%.3f)  error=%.2e\n", tipo == 0 ? "Strang" : "extrap",
                p, h, median(tiempos), minimum(tiempos), std(tiempos), err)
        flush(stdout)
        err < 1e-12 && break
    end
end
open(salida, "w") do io
    println(io, "# L=$L R=$R zf=$zf nrep=$nrep hilos=$(nthreads()); referencia: orden 8, h=zf/256")
    println(io, "# metodo(0=Strang)  p  k  hilos  h  pasos  evals_A  evals_B  t_mediana  t_min  t_desvio  error")
    writedlm(io, filas)
end
println("Listo: ", salida)
