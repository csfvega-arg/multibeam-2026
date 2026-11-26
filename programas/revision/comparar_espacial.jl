# Convergencia espacial y efecto del dominio (Reviewer 1, punto 7), a partir de archivos *_final.jld2
# escritos por evolucion.jl.
#
# Uso:
#   julia comparar_espacial.jl  W  ref.jld2  otro1.jld2  otro2.jld2 ...
# Compara cada solución con la de referencia evaluando |u| (y u) en la ventana [-W,W]^2
# (201 x 201 puntos) mediante el desarrollo en senos de cada una. Sirve tanto para distinto L
# con el mismo R (convergencia espacial) como para distinto R (efecto del dominio).

using JLD2, LinearAlgebra, Printf

W = parse(Float64, ARGS[1])
xs = range(-W, W, length = 201)

function evaluar(archivo)
    d = load(archivo)
    c, L, R = d["coef"], d["L"], d["R"]
    θ = π/(2R)
    S = [sin(λ*θ*(x + R)) for x in xs, λ in 1:L-1]
    return S * c * transpose(S), L, R
end

uref, Lr, Rr = evaluar(ARGS[2])
@printf("referencia: L = %d, R = %.1f\n", Lr, Rr)
println("# L  R  error_relativo_u  error_relativo_|u|")
for f in ARGS[3:end]
    u, L, R = evaluar(f)
    e1 = norm(u - uref)/norm(uref)
    e2 = norm(abs.(u) - abs.(uref))/norm(abs.(uref))
    @printf("%d  %.1f  %.3e  %.3e\n", L, R, e1, e2)
end
