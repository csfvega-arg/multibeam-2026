# Rehace los paneles de las Figs. 2 y 7 con la escala de colores dividida por sqrt(2) (opción A).
# Los datos salen de la imagen original (cada píxel es un nivel de la barra de 256 colores),
# así que la imagen queda igual; solo cambian los valores de la barra.
#
# Uso:  julia --project=... rehacer.jl  CARPETA_DE_extraer.py  CARPETA_DE_SALIDA  [paneles...]
# Después, para cada panel:  pdftops -eps panel.pdf panel.eps  (como los originales).
using Plots
gr()
dir = ARGS[1]
meta = Dict(begin c = split(l); c[1] => (n = parse(Int, c[2]), m = parse(Int, c[3]), vmax = parse(Float64, c[4])) end for l in eachline(joinpath(dir, "meta.txt")))
salida = ARGS[2]
mkpath(salida)
paneles = length(ARGS) >= 3 ? ARGS[3:end] : sort(collect(keys(meta)))
for nombre in paneles
    m = meta[nombre]
    n, k = m.n, m.m
    niv = reshape(read(joinpath(dir, nombre * "_nivel.bin")), (k, n))'      # fila 1 = abajo
    col = reshape(read(joinpath(dir, nombre * "_colores.bin")), (3, 256))
    paleta = cgrad([Plots.RGB(col[1, i]/255, col[2, i]/255, col[3, i]/255) for i in 1:256])
    R = startswith(nombre, "beams_05") ? 20.0 : 25.0
    L = n + 1; δ = 2R/L
    xs = range(-R + δ, R - δ, length = n)
    vmax = m.vmax / sqrt(2)
    Z = Float64.(niv) ./ 255 .* vmax
    p = heatmap(xs, xs, Z, size = (220, 200), tickfontsize = 6, c = paleta, clims = (0, vmax))
    savefig(p, joinpath(salida, nombre * ".pdf"))
    println(nombre, ": vmax nuevo = ", round(vmax, digits = 4))
end
