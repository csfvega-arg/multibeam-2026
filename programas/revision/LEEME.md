# Scripts para la revisión (Sección 5)

Todos se corren desde esta carpeta y usan los módulos de `programas/` sin modificarlos.
Paquetes necesarios: `FFTW`, `JLD2` (y `Statistics`, `DelimitedFiles`, `Printf`, que vienen con Julia).

| Script | Para qué | Pedido |
|---|---|---|
| `estacionario_residuo.jl` | Flujo de gradiente de la Sección 5.2 con el residuo $\mathcal R(t)$ de la Observación 3.2(b); también con el dato radial de igual potencia | Reviewer 1, punto 6; Reviewer 2 |
| `evolucion.jl` | Evolución de un vórtice con cualquier $L$, $R$, $h$ y orden, con perturbación controlada $u_0(1+\varepsilon\cos m\alpha)$ y modos azimutales de $\lvert u\rvert^2$ | Reviewer 1, puntos 7 y 9 |
| `comparar_espacial.jl` | Compara soluciones guardadas por `evolucion.jl` (distinto $L$ o distinto $R$) en una ventana común | Reviewer 1, punto 7 |
| `error_cpu.jl` | Error vs. tiempo de cálculo (Strang y extrapolación de órdenes 2 a 16), con mediana, mínimo y desvío de varias repeticiones | Reviewer 1, punto 5 |

## Ejemplos

```bash
# 5.2: residuo, dato de la figura (c = 0.1) y dato radial con la c óptima
julia -t 4 estacionario_residuo.jl 0.01 16 0.1 vortice vortice.txt
julia -t 4 estacionario_residuo.jl 0.01 16 opt radial radial.txt

# Convergencia espacial (mismo R, distintos L) y dominio (distintos R con el mismo paso de grilla)
julia -t 4 evolucion.jl 128 20 500 2.5 3.5 0.05 5 12 0 0 L128
julia -t 4 evolucion.jl 512 20 500 2.5 3.5 0.05 5 12 0 0 L512
julia comparar_espacial.jl 10 L512_final.jld2 L128_final.jld2

# Perturbación controlada del vórtice inestable (modo m = 2, eps = 1e-3)
julia -t 4 evolucion.jl 256 20 0.5 2.0 2.5 0.01 6 6 1e-3 2 pert_m2

# Error vs. tiempo de cálculo (L = 128, R = 40, z = 5, 5 repeticiones), con 4 hilos y con 1 hilo
julia -t 4 error_cpu.jl 128 40 5 5 error_cpu_t4.txt
julia -t 1 error_cpu.jl 128 40 5 3 error_cpu_t1.txt

# Dos haces (Sección 5.1.3), con phi a la mitad como en las figuras actuales (último argumento "mitad");
# sin "mitad" usa el modelo correcto. Guarda la serie (P, H, centroide, máximo) y los coeficientes en z = 100, 200
julia -t 2 dos_haces.jl 256 25 0.04 200 12 gauss dos_R25 mitad
```

`dos_haces.jl` reemplaza el `dst` de `ModuleEvolution.jl`, que usa un buffer global y da NaN con más de un hilo.

## Figuras

- `figura_residuo/`: Fig. `fig: residual` (residuo estacionario de la Sección 5.2).
- `figura_error_cpu/`: Fig. `fig: work_precision` (error vs. tiempo, Sección 5.3). Contiene las salidas de
  `error_cpu.jl` medidas en la nube (Intel Xeon @ 2.10 GHz, 4 núcleos), los `.dat` por método y `error_cpu.tex`
  (pgfplots). Para rehacerla con mediciones de la i7: correr `error_cpu.jl` con `-t 4`/`-t 8` y `-t 1`, separar
  por método como en los `.dat` y compilar `error_cpu.tex`.
- `figura_modos/`: Fig. `fig: modes` (modos azimutales del vórtice inestable, Sección 5.1.1). `extraer.py` toma las
  series de `evolucion.jl` (corridas con $a=\sqrt2$, $\nu=0.5$, $\beta=2.5$, $R=25$, $L=256$, orden 6, $h=0.01$, $z\le14$;
  variantes con $L=384$, $h=0.005$, $R=37.5$; perturbaciones $10^{-3}\cos m\vartheta$ y $10^{-5}\cos 2\vartheta$) y `modos.tex`
  (pgfplots) arma la figura.
- `figura_escala/`: Figs. 2 y 7 (opción A, 03/12/2026). Los paneles originales se calcularon con $\varphi$ a la mitad, lo que equivale al modelo (1) con $a=\sqrt2$ y $a_1=a_2=3/\sqrt2$ y con $|u|$ multiplicado por $\sqrt2$.
  - `extraer.py` toma de cada PDF original la imagen y la barra de 256 colores, asigna a cada píxel su nivel de color y estima el máximo de la escala por la posición de los números. Calibra con los paneles en $z=0$, cuyos máximos se conocen exactamente.
  - `rehacer.jl` vuelve a dibujar cada panel con Plots/GR con la escala dividida por $\sqrt2$.
  - La imagen queda igual (diferencia máxima de 3/255 por canal); solo cambian los números de la barra.
  - Los originales están en el commit `5cfcca6`.

```bash
for n in beams_05_0 beams_05_28 beams_05_30 beams_05_104 beams_05_108 beams_05_120 beam2_1_0 beam2_1_100 beam2_1_200; do git show 5cfcca6:graphics/$n.pdf > originales/$n.pdf; done
python3 figura_escala/extraer.py originales datos
julia figura_escala/rehacer.jl datos salida
```
