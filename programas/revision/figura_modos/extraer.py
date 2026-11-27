# Extrae z y los modos A1..A4 (uno de cada n puntos) de las series *_serie.txt de evolucion.jl
# Uso: python3 extraer.py carpeta_series n nombre1 nombre2 ...
import sys, numpy as np
D, n = sys.argv[1], int(sys.argv[2])
for nombre in sys.argv[3:]:
    d = np.loadtxt(f"{D}/{nombre}_serie.txt", comments="#")[::n]
    with open(f"{nombre}.dat", "w") as f:
        f.write("z A1 A2 A3 A4 rx max\n")
        for r in d:
            f.write(f"{r[0]:.4f} {max(r[5],1e-18):.4e} {max(r[6],1e-18):.4e} {max(r[7],1e-18):.4e} {max(r[8],1e-18):.4e} {r[3]:.5f} {r[4]:.4f}\n")
