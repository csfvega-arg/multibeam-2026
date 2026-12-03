# Opción (A) de las Figs. 2 y 7: extrae de cada panel ORIGINAL (PDF de GR) la imagen de |u|
# y la barra de 256 colores, asigna a cada píxel su nivel de color (0..255) y estima el máximo
# de la escala a partir de la posición de los números de la barra.
#
# Uso:  python3 extraer.py  CARPETA_CON_LOS_PDF_ORIGINALES  CARPETA_DE_SALIDA
#   (los originales están en el commit 5cfcca6: git show 5cfcca6:graphics/beams_05_0.pdf > ...)
# Escribe, por panel, <nombre>_nivel.bin (uint8, fila 0 = abajo) y <nombre>_colores.bin
# (256 x RGB, de vmin a vmax), y meta.txt con "nombre n m vmax".
import re, zlib, sys, os, binascii
import numpy as np
orig, sal = sys.argv[1], sys.argv[2]
os.makedirs(sal, exist_ok=True)
# números de la barra de colores de cada panel, leídos de la figura
etiquetas = {
 'beams_05_0':  [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0],
 'beams_05_28': [1, 2, 3, 4, 5, 6, 7, 8],
 'beams_05_30': [2.5, 5, 7.5, 10, 12.5],
 'beams_05_104':[1, 2, 3, 4, 5, 6, 7],
 'beams_05_108':[2.5, 5, 7.5, 10],
 'beams_05_120':[2.5, 5, 7.5, 10, 12.5],
 'beam2_1_0':   [0.5, 1, 1.5, 2, 2.5],
 'beam2_1_100': [0.5, 1, 1.5, 2, 2.5],
 'beam2_1_200': [0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2.0]}
# máximos exactos de los paneles en z = 0 (versión con phi a la mitad: a = 2 y a = 3), para calibrar
exactos = {'beams_05_0': 2.14438, 'beam2_1_0': 2.99977}

def contenido(path):
    d = open(path, 'rb').read()
    for m in re.finditer(rb'stream\r?\n', d):
        s = m.end(); e = d.find(b'endstream', s)
        try: dec = zlib.decompress(d[s:e])
        except Exception: continue
        if b'BI' in dec: return dec.decode('latin-1')

datos = {}
for nombre, vals in etiquetas.items():
    t = contenido(os.path.join(orig, nombre + '.pdf'))
    ims = []
    for m in re.finditer(r'([-\d.]+) 0 0 ([-\d.]+) ([-\d.]+) ([-\d.]+) cm\s*BI\s*/W (\d+)\s*/H (\d+).*?ID\s*(.*?)>EI', t, flags=re.S):
        w, h, x, y, W, H, hx = m.groups()
        a = np.frombuffer(binascii.unhexlify(re.sub(r'\s', '', hx)), dtype=np.uint8).reshape(int(H), int(W), 3)
        ims.append(((float(w), float(h), float(x), float(y)), a, m.end()))
    (_, mapa, _), ((bw, Hb, x0, y0), barra, fin) = ims[0], ims[1]
    cb = barra[:, 0, :].astype(int)                       # de arriba (vmax) a abajo (vmin)
    # números de la barra: cajas verticales de los glifos a la derecha de la barra
    cajas = []
    for blk in re.split(r'h f\*', t[fin:]):
        cs = [(float(a), float(b)) for a, b in re.findall(r'(-?\d+\.\d+|-?\d+) (-?\d+\.\d+|-?\d+) [mlv]', blk)]
        if cs and min(c[0] for c in cs) > x0 + bw + 2:
            ys = [c[1] for c in cs]; cajas.append([min(ys), max(ys)])
    cajas.sort(); grupos = []
    for a, b in cajas:
        if grupos and a <= grupos[-1][1] + 1.0: grupos[-1][1] = max(grupos[-1][1], b)
        else: grupos.append([a, b])
    centros = np.array([(a + b) / 2 for a, b in grupos])
    assert len(centros) == len(vals), (nombre, len(centros))
    pend = np.polyfit(np.array(vals, float), centros, 1)[0]
    vmax = Hb / pend                                       # con vmin = 0 (mínimo de |u|)
    # nivel de color de cada píxel (color más cercano de la barra)
    px = mapa.reshape(-1, 3).astype(int)
    idx = np.empty(len(px), dtype=np.int64)
    for i0 in range(0, len(px), 20000):
        bloque = px[i0:i0 + 20000]
        idx[i0:i0 + 20000] = np.argmin(((bloque[:, None, :] - cb[None, :, :])**2).sum(2), axis=1)
    nivel = (255 - idx).reshape(mapa.shape[:2])[::-1, :].astype(np.uint8)   # fila 0 = abajo
    nivel.tofile(os.path.join(sal, nombre + '_nivel.bin'))
    cb[::-1, :].astype(np.uint8).tofile(os.path.join(sal, nombre + '_colores.bin'))
    datos[nombre] = (mapa.shape[0], mapa.shape[1], vmax)
cal = np.mean([exactos[k] / datos[k][2] for k in exactos])
with open(os.path.join(sal, 'meta.txt'), 'w') as f:
    for k, (n, m, v) in datos.items():
        f.write(f'{k} {n} {m} {v*cal:.10f}\n')
print('factor de calibración', round(cal, 5))
print(open(os.path.join(sal, 'meta.txt')).read())
