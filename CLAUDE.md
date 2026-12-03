# Revisión del manuscrito CAMWA-D-26-01378

**Título:** *Analysis and high-order splitting methods for multi-beam interactions in nematic liquid crystals*
**Autores:** Rocío Balderrama, Diego Rial, Constanza Sánchez F. de la Vega (autora de correspondencia)
**Revista:** Computers and Mathematics with Applications (Elsevier). Editora: Fleurianne Bertrand.
**Plazo del mail del editor:** 6 de noviembre de 2026. Ya pasó: confirmar con la editora si hay extensión.

Este archivo resume el trabajo hecho en conversaciones anteriores. Las respuestas al usuario van en **español**; el artículo y la carta de respuesta, en **inglés**.

---

## Archivos

| Archivo | Qué es |
|---|---|
| `BRS_CMA_rev.tex` | **Versión de trabajo actual**, editada por las autoras. Las propuestas nuevas van en azul. |
| `CAMWA_comentarios_referis_actualizado.tex` | **Carta de respuesta.** Reemplaza al antiguo `CAMWA_answer.tex`. Las respuestas van en `\resp{...}`. |
| `BRS_CMA.tex` | Manuscrito original enviado (referencia para comparar). |
| `BRS_CMA_rev_1_intro.tex` | Versión anterior, con la primera propuesta en azul para la Sección 1. Ya no se usa; queda como referencia. |
| `references.bib` | Bibliografía. |
| `graphics/` | Figuras. |
| `graphics/BRS_CNSNS_revised_enviado.tex`, `graphics/CNSNS-D-25-03559_R1-5.pdf` | Versión anterior del trabajo, enviada a CNSNS. Solo de referencia. |
| `Reportes referis/Review report for CAMWA-D-26-01378.docx` | Informe Word: **Reviewer 1**. |
| `Reportes referis/mail editor con reporte.docx` | Mail del editor, con los comentarios generales del **Reviewer 2**. |
| `Reportes referis/Report__CAMWA_D_26_01378.pdf` | Informe PDF, también del **Reviewer 2** (así lo asigna la carta). |
| `Reportes referis/Comments on CMA2026a.pdf` | Informe del **Reviewer 3**. |
| `programas/` | Códigos en Julia. Evolución: `ModuleEvolution*.jl`, `stable_vortex_512.jl`, `unstable_vortex_511.jl`. Estacionario: `ModuloEstacionario.jl` (un haz), `ModuloEstacionario_N.jl` (N haces), `stationary_52.jl` (experimento de la Sección 5.2). |

## Convenciones técnicas

- **Manuscrito:** clase `elsarticle`, codificación **latin-1** (`\usepackage[latin1]{inputenc}`). Leer y escribir el `.tex` como latin-1, no como UTF-8.
- **Carta de respuesta:** está en **UTF-8** (`\usepackage[utf8]{inputenc}`).
- **Marcado de cambios:** los cambios propuestos se marcaban en azul con `{\color{blue} ...}` (magenta para el resultado sobre $P_0$; verde oscuro para la ronda del 03/12).
  - **El 03/12/2026, a pedido de la autora, se pasó todo el artículo a negro:** se quitaron los 122 `\color{...}` fuera de comentarios (las llaves quedaron) y el `\definecolor{verde}`. El texto es idéntico; cambian levemente algunos cortes de línea y sigue en 34 páginas.
  - **La versión marcada (con colores) es la del commit `e0617d8`**; sirve para generar la copia con cambios resaltados que suelen pedir las revistas.
  - **Carpeta `entrega/`** (03/12/2026): `BRS_CMA_rev_limpio.pdf`, `BRS_CMA_rev_marcado.pdf` y `BRS_CMA_rev_marcado.tex`. Si cambia `BRS_CMA_rev.tex`, hay que regenerar los PDF (y el `.tex` marcado, si se quiere mantener).
  - Si hay cambios nuevos, conviene marcarlos de nuevo con color, salvo que la autora diga otra cosa.
  - **No usar** `\textcolor{...}{...}` para bloques con varios párrafos: no admite líneas en blanco y ya causó un error de compilación.
- **LaTeX de la autora:** su instalación es de 2017 (`siunitx` v2.7g). Por eso se propusieron tablas sin `siunitx`, con la macro `\newcommand{\sci}[2]{$#1\times 10^{#2}$}`. **Todavía no se aplicó:** los cuadros siguen usando columnas `S`.
- **Al hacer cambios:**
  - tocar solo lo pedido;
  - conservar todas las etiquetas `\label` que se referencian en otras secciones;
  - no inventar referencias bibliográficas.
- **Compilación:** las sesiones en la nube no traen LaTeX, pero se puede instalar con `apt-get install texlive-latex-base texlive-latex-recommended texlive-latex-extra texlive-publishers texlive-science texlive-bibtex-extra lmodern` (`lmodern` hace falta para la carta). Compilar en una copia fuera del repo (para no dejar archivos auxiliares). Al 20/11/2026 compila sin errores ni referencias indefinidas.
- **Paquetes agregados al preámbulo** (sin azul, porque es el preámbulo): `algorithm` y `algpseudocode`, antes de `cleveref`, con `\renewcommand{\algorithmicrequire}{\textbf{Input:}}`.

---

## Los informes (con la numeración de la carta)

| Carta | Fuente | Cómo se lo llamaba antes |
|---|---|---|
| Reviewer 1 | Informe Word (10 puntos) | "informe Word" |
| Reviewer 2 | Mail del editor (comentarios generales) + informe PDF (A.1–A.6, menores M1–M13) | "Reviewer 2" + "informe PDF" |
| Reviewer 3 | `Comments on CMA2026a.pdf` | "Reviewer 4" |

### Reviewer 1 (informe Word)
1. El abstract debe ser un solo párrafo.
2. Distinguir la teoría general de [9] (Deleo2016) de lo nuevo, identificar las dificultades propias del modelo no local y comparar con métodos recientes de alto orden para NLS no locales, flujos de gradiente y estados fundamentales.
3. Falta el caso crítico $P=P_0$; las afirmaciones de que "se elimina la brecha" son demasiado fuertes.
4. En (20), el término fuente debe ser $w$, no $|w|^2$. Revisar (21), las cotas de Lipschitz y las Proposiciones 3.2–3.3.
5. La Tabla 3 mide costo sin errores. Pide:
   - curvas de error vs. tiempo de CPU;
   - comparar los métodos a igual precisión;
   - reportar el número de evaluaciones de subflujos, el número de workers, las repeticiones de cada medición y su variabilidad.
6. No hay prueba de convergencia del flujo de gradiente a un estado estacionario ni a un estado fundamental. Hay que probarla (precompacidad, ω-límite, Łojasiewicz–Simon) o moderar la afirmación y **reportar numéricamente el residuo estacionario**.
7. No se cuantifica el efecto del radio $R$ del dominio y no hay test de convergencia espacial genuino.
8. Reproducibilidad. Pide:
   - pseudocódigo completo: coeficientes de extrapolación para orden arbitrario, secuencia de subflujos, paralelización, criterio de parada y definición del residuo;
   - parámetros faltantes: paso de tiempo, dominio y la constante $c$ en $\varphi_0=c|v_0|$.
9. La ruptura de simetría de la Fig. 2 podría deberse a redondeo, a la anisotropía de la grilla, al truncamiento del dominio o al aliasing. Pide perturbaciones asimétricas controladas, sus tasas de crecimiento y estudios de sensibilidad en la resolución, el paso de tiempo y el dominio.
10. ¿Comparación con experimentos físicos?

### Reviewer 2: comentarios generales (mail del editor)
- Abstract de 150–200 palabras.
- Reducir la longitud total un 20–30 %.
- Condensar la Sección 2: dejar solo lo que se usa y citar lo clásico.

### Reviewer 2: informe PDF
- (1) / A.1: la igualdad de Young con mínimo en 2.1, y su referencia.
- (2) / A.2: el núcleo debe ser $K(\nu t/2)$, no $K(\nu t)$, en (20).
- (3) / A.3: el caso $P=P_0$ no se discute, y la dependencia de $P_0$ en los coeficientes no está establecida.
- (4) / A.4: $V_{n_1}V_{n_2}=V_{n_1+n_2}$ debería ser una inclusión.
- (5) / A.5: explicitar la novedad, dado que la convergencia ya está probada en general.
- (6) / A.6: hay typos y notación inconsistente.
- Menores:
  - M1–M2: afiliaciones ("Agentina", acentos).
  - M3: usar MSC 2020.
  - M4: definir $\mathrm{SO}(2)$.
  - M5–M8: typos ("reescaling", "Niremberg", "application", "maybe local").
  - M9: $M\to N$ en la p. 26.
  - M10: reemplazar "from where".
  - M11: qué significa "radius stabilizes".
  - M12: "dimension $N$", que choca con el número de haces.
  - M13: uniformidad de las referencias.
- Recomendación: mejor verificación del error espacial y de dominio, de los residuos estacionarios y de las afirmaciones de estabilidad.

### Reviewer 3 (`Comments on CMA2026a.pdf`)
1. Condensar el abstract, el párrafo de estructura de la introducción y las Conclusiones.
2. Dar referencias para la desigualdad de Young (2.1) y la de Gagliardo–Nirenberg (2.3). Notación: tiempo $z$ (p. 9) vs. $t$ (p. 17).
3. Notación: $u(g\mathbf r)=e^{in\theta}u(\mathbf r)$ (p. 6) y "solutions $(v,\varphi)$" (p. 12).
4. Unificar el formato de las referencias.

---

## Decisiones de las autoras

- **Umbral $P_0$: resuelto por completo el 01/12/2026 (aprobado por la autora; en magenta).**
  - **Resultado:** $P_0=\frac{q\|Q\|^2}{8}\min_j\sigma_j/\gamma_j^2$, donde $Q$ es el perfil de Townes (estado fundamental de $\Delta Q-Q+Q^3=0$ en $\mathbb R^2$, $\|Q\|^2\approx11.70$, calculado con `scratchpad/townes.jl`). Si $P\le P_0$, $\mathcal J>0$ en $S_P$ y el ínfimo no se alcanza, incluso en $P=P_0$. Si $P>P_0$, se alcanza. Es decir, hay minimizadores si y solo si $P>P_0$.
  - **Prueba:**
    - cota inferior: la del artículo con la constante óptima de Ladyzhenskaya, $C_L^2=2/\|Q\|^2$ (Weinstein 1983). Vale también para $P=P_0$: si $\mathcal J=0$, entonces $\nabla\varphi=0$, así que $\varphi=0$, y eso es una contradicción;
    - cota superior: un solo haz (el que minimiza $\sigma_j/\gamma_j^2$), $v_j=tQ_\lambda$ con $\lambda\to0$ (haz ensanchado) y $\varphi$ óptimo. Como $\widehat G(\lambda\xi)\uparrow1/q$, el término no local tiende al cúbico local. Se usan las identidades de Pohozaev $\|\nabla Q\|^2=\|Q\|^2=\frac12\|Q\|_4^4$.
  - **Cambios en el artículo (magenta):**
    - enunciado y prueba de la Proposición 3.1;
    - el Lema 3.2 y la construcción con $\psi_\lambda$ quedaron comentados (ya no se usan);
    - Observación 3.1 nueva (corta); la de escala con $\sigma_{tot}$ quedó comentada;
    - se comentó la frase de que el caso crítico queda abierto;
    - abstract, introducción y Conclusiones ("minimizers exist if and only if $P>P_0$", con $P_0$ explícito);
    - `references.bib`: se agregó `Weinstein1983` (datos verificados: Comm. Math. Phys. 87(4), 567–576, 1983, doi 10.1007/BF01208265).
  - **Carta (magenta):** reescritas las respuestas al Reviewer 1, ítem 3, y al Reviewer 2, ítem (3). También se ajustaron la viñeta analítica del punto 2 del Reviewer 1, el comentario general 1 y el ítem (5) del Reviewer 2.
  - Se mantienen "closing the gap" y "we remove the gap". **Verificar** que la descripción de los trabajos previos (Panayotaros–Marchant 2014; Borgna et al. 2018) en la respuesta al ítem 3 sea exacta, y que ninguno de ellos ya haya identificado el umbral con la masa de Townes.
  - **Color:** el texto de este resultado va en magenta (`{\color{magenta} ...}`), para distinguirlo de los demás cambios en azul. El preámbulo carga `color`, que trae magenta.
- **Versión de la autora del 01/12/2026** (`BRS_CMA_rev_1_12_26.tex`, subida tal cual como `BRS_CMA_rev.tex` el 03/12/2026):
  - sacó "(the Townes profile)" y el valor $\|Q\|^2\approx11.70$ del texto;
  - reemplazó Pohozaev por el caso de igualdad de Weinstein más la identidad que sale de multiplicar la ecuación de $Q$ por $Q$;
  - acortó la Observación 3.1: queda que $P_0$ es proporcional a $q$, no depende de $\nu$ y vale ≈2.93; se fue la interpretación como límite local.
  - La carta se ajustó igual: ya no dice "Townes profile" ni atribuye el límite local a la Observación 3.1. Compila; 34 páginas; la numeración no cambió.
  - **Comentarios de la revisión final (03/12/2026), sin aplicar:**
    - el abstract y las Conclusiones hablan de "the critical power of the cubic Schrödinger equation", pero el texto ya no lo explica;
    - la Observación 3.1 da $P_0\approx2.93$ sin dar $\|Q\|^2$;
    - el párrafo del residuo en la 5.2 tiene dos frases inexactas ("four orders of magnitude" y "1.6 for $h=0.02$");
    - el párrafo de estructura habla de "no stationary solutions" y de "execution times";
    - en las Secciones 4.1 y 4.2 hay dos fórmulas en línea que se salen del margen (45 pt y 35 pt);
    - siguen pendientes las afiliaciones (las Figs. 2 y 7 se terminaron el 03/12/2026).
- **Cambios del 03/12/2026, pedidos por la autora sobre la revisión final:**
  - **En magenta:**
    - las Conclusiones dicen "the ground state of $\Delta Q-Q+Q^3=0$ in $\mathbb R^2$" en lugar de "the critical power of the cubic Schrödinger equation". En el abstract, a pedido de la autora (03/12/2026), quedó solo "which we determine explicitly in terms of the physical parameters", sin mencionar $Q$ (unas 160 palabras);
    - volvió "numerically, $\|Q\|^2\approx11.70$".
  - **En verde oscuro** (`\definecolor{verde}{rgb}{0,0.5,0}` en el preámbulo; color nuevo de esta ronda):
    - párrafo del residuo de la 5.2, reescrito sin simulaciones nuevas: transitorio, decaimiento $\approx Ce^{-0.2t}$ con $h=0.005$, ≈0.26 con $h=0.01$, mínimo 1.6 y subida hasta 3.4 con $h=0.02$;
    - $\mathcal J(v,\varphi)|_{t=16}$ en lugar de $\mathcal J(16)$;
    - párrafo de estructura de la introducción ("existence of minimizers if and only if…" y "study of the temporal and spatial accuracy and a comparison of the computational cost… at equal accuracy").
  - **Sin color (solo formato):** las fórmulas de $\widehat u_{j;\lambda,\mu}(\zeta+h)$ (4.1) y de $\epsilon_{l,m}$ (4.2) pasaron a ecuación aparte (`align*`, sin número). Ya no hay desbordes de 45 y 35 pt. El artículo tiene 35 páginas.
  - **Afiliaciones:** las arreglan las autoras.
  - **De vuelta a 34 páginas (03/12/2026, en verde):** se condensaron tres pasajes del texto original de la 5.3:
    - la descripción del experimento del Cuadro 1;
    - la ecuación aparte $E\sim C(L)h^p$, que pasó al texto;
    - las dos frases posteriores al Cuadro 2.
  - Sin cambios de contenido. La carta dice ahora "40 to 34 pages".
  - **Carta:**
    - Reviewer 1, punto 2: respuesta nueva que explica por qué no se hace la comparación sistemática. Cita a Goldman–Kaper 1996, Hansen–Ostermann (BIT 49, 2009), Castella–Chartier–Descombes–Vilmart (BIT 49, 2009), Bao–Jaksch–Markowich (JCP 187, 2003) y Bao–Du (SISC 25, 2004); los datos de las cuatro últimas se verificaron por búsqueda web.
    - Reviewer 1, punto 6: residuo actualizado.
    - Reviewer 3, punto 1: estructura actualizada.
    - Longitud: 40 → 35 páginas.
- **Novedad numérica:** va como párrafo en azul en la introducción. Dice tres cosas:
  - la convergencia ya está en Deleo2016;
  - el modelo no local trae dificultades propias;
  - cada subproblema se resuelve exactamente en tiempo.
- **Párrafo de estructura:** queda la versión corta de las autoras, no la propuesta en azul.
- **$\delta$ se deja como está.** Es el paso de la grilla (Sección 2.2) y también el parámetro del Lema 3.1, donde además se usa dos veces.
- **$V_n$ con $n<0$:** se deja la definición $(x+\mathbf iy)^n\check u(r)$. Se agregó un comentario: la parte radial puede compensar la singularidad.
- **Notación de la Sección 3.4:**
  - perfil radial: $\check u$ (antes $u^*$, que chocaba con el reordenamiento $v^*$ de la Proposición 3.1);
  - ángulo de rotación: $\alpha$ (antes $\theta$, que chocaba con $\theta=\pi/(2R)$ de la DST). Las fases $\theta_j$ quedan igual;
  - grupo de rotaciones: `\mathrm{SO}(2)` (antes `\mathbb{SO}(2)`).
- **Lie–Trotter y Strang:** se citan con `Yoshida1990`, que describe ambos métodos.
- **Supuesto $\gamma_j=\gamma$ en el problema estacionario (Sección 4.2):** se mantiene, justificado experimentalmente con `Alberucci2006` y `Assanto2008`.
  - Nota técnica: el supuesto es necesario para que $B_1$ tenga solución exacta. La opción de partir $B_1$ en $N$ subflujos por haz **no se adoptó**.
- **Órdenes del problema estacionario:** se mantienen $k$ (esquema externo) y $k'$ (extrapolación de $B_1$ y $B_2$) por separado en la Subsección 4.3 y el Algoritmo 2, como en el código ($k=4$, $k'=3$). No se unifica en un solo $k$.
- **Explosión de $B_1$:** solo se dice cualitativamente que las fórmulas valen si el paso $h$ es suficientemente chico, sin cota explícita. Ningún referí lo pidió explícitamente; viene de la recomendación general del Reviewer 2 sobre las afirmaciones de estabilidad.

---

## Hecho

### Antes de `BRS_CMA_rev.tex` (Secciones 1–3)

- **Longitud:** las secciones 1 a 3 pasaron de ~6950 a ~4100 palabras (−41 %); el artículo completo, de ~11 240 a ~8050–8150 (−28 %).
- **Introducción:** condensada; contribuciones en un único párrafo corrido; párrafo de estructura reducido.
- **Sección 2:**
  - se eliminó la subsección de Young;
  - Gagliardo–Nirenberg se redujo a Ladyzhenskaya (2) más la desigualdad (3) en $L^3$ por interpolación;
  - DST mínima, con la errata de la fórmula inversa corregida;
  - TSM breve;
  - el material de vórtices pasó a la Subsección 3.4.
- **Sección 3** (reescrita). Notación: $\|\cdot\|=L^2$, $\langle\cdot,\cdot\rangle$ el producto interno real, $\mathcal Q$, $\mathcal B$, $\mathcal J=\mathcal Q-\mathcal B=\mathcal E+\mathcal I$.
  - **Teorema 3.1:** la cota $H^1$ está en la prueba; los $\mathcal P_j$ conservados están en el enunciado; Young para convoluciones se cita como Lieb–Loss, Teorema 4.2.
  - **Lema 3.1:** $|\mathcal B|\le\delta\mathcal Q+C_\delta\mathcal P^4$, de donde $\mathcal J\ge\frac12\mathcal Q-C\mathcal P^4$.
  - **Proposición 3.1:**
    - $-\infty<I_P\le0$;
    - (i) $P<P_0$: $\mathcal J>0$ y el ínfimo no se alcanza;
    - (ii) $P>P_0$: el ínfimo se alcanza en funciones radiales, no negativas y decrecientes;
    - (iii) $I_{P_0}=0$;
    - cota $P_0\ge\tilde P=\frac{q}{4C_L^2}\min_j\sigma_j/\gamma_j^2$.
  - **Observación 3.1** (escala): $P_0=\mu P_0^*$, proporcional a $q$ e independiente de $\nu$, normalizada con $\sigma_{tot}$ y $\gamma_{tot}$.
  - **Proposición 3.2:** une los casos de una restricción y multifase; núcleo $K(\nu t/2)$ con fuente $w$; identidad $\frac{d}{dt}\mathcal J=-\|\partial_tv\|^2-\|\partial_t\varphi\|^2$.
  - **Observación 3.2:** (a) estados estacionarios; (b) residuo de cuadrado integrable, sin afirmar convergencia; (c) estabilidad de la restricción.
  - **Atendidos:**
    - Reviewer 1: puntos 3, 4 y 6 (parte teórica);
    - Reviewer 2: A.1–A.4, M4, M5–M8 y M10.

### Ya incorporado en `BRS_CMA_rev.tex` por las autoras

- **Abstract:** 152 palabras, un solo párrafo.
- **MSC 2020:** `35Q55 \sep 76A15 \sep 35A15 \sep 65M70`. De la propuesta se dejaron afuera `78A60` y `65M12`.
- **Introducción:** `Panayotaros2014` en lugar de `Borgna2014`.
- **Etiquetas:** `eq: evol_P` ya no está duplicada (una copia está comentada).
- **Reviewer 3:** distinción $z$/$t$ (punto 2) y notación de vórtices (punto 3).

### Cambios en azul del 20/11/2026

- **Introducción (línea 137):** párrafo sobre la novedad numérica.
- **Después de la prueba de la Proposición 3.1 (línea ~373):** el caso $P=P_0$ queda abierto.
- **Conclusiones (línea ~1151):** se mantiene "we remove the gap" y se agrega que los regímenes quedan separados por un único $P_0$ y que solo el caso crítico sigue abierto. Se quitó "complete description".
- **Carta:** respuestas al Reviewer 1, ítem 3, y al Reviewer 2, ítem (3).

### Revisión de las Secciones 2 y 3 (20/11/2026, en azul)

Se leyeron completas contra los pedidos de los referís y se verificaron todas las cuentas. Largo: la Sección 2 pasó de 1578 a 485 palabras y la 3, de 4107 a 2882.

- **Línea 193:** se cita `Yoshida1990` para Lie–Trotter y Strang.
- **Teorema 3.1 (línea 249):** se borró la segunda cita de (2) (borrado, no se ve en azul).
- **Inglés:**
  - "an estimate for $\mathcal B$" (línea 283);
  - "We now prove" (línea 353);
  - "by Hölder's inequality and since" (línea 365).
- **Prueba de la Proposición 3.2:** se descomentó la versión precisa del argumento local (Lipschitz de $H^1$ en $L^2$, efecto regularizante, punto fijo como en Cazenave, regularidad parabólica). La versión vaga anterior quedó comentada.
- **Observación 3.2(b), residuo estacionario:** se definió como $\mathcal R(t)=(\|\partial_tv\|^2+\|\partial_t\varphi\|^2)^{1/2}$, la norma del lado derecho del flujo.
- **Observación 3.2(c):**
  - $\mathcal P(v_0)\le P$ pasa a ser hipótesis explícita; se quitó "considering a rescale";
  - se agregó que en los cálculos numéricos se usan datos iniciales que la cumplen.
- **Sección 3.4:**
  - se borró el marcador `seguir desde aca` (borrado, no se ve en azul);
  - se agregó el comentario sobre $n<0$;
  - cambios de notación ($\check u$, $\alpha$, `\mathrm{SO}(2)`), con cada símbolo marcado en azul.
- **`references.bib`:** `Britanak2007` pasó a ser `@book` con el título completo (*Discrete Cosine and Sine Transforms: General Properties, Fast Algorithms and Integer Approximations*, Academic Press, 2007, ISBN 978-0-12-373624-6).
- **Para la carta:** la afirmación $V_{n_1}V_{n_2}=V_{n_1+n_2}$ (Reviewer 2, A.4) se eliminó del texto; decirlo en la respuesta.

### Revisión de la Sección 4 (20/11/2026, en azul)

La Sección 4 era idéntica a la del original. Se verificaron todas las cuentas: flujos lineales, rotación de fase, $\widehat\phi$, cambio de variables $\gamma v\mapsto v$, conservación de $\epsilon_{l,m}$, las tres soluciones de $B_1$ y la de $B_2$.

- **Errores corregidos:**
  - signo en la solución lineal de $\widehat\varphi$ ($e^{-\frac12\nu\dots}$) y el índice $j$ de sobra en $\widehat\varphi_{\lambda,\mu}$;
  - se borró la frase que decía que (`evol_u`) conserva $|u_j|^2$ (borrado, no se ve en azul): lo conserva el subproblema no lineal, como ya dice el texto más abajo;
  - $\widehat\phi=\widehat w/(\frac12\nu\theta^2(\lambda^2+\mu^2)+q)$, sin el núcleo $G$, que chocaba con el $G_{\nu,q}$ de la Sección 3.1;
  - $\mathcal E$ discreto: se aclara que el término $\int\varphi|v_j|^2$ es una suma en la grilla (cuadratura) y se quitó $\gamma_j$, porque $\gamma=1$;
  - $\phi\to\varphi$ en $B_2$.
- **M9:** $j=1,\dots,N$.
- **Typos:**
  - costo $O(L^2\log L)$;
  - $B(u)$;
  - "subproblem";
  - el paso de la Sección 4.1 se llama $h$ (antes $z$);
  - `\widehat`;
  - el producto con "." pasó a `\,` (sin azul);
  - "any ODE integrator… Runge--Kutta";
  - "nonlinear";
  - "using that";
  - "differentiating";
  - "we have".
- **Párrafo nuevo después de las soluciones de $B_1$:** las fórmulas valen mientras los denominadores no se anulen; como los campos discretos son acotados, eso vale si $h$ es suficientemente chico.
- **Después de la solución de $B_2$:**
  - versión multifase con $\rho_j=(1-2t\mathcal E_j/P_j)^{-1/2}$;
  - condición $1-2t\mathcal E/P>0$, automática si $\mathcal E\le0$ (por (`eq: epsilon_neg`) cuando $\mathcal J_0<0$);
  - frase de que en los experimentos de la Sección 5 $\mathcal E<0$ (Fig. `fig: PyE`) y el paso es suficientemente chico para $B_1$.
- **Cita del supuesto $\gamma_j=\gamma$:** `Alberucci2006` y `Assanto2008`.
- **Pseudocódigo (Reviewer 1, punto 8): nueva Subsección 4.3, "Implementation"** (`ss: implementation`), todo en azul. Hecho a partir de los códigos.
  - Pesos $c_i=\frac12\prod_{l\ne i}i^2/(i^2-l^2)$ para orden $2k$ (`eq: weights`).
  - Justificación del orden: los dos órdenes son adjuntos y el error de su promedio tiene desarrollo en potencias pares de $h/i$ (lo prueba `Deleo2016`; confirmado por la autora). Los pesos se presentan como la única solución de $2\sum_ic_i=1$ y $\sum_ic_i\,i^{-2p}=0$, $p=1,\dots,k-1$, que es la condición para orden $2k$.
  - **La fórmula de los pesos no está explícita en ninguna referencia:** la deducimos nosotros (extrapolación de Richardson, sistema de Vandermonde en $1/i^2$) y coincide con los pesos de los códigos para los órdenes 4, 6, 8, 12 y 16. Por eso se da la deducción y no se cita. Chin 2010 tiene explícito al menos el caso de dos términos; no se pudo revisar si tiene el caso general (arXiv está bloqueado en el entorno).
  - Costo: $k(k+1)$ evaluaciones de cada flujo por paso; con $k$ hilos, el tiempo de un paso es el de $2k$ subpasos.
  - Qué son $S_A$ y $S_B$ en cada problema. En el estacionario, $S_B$ se aproxima a su vez con el mismo algoritmo aplicado a $B_1$ y $B_2$ con $k'$, y el orden total es $\min(2k,2k')$.
  - Dato inicial $(v_0,c|v_0|)$, $P=\mathcal P(v_0)$, tiempo final $t_f$, monitoreo de $\mathcal P$, $\mathcal E$, $\mathcal J$ y $\mathcal R$.
  - **Algoritmo 1** (`alg: extrapolation`): un paso del método de orden $2k$.
  - **Algoritmo 2** (`alg: stationary`): cálculo de estados estacionarios.
- **Ediciones de la autora (26/11/2026, subidas desde su copia local):**
  - En 4.3 volvió a poner las oraciones de costo y paralelización ($k(k+1)$ evaluaciones por paso; $k$ hilos, tiempo de $2k$ subpasos), con una cita a `Deleo2016` al final (responden a los puntos 5 y 8 del Reviewer 1).
  - Agregó una segunda cita a `Deleo2016` para el orden $2k$.
  - El párrafo del dato inicial con $\mathcal J<0$ quedó sin la marca en rojo (en azul, como el resto de 4.3).
  - Puntuación corregida: "of order $2k$: for $k=2$…".
  - En el Algoritmo 2, la entrada es solo $(v_0,\varphi_0)$ (sin la condición $\mathcal J<0$, que queda en el texto).
- **Dato inicial en la Subsección 4.3 (en azul, como lo pidió la autora):** no se menciona $c$. Dice que $(v_0,\varphi_0)$ se elige con $\mathcal J(v_0,\varphi_0)<0$ y $P=\mathcal P(v_0)$.
  - Como $\mathcal J$ no crece, sigue negativo para todo $t$. Entonces $\mathcal E<0$ por (`eq: epsilon_neg`), las fórmulas de $B_2$ valen en todo paso y los apartamientos de la restricción decaen exponencialmente.
  - **No se dice que garantice la convergencia al estado estacionario**: contradiría la Observación 3.2(b) y el punto 6 del Reviewer 1. Lo que converge es la restricción.
  - **Algoritmo 2:** la entrada es $(v_0,\varphi_0)$ con $\mathcal J(v_0,\varphi_0)<0$; se sacó la línea $\varphi_0\gets c|v_0|$.
  - El valor de $c$ en $\varphi_0=c|v_0|$ se reporta en la Sección 5.2 (lo pide el punto 8 del Reviewer 1).
- **Llave sin cerrar de la línea 139:** se borró la `{` (borrado, no se ve en azul). Ya no aparece el aviso "\end occurred inside a group".

---

### Revisión de la Sección 5 (26/11/2026, en azul)

La Sección 5 era idéntica a la del original (salvo el carácter roto de "Intel").

- **Introducción de la sección:** menciona los tres ejemplos de evolución, el cálculo del estado estacionario y el estudio de precisión y costo.
- **5.2:**
  - M11: "the beam width $r_x$ … tends to a constant value (see Fig.)" en lugar de "the radius stabilizes";
  - `\Cref{subsub: stable_vortex}` en lugar de "paragraph \eqref{...}";
  - $c=0.1$, con $\mathcal J(v_0,\varphi_0)<0$; dominio $[-20,20]^2$, $L=128$, Algoritmo 2 con $k=4$, $k'=3$, $h=0.01$, $t_f=16$;
  - "not the solution of the variational problem" → no es minimizador: como $v\in V_1$, $\|\nabla|v|\|<\|\nabla v\|$, así que $\mathcal J(|v|,\varphi)<\mathcal J(v,\varphi)$ con $(|v|,\varphi)\in S_P$. (Prueba: $|\nabla v|^2=|\partial_r v|^2+r^{-2}|v|^2$ y $|\nabla|v||\le|\partial_r v|$.)
  - **Sigue pendiente** la frase cortada del dato radial $\tilde v_0$ (necesita la corrida).
- **5.3:**
  - "Intel\textregistered" y "(4 cores, 8 threads)": el i7-6700 tiene 4 núcleos y 8 hilos, no 8 núcleos;
  - la referencia se calcula en la misma grilla con un paso más chico;
  - "up to $z=5$" en lugar de "$T=5\,\mathrm{s}$" (dos lugares);
  - Cuadro 1: se dice que mide solo el error temporal (la referencia está en la misma grilla) y que el error no depende de $L$;
  - costo: trabajo total cuadrático ($k(k+1)$ evaluaciones), tiempo de cálculo aproximadamente lineal porque los $k$ grupos se calculan en paralelo;
  - se comentó (con `%`) "higher-order methods allow accurate simulations using larger time steps…", que no está respaldado (Reviewer 1, punto 5).

### Verificación de los parámetros de la Sección 5 (26/11/2026)

Con Julia instalada en el entorno (se habilitaron los servidores de Julia) y comparando corridas con los datos extraídos de las figuras (`.eps`):

- **5.1.1 (vórtice inestable), confirmado el 27/11/2026: $R=20$, $L=512$, orden 12, $h=0.01$, con `ModuleEvolution2.jl`, que tiene $\varphi$ a la mitad.**
  - La curva de $\mathcal H$ de la Fig. 3 se reproduce con un rms de $5\times10^{-14}$ hasta $z=3.2$ (modelo correcto, $a=\sqrt2$, $R=20$, orden 12). Con $R=50$ el rms es $2\times10^{-12}$, y con orden 6, $3\times10^{-7}$.
  - El `evol` de `ModuleEvolution2.jl` usa `tsm12_p`.
  - La inferencia anterior ($R=50$, orden 12) estaba mal porque comparaba con el módulo correcto y $a=2$. **El texto vuelve a decir $R=20$**; "order 12, $h=0.01$" en azul es correcto.
- **5.1.2 (vórtice estable): $R=40$.** La curva $r(z)$ de la figura se reproduce con un error de $7\times10^{-7}$ con $R=40$ ($10^{-3}$ con $R=50$, $10^{-2}$ con $R=20$). $h=0.02$ y orden 12 del texto son compatibles (501 puntos en $[0,50]$ si se graficó uno de cada 5). El script actual ($L=128$, $h=0.04$, orden 6) quedó con cambios para la 5.3. Texto actualizado en azul: "on $[-40,40]^2$".
- **5.2: $h=0.01$**, $t_f=16$ (1601 puntos; con $h=0.02$ habría a lo sumo 801).
- **Dos haces (5.1.3), confirmado el 27/11/2026: perfil gaussiano, $R=25$, $L=256$, orden 12, $h=0.04$, con $\varphi$ a la mitad (como `ModuleEvolution2.jl`).** Script: `programas/revision/dos_haces.jl`.
  - Los mapas de calor de la Fig. `fig: two_beams` son el `heatmap(ym, xl, ...)` directo de la grilla: imagen de $255\times255$ píxeles ($L=256$) y ejes en $[-25,25]$ ($R=25$). Control: la Fig. 2 (5.1.1, $L=512$) tiene $511\times511$; las figuras hechas con la función interpolada `mapa_color` tienen $499\times499$.
  - Con $\varphi$ a la mitad, $R=25$ y $a=3$: en $z=100$ el máximo de $|u_1|$ es 2.66, con centroide $(-5.84,-3.25)$; en $z=200$, 2.04 y $(1.77,5.55)$. En la figura: 2.65 y $(-5.98,-3.29)$; 2.05 y $(1.66,5.56)$. Iguales con $L=128$ y $L=256$, y con orden 8 y orden 12.
  - Con $R=50$ no coincide: 3.42 y $(-3.60,-1.24)$ en $z=100$.
  - Con el módulo correcto y $a=3$ tampoco: 3.28 y $(-6.73,-5.67)$ en $z=100$. Con $\mathrm{sech}$, el haz colapsa.
  - $h=0.04$: la Fig. `fig: PyHtwo` tiene 7501 puntos en $z\in[0,300]$. Orden 12: la deriva de $\mathcal H$ coincide con la de la figura en $z=50$.
- Los scripts escriben los datos de las figuras en `articulo/graficos/*.dat` con los parámetros en el encabezado: si las autoras los tienen, confirman todo directamente.

### Residuo estacionario en la Sección 5.2 (26/11/2026, en azul)

Corridas con `programas/revision/estacionario_residuo.jl` (el residuo es exactamente el de la Observación 3.2(b); $\mathcal P(v_0)=P$; $\mathcal J_0<0$):

| Vórtice, $c=0.1$, $L=128$ | $\mathcal R(1)$ | $\mathcal R(8)$ | $\mathcal R(16)$ | $\mathcal J(16)$ |
|---|---|---|---|---|
| $h=0.02$ | 1.65 | 2.90 | 3.40 (mínimo 1.6 en $t\approx1$) | −152.5236 |
| $h=0.01$ | 0.78 | 0.29 | 0.26 (piso desde $t\approx12$) | −152.5279 |
| $h=0.005$ | 0.78 | 0.21 | 0.042 (sigue bajando) | −152.5278 |

- **El piso del residuo es error de discretización temporal**: baja con $h$. La grilla no influye: con $L=256$, para $t\ge0.5$, las diferencias relativas son $\le2\times10^{-5}$ (vórtice) y $\sim10^{-13}$ (dato radial). Al inicio $\mathcal J_0$ depende de $L$ ($-0.32$ con $L=128$, $-1.60$ con $L=256$) porque $\varphi_0=c|v_0|$ no es suave en el origen; en ambos casos es negativo.
- **Dato radial de igual potencia** ($\tilde a=a\beta/\sqrt2$, $c\approx0.096$ óptima, $\mathcal J_0\approx-116$): llega a $\mathcal J\approx-270.0$, contra $-152.5$ del vórtice. Confirma que el vórtice no es minimizador.
- **En el artículo (en azul):** párrafo sobre la convergencia con $\mathcal R(t)$, nueva figura `fig: residual` (`graphics/residuo_vortice_est.eps`, hecha con pgfplots; fuentes en `programas/revision/figura_residuo/`) y la frase del dato radial completa.
- Se agregó `graphics/residuo_vortice_est-eps-converted-to.pdf` porque la conversión automática de `.eps` no corre en la nube.

### Corridas de la Sección 5 (27/11/2026)

Scripts en `programas/revision/` (ver `LEEME.md`). Máquina: Intel Xeon @ 2.10 GHz, 4 núcleos, 16 GB (nube).

- **Error vs. CPU (Reviewer 1, punto 5), en azul en la 5.3:** el Cuadro 3 y el cociente $\varrho$ quedaron comentados (con `%` y una nota) y se reemplazaron por la Fig. `fig: work_precision` (`graphics/error_cpu.eps`, fuentes en `programas/revision/figura_error_cpu/`).
  - Corridas: Strang y extrapolación de órdenes 2–16, $L=128$, $R=40$, $z=5$, $h=5/2^j$; 4 hilos (5 repeticiones) y 1 hilo (3).
  - La referencia es de orden 8 con $h=5/256$, porque con orden 16 los pesos amplifican el redondeo ($2\sum|c_i|=119$). La referencia está a $\le10^{-12}$ de las otras.
  - Resultados (4 hilos):
    - error $10^{-6}$: Strang 5 s; órdenes 4–12, $\le0.5$ s;
    - error $10^{-8}$: órdenes 6–16, $\le1$ s; orden 4, 2 s; Strang, unos 60 s (extrapolado);
    - error $10^{-11}$: órdenes 8 y 12, ~1 s; orden 4, 8 s.
  - Aceleración con 4 hilos frente a 1: 1.4, 1.9, 2.2, 2.5 y 2.2 para $p=4,6,8,12,16$. Los ideales son $(k+1)/2$ = 1.5, 2 y 2.5 para $k\le4$.
  - Desvío estándar menor que el 15 % de la mediana en las corridas de más de 0.5 s.
  - **Conviene repetir la medición en la i7** con el mismo script (el texto aclara en qué máquina se midió).
  - **El 01/12/2026, a pedido de la autora, se acortó el párrafo final de la 5.3** (antes de las Conclusiones; 274 → 168 palabras, en azul). Se sacaron el paso $h\approx8\times10^{-4}$ de Strang, la comparación con el orden 4 en $10^{-8}$, la repetición del trabajo cuadrático y la deducción del speed-up ideal (que ya está en la 4.3). Quedan los tiempos a igual precisión, lo del orden 16, que con 1 hilo las conclusiones son las mismas, y los speed-ups medidos frente al ideal $(k+1)/2$.
- **Convergencia espacial (Reviewer 1, punto 7), en azul en la 5.3, Cuadro `tab: space`:** $R=40$, orden 12, $h=0.05$, $z=5$, contra $L=512$. Error relativo: $8.1\times10^{-4}$ ($L=64$), $1.5\times10^{-8}$ (128), $1.8\times10^{-13}$ (256). Convergencia espectral.
- **Dominio (Reviewer 1, punto 7), en el mismo cuadro:** vórtice estable hasta $z=50$, $\delta=0.3125$, orden 6, $h=0.1$, contra $R=80$.

  | $R$ | Error de $|u|$ en $[-10,10]^2$ | Desvío de $r(z)$ | Error de $u$ |
  |---|---|---|---|
  | 20 | $1.7\times10^{-2}$ | $1.7\times10^{-2}$ | 2.0 |
  | 40 | $5.4\times10^{-4}$ | $2.3\times10^{-3}$ | $6.6\times10^{-2}$ |
  | 60 | $1.7\times10^{-5}$ | $2.6\times10^{-4}$ | $1.5\times10^{-3}$ |

  - La causa es la longitud de la respuesta no local, $\ell=\sqrt{\nu/(2q)}\approx11.2$.
  - **Qué mide cada columna (verificado el 01/12/2026 recalculando con `comparar_espacial.jl`):**
    - convergencia espacial: error relativo de $u$ (complejo) en $z=5$, en una grilla de $201\times201$ que cubre todo $[-40,40]^2$;
    - dominio: errores de $u$ y de $|u|$ en $z=50$ en $[-10,10]^2$, porque los dominios son distintos; el desvío de $r(z)$ es el máximo en $0\le z\le50$.
  - **El 01/12/2026 el Cuadro `tab: space` se partió en (a) y (b)** (en azul; (a) al lado de (b), con `\small`, sin desbordes), con el error de $u$ del dominio como columna, y se aclaró en el texto y en el pie qué se mide en cada uno. Antes las dos partes compartían filas y el pie no decía la ventana $[-10,10]^2$. La respuesta al punto 7 del Reviewer 1 se ajustó igual.
  - La fase es más sensible que el módulo: deriva de fase acumulada.
  - Las conclusiones citaban `tab:cost`: ahora citan `tab:L_h,tab:order,tab: space` y `fig: work_precision`, en azul.
- **Perturbaciones del vórtice inestable con el modelo correcto y $a=2$** ($L=256$, $R=25$, orden 6, $h=0.01$):
  - **Modo $m=4$:** lo siembra la grilla (simetría $D_4$; $A_4(0)=2.9\times10^{-5}$, y $5.7\times10^{-6}$ con $L=384$). Crece durante la contracción y llega a 0.1 en $z\approx1.65$, sin importar $L$, $h$ ni $R$.
  - **Modo $m=2$:** es exactamente cero en aritmética exacta; nace del redondeo ($10^{-16}$). La partición en dos llega en $z\approx5.2$–$5.5$ según $L$, $h$ y $R$.
  - **Perturbación $10^{-3}\cos m\alpha$:** $A_m$ llega a 0.1 en $z=2.3$, 1.6, 1.5 y 1.5 para $m=1$ a 4. Con $m=2$ y $\varepsilon=10^{-5}$, en 2.2.
  - Modos: $A_m=|\int|u|^2e^{-im\alpha}|/\int|u|^2$.
- **Hallazgo: la Fig. 2 (5.1.1) no corresponde al modelo del artículo.**
  - Con el modelo correcto y $a=2$, el anillo colapsa en $z\approx1.7$ ($\max|u|^2=440$) y se parte en dos en $z\approx5.5$. En la Fig. 2 y en la curva de $\mathcal H$ de la Fig. 3, el colapso es en $z\approx2.95$ y la partición en $z\approx10.5$.
  - `ModuleEvolution2.jl` usa `G.*dst(w)`; `ModuleEvolutionOneBeam.jl` y `ModuleEvolution.jl` usan `2.0*G.*dst(w)`. `ModuleEvolution2.jl` resuelve $\nu\Delta\varphi-2q\varphi+|u|^2=0$, es decir, $\varphi$ a la mitad.
  - Equivale al modelo correcto con $a=\sqrt2$ y $|u|$ multiplicado por $\sqrt2$.
  - Corrida de prueba ($a=\sqrt2$, módulo correcto, máximos de $|u|$ multiplicados por $\sqrt2$):

    | $z$ | Corrida | Fig. 2 |
    |---|---|---|
    | 2.8 | 8.7 | 8.6 |
    | 3.0 | 14.4 | 14.3 |

    El colapso es en $z\approx2.95$ y $A_2$ llega a 0.1 en $z\approx11$. **Confirmado.**
  - Usan el factor correcto la 5.1.2 (`ModuleEvolutionOneBeam.jl`) y la 5.2 (`ModuloEstacionario.jl`, `G = 2/(...)`). **El ejemplo de dos haces (5.1.3) también se hizo con $\varphi$ a la mitad** (ver arriba): equivale al modelo correcto con $a_1=a_2=3/\sqrt2$.

- **Perturbaciones para el caso de la Fig. 2 ($a=\sqrt2$, modelo correcto; $R=25$, $L=256$, orden 6, $h=0.01$, $z\le14$).** El 30/11/2026, a pedido de la autora, la 5.1.1 quedó con un solo párrafo en azul: la definición de $A_m$ (con la aclaración $A_{-m}=A_m$, porque $|u|^2$ es real), la siembra por la grilla y por el redondeo, la tasa de $A_2$ ($\approx3.8$), la partición en $z\approx11$ (cambia menos del 7 % con $L$, $h$ o $R$) y la perturbación $\varepsilon\cos2\vartheta$ (partición en 2.8 y 4.0). La Fig. `fig: modes` (`graphics/modos_vortice.eps`, fuentes en `programas/revision/figura_modos/`) quedó comentada con `%`; para restaurarla, descomentarla. Los detalles completos siguen en la respuesta al punto 9 del Reviewer 1 en la carta. Resultados:
  - **$A_4$:** lo siembra la grilla ($3\times10^{-5}$). Crece en el autoenfoque ($z\approx3$) pero no pasa de 0.06 antes de la partición; no la produce.
  - **$A_1,A_2,A_3$:** nacen del redondeo ($10^{-16}$) y crecen exponencialmente después del autoenfoque. El más rápido es $A_2$, con tasa $\approx3.8$.
  - **Partición en dos** ($A_2=0.1$): $z\approx11.0$. Con $L=384$, $h=0.005$ o $R=37.5$ da 10.2–10.3 (menos de 7 % de cambio). En la Fig. 2 (con $R=20$, $L=512$, orden 12) es $\approx10.5$.
  - **Perturbación $10^{-3}\cos m\vartheta$:** $A_m=0.1$ en $z\approx3.9$, 2.8 y 3.3 para $m=1,2,3$. Con $m=4$ no cambia nada (partición en 10.5 por $A_2$). Con $m=2$ y $\varepsilon=10^{-5}$, en 4.0; $4.0+\ln(10^{11})/3.8\approx10.7$, coherente con 10.2–11.0.
  - **Los fragmentos no son vórtices:** la fase da 0 vueltas alrededor de cada pico. Por eso el texto ahora dice "two beams without phase singularity" (en azul).
  - **Opción (A) aplicada en azul:** el pie de la Fig. 2 dice $a=\sqrt2$. **Falta regenerar las Figs. 2–3** con el módulo correcto (la escala de colores se divide por $\sqrt2$). Si las autoras eligen (B), hay que deshacer ese cambio y rehacer el estudio con $a=2$; esos datos ya están (corridas `fase2`).
  - El artículo pasó de 35 a 37 páginas con las figuras nuevas de la Sección 5, y a 36 al quitar la figura de los modos.

## Pendiente

Los números de línea son de `BRS_CMA_rev.tex` y aproximados.

### Secciones 1–3

1. **Comparación con métodos recientes de alto orden** (Reviewer 1, punto 2). No hay marcadores `[REF]` en el archivo. Candidatas, **a verificar**:
   - Bao, Jaksch y Markowich, JCP (2003);
   - Antoine, Bao y Besse, CPC (2013);
   - Bao y Du, SISC (2004);
   - Bao, Jiang, Tang y Zhang, JCP (2015);
   - Hansen y Ostermann, BIT (2009);
   - Castella, Chartier, Descombes y Vilmart, BIT (2009).
2. **Afiliaciones** (M1, M2): están comentadas y el PDF muestra "1,1" sin direcciones. Hay que descomentarlas. En las líneas 33–80 queda además un frontmatter viejo comentado que conviene borrar.
3. ~~Coeficientes iguales~~: resuelto con la fórmula explícita de $P_0$ (ver "Decisiones de las autoras").
4. **Citas a verificar:**
    - Lieb–Loss: Teorema 4.2, Sección 3.3, Teorema 3.4, Teorema 6.17 y Lema 7.17;
    - Cazenave: Proposición 1.7.1 (Strauss) y Capítulos 4 y 5 (argumento local de la Proposición 3.2).
5. **Observación 3.2(b)** promete que "convergence is assessed numerically in Section 5": la Sección 5 tiene que mostrar el residuo (ver Sección 5).

### Sección 4

- **Lo que dicen los códigos (`programas/`, revisados el 20/11/2026):**
  - **Extrapolación:** los pesos de los códigos (órdenes 4, 6, 8 y hasta 16) coinciden con $c_i/2$, $c_i=\prod_{j\ne i}n_i^2/(n_i^2-n_j^2)$, $n_i=i$. Fórmula **confirmada**.
  - **Composición:** Lie–Trotter con $s=1,\dots,k$ subpasos, en los dos órdenes ($AB$ y $BA$), combinados con esos pesos.
  - **Estacionario (`ModuloEstacionario.jl`):** el subflujo $B$ se calcula a su vez con una extrapolación de orden 6 de Lie–Trotter de $B_1$ y $B_2$ (anidada), y el esquema externo es de orden 8 (`tsm_8`). El orden efectivo es entonces 6, no 8. No baja a 1.
  - **Paralelización:** solo en la evolución (`ModuleEvolution.jl`), con un hilo por cada $i=1,\dots,k$: costo serie $k(k+1)$ composiciones (cuadrático), en paralelo $2k$ (lineal), con $k$ hilos. En el estacionario el bucle paralelo está comentado; solo se paraleliza $B_1$ por filas de la grilla.
  - **Criterio de parada:** no hay; se integra hasta un tiempo final fijo que se ingresa por teclado. **El residuo $\mathcal R(t)$ no se calcula en el código.**
  - **Multifase:** no está implementado. `ModuloEstacionario_N.jl` usa la restricción de potencia total $\mathcal E/P$.
  - **Parámetros de la Sección 5.2 (`stationary_52.jl`):** $N=1$, $R=20$, $L=128$, $\nu=500$, $q=2$, $\sigma=\gamma=1$, $a=2.5$, $\beta=3.5$, $\varphi_0=|v_0|/(5q)$, es decir $c=0.1$; $P=\mathcal P(v_0)$, así que $\mathcal P(v_0)\le P$ se cumple con igualdad. **El paso $h$ y el tiempo final se ingresan por teclado y no quedaron registrados.**
    - Las figuras dan **$h=0.01$ y $t_f=16$**: cada curva de `P_vortice_est`, `E_vortice_est` y `R_vortice_est` tiene 1601 puntos equiespaciados entre $t=0$ y $t=16$, y el script guarda un punto por paso.
    - Las autoras creen que fue $h=0.02$ (que es el paso que la Sección 5.1.2 reporta para el vórtice estable). **A confirmar antes de reportarlo**; por ejemplo, volviendo a correr `stationary_52.jl` y comparando con las figuras.
  - El código confirma el error de signo de la solución lineal de $\varphi$ (en el código el signo está bien).
- **Condición de $B_1$: verificada.** El texto la afirma en la frase en azul después de $B_2$. El subpaso más grande de $B_1$ es $h$ mismo (caso $s=1$).
  - Con el perfil final de la Fig. `fig: v_vs_r`, el tiempo de explosión más chico es ~0.13 (en $r\approx1.4$). Tanto $h=0.01$ como $h=0.02$ cumplen de sobra.
  - Condición suficiente (no va en el artículo): si $\varphi\ge0$, $a=\varphi$, $b=|v|/\sqrt2$, entonces $(a+b)'\le2(a+b)^2$, y no hay explosión mientras el subpaso cumpla $h_{\rm sub}<1/\big(2\max_{l,m}(\varphi_{l,m}+|v_{l,m}|/\sqrt2)\big)$.
  - Con los perfiles de la Fig. `fig: v_vs_r` ($\max|v|\approx6.8$, $\max\varphi\approx1.85$) alcanza con $h_{\rm sub}\lesssim0.075$.
  - Tiempos exactos de explosión: $\operatorname{artanh}(\kappa/\varphi_0)/(2\kappa)$ si $\epsilon=\kappa^2>0$ y $\varphi_0>\kappa$; $1/(2\varphi_0)$ si $\epsilon=0$ y $\varphi_0>0$; $(\frac\pi2-\arctan(\varphi_0/\kappa))/(2\kappa)$ si $\epsilon=-\kappa^2<0$.
- **El Algoritmo 2 dice que se calcula $\mathcal R(t)$ en cada paso, pero el código todavía no lo hace.** Hay que agregarlo a `ModuloEstacionario.jl` / `stationary_52.jl` antes de reportar la Sección 5.
- **Largo** (opcional): la notación matricial $\Lambda$ aparece dos veces y el párrafo de las líneas ~651–655 repite en parte la introducción.

### Sección 5

- **Opción (A) elegida y terminada el 03/12/2026 (Figs. 2 y 7).**
  - Los nueve paneles se volvieron a dibujar con la escala de colores dividida por $\sqrt2$; la imagen es la misma. Scripts en `programas/revision/figura_escala/`; los originales están en el commit `5cfcca6`.
  - Máximos de las escalas originales → nuevos:
    - Fig. 2: 2.14→1.52, 8.73→6.17, 14.37→10.16, 7.14→5.05, 10.56→7.47, 12.94→9.15;
    - Fig. 7: 3.00→2.12, 2.66→1.88, 2.04→1.44.
  - Las Figs. 3 y 8 (variaciones relativas) no cambian.
  - En la carta, los puntos 8 y 9 del Reviewer 1 ya no están en rojo.
- **(Histórico) Decisión de las autoras sobre la Fig. 2 (5.1.1).** Opciones:
  - **(A) recomendada:** mantener el caso de la figura y corregir $a=2\to a=\sqrt2$ en el texto y en el pie. Volver a hacer las Figs. 2–3 con `unstable_vortex_511.jl` ($R=20$, módulo correcto, $a=\sqrt2$). Las imágenes actuales coinciden con las de ese caso salvo el factor $\sqrt2$ en la escala de colores.
  - **(B):** mantener $a=2$ y rehacer las figuras. Cambia la dinámica: colapso en 1.7 y partición en 5.5.
  - Ya se volvió a $R=20$ en la 5.1.1. Orden 12 y $h=0.01$, confirmados.
  - Para regenerar con (A): `unstable_vortex_511.jl` con `R = 20.0` y `a = sqrt(2)`. El `evol` de `ModuleEvolutionOneBeam.jl` usa `tsm6_p`: para orden 12, cambiar a `tsm12_p`. Las imágenes van a coincidir con las actuales hasta $z\approx3$ (salvo la escala de colores, dividida por $\sqrt2$). La partición tardía depende del redondeo.
  - El estudio de perturbaciones para $a=\sqrt2$ ya está en el texto. Si se elige (B), rehacerlo con los datos de $a=2$.
- **(Histórico; ya resuelto con la opción A el 03/12/2026) Dos haces (5.1.3), la misma decisión (A)/(B):**
  - **(A), aplicada en azul:** el pie dice $a_1=a_2=3/\sqrt2$ y el texto da los parámetros ($[-25,25]^2$, $255\times255$ puntos, orden 12, $h=0.04$). Falta regenerar las Figs. `fig: two_beams` y `fig: PyHtwo` con el módulo correcto y $a=3/\sqrt2$: las imágenes son iguales salvo la escala de colores (dividida por $\sqrt2$); las variaciones relativas de $\mathcal P$ y $\mathcal H$ no cambian.
  - **(B):** mantener $a=3$ y rehacer las figuras; la dinámica cambia (ver arriba).
- **Error en `ModuleEvolution.jl`:** el `dst` usa un buffer global (`DSTP.U`), así que los `tsm*_p` con más de un hilo se pisan el buffer y dan NaN. `dos_haces.jl` lo reemplaza por una versión que reserva su propio buffer. Avisar a las autoras: si corrieron con varios hilos, ese módulo no sirve tal cual.
- **Hecho el 27/11/2026 (en azul):**
  - 5.1.2: "change is reduced to the radius" reemplazado. El ancho oscila entre $r\approx1.98$ y $2.47$ con período $\approx22.6$, y $A_m<3\times10^{-4}$.
  - Costo unificado en el abstract, la introducción y las conclusiones: a igual precisión, mucho más eficientes que Strang; trabajo cuadrático y tiempo aproximadamente lineal en paralelo.
  - 5.1.3: parámetros de dos haces.

### Sección 6 (hecho el 01/12/2026, en azul)

- **Conclusiones reescritas y condensadas**: de 622 a 303 palabras (Reviewer 3, punto 1). La versión anterior quedó comentada con `%` debajo, para comparar o restaurar.
- Lo que se corrigió:
  - la cita del caso $N=1$ pasó de `Borgna2014`, que es sobre métodos de splitting y no sobre existencia, a `Panayotaros2014`;
  - ya no aparece "ground state" (Reviewer 1, punto 6); se dice que la convergencia del flujo solo se evalúa numéricamente;
  - "fourth-order" pasó a "of arbitrary order";
  - se quitó el párrafo de la "general spatial dimension $N$" (M12), que era falso, y con él la frase sobre propagación tridimensional.
- Se mantiene "we remove the gap" con el agregado de que solo el caso crítico sigue abierto. También se mantienen el costo (trabajo cuadrático, tiempo lineal en paralelo) y las referencias a los Cuadros 1–3 y a la Fig. 13.
- Trabajo futuro: estabilidad dinámica de los estados estacionarios calculados y estabilización de vórtices con un haz gaussiano adicional.

---

## Carta de respuesta (`CAMWA_comentarios_referis_actualizado.tex`)

- **Estado al 28/11/2026:** están redactadas las 37 respuestas. Compila sin errores (12 páginas).
  - Las de Reviewer 1, ítem 3, y Reviewer 2, ítem (3), se reescribieron el 01/12/2026 (en magenta) con el resultado nuevo sobre $P_0$.
  - Las respuestas citan la numeración de la versión revisada actual (por ejemplo, Prop. 3.2, Obs. 3.2(b), ec. (16), (25), Subsección 4.3, Algoritmos 1–2, Figs. 12 (residuo) y 13 (error vs. tiempo), Cuadro 3). Si cambia la numeración, hay que revisarlas. El 30/11/2026 se renumeraron las figuras porque se quitó la de los modos.
  - Lo que depende de algo pendiente está en **rojo** (`{\color{red} ...}`), con una nota en castellano entre corchetes para las autoras. Hay que borrar esas notas antes de enviar.
- **Partes en rojo:**
  - Reviewer 1, punto 10: respuesta propuesta sobre experimentos; falta que la decidan las autoras.
  - Reviewer 2, general 2 (longitud): el artículo pasó solo de 40 a 34 páginas.
  - M1–M2: las afiliaciones están comentadas.
  - M13 y Reviewer 3, punto 4: formato de las referencias.
- **Longitud** (palabras separadas por espacios, fórmulas incluidas; mismo método que el ~11 240 de antes):
  - original: 11 228, 40 páginas;
  - actual (28/11): 10 830, 37 páginas (−3.5 %). Desde el 30/11, sin la figura de los modos y con la 5.1.1 resumida: 36 páginas.
  - actual (01/12), con las Conclusiones condensadas: 10 169, 35 páginas (−9.4 % en palabras, −12.5 % en páginas).
  - actual (01/12), con la Proposición 3.1 nueva: 10 106, 34 páginas (−10 % en palabras, −15 % en páginas).
  - Por partes: las Secciones 1–3 con el abstract pasaron de 7231 a 4496 (−38 %); las Secciones 4–6, de 3942 a 6279 (+59 %), por lo que pidió el Reviewer 1.
  - Para acercarse al 20–30 % pedido: condensar las Conclusiones y pasar material de la Sección 5 a un apéndice o a material suplementario.
- **Página citada por los referís:** coincide con la de la compilación del original (40 páginas): "radius stabilizes" en la p. 33, "dimension $N$" en la p. 38 y $M$ en la p. 26.
- **Párrafo de estructura de la introducción:** todavía habla de "a comparison of execution times for different temporal orders". Conviene actualizarlo, porque la 5.3 ahora compara error y tiempo, y estudia la convergencia espacial.
- **Novedad:** responder juntos el punto 2 del Reviewer 1 y el ítem (5) del Reviewer 2. Se puede citar el párrafo nuevo en azul de la introducción.
- **Núcleo de (20):** para el ítem (2) del Reviewer 2 y el punto 4 del Reviewer 1, la fórmula correcta es:
  $$\varphi(t)=e^{-qt}K(\tfrac{\nu t}{2})*\varphi_0+\int_0^t e^{-q(t-s)}K(\tfrac{\nu(t-s)}{2})*w(s)\,ds,\qquad K(\mathbf r,\tau)=(4\pi\tau)^{-1}e^{-|\mathbf r|^2/(4\tau)}.$$
- **Young:** para el ítem (1) del Reviewer 2 y el punto 2 del Reviewer 3, la igualdad con el mínimo era correcta, pero la subsección se eliminó y Young se cita donde se usa (Evans, Apéndice B.2).
