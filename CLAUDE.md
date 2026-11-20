# Revisión del manuscrito CAMWA-D-26-01378

**Título:** *Analysis and high-order splitting methods for multi-beam interactions in nematic liquid crystals*
**Autores:** Rocío Balderrama, Diego Rial, Constanza Sánchez F. de la Vega (autora de correspondencia)
**Revista:** Computers and Mathematics with Applications (Elsevier). Editora: Fleurianne Bertrand.
**Plazo del mail del editor:** 6 de noviembre de 2026. Ya pasó: confirmar con la editora si hay extensión.

Este archivo resume una conversación previa (en claude.ai) donde se trabajó la revisión. Las respuestas al usuario van en **español**; el artículo y la carta de respuesta, en **inglés**.

---

## Archivos

| Archivo | Qué es |
|---|---|
| `BRS_CMA_rev_1_intro.tex` | **Versión de trabajo actual.** Igual a `BRS_CMA_rev_1.tex` más la propuesta en azul para la Sección 1. |
| `BRS_CMA_rev_1.tex` | Versión anterior, editada por los autores. |
| `BRS_CMA.tex` | Manuscrito original enviado (referencia para comparar). |
| `references.bib`, `graphics/` | Bibliografía y figuras. |
| `CAMWA_answer.tex` | Carta de respuesta (borrador, estilo de `MBS_answer.tex`). Respuestas aún sin completar. |
| `Comments_on_CMA2026a.pdf` | Informe del **Reviewer 4**. |
| `Report__CAMWA_D_26_01378.pdf` | Informe "PDF" (número de referí desconocido). |
| `Review_report_for_CAMWA-D-26-01378.docx` | Informe "Word" (otro referí, número desconocido). |
| Mail del editor | Contiene el informe del **Reviewer 2**. |

## Convenciones técnicas

- Clase `elsarticle`; codificación del `.tex`: **latin-1** (`\usepackage[latin1]{inputenc}`). Leer y escribir el archivo como latin-1, no como UTF-8.
- Los cambios propuestos se marcan en azul con `{\color{blue} ...}`. **No usar** `\textcolor{...}{...}` para bloques con varios párrafos: no admite líneas en blanco y ya causó un error de compilación.
- La instalación local de la autora es de 2017 (`siunitx` v2.7g). Por eso se propusieron tablas sin `siunitx`, con la macro `\newcommand{\sci}[2]{$#1\times 10^{#2}$}`. Verificar si ya se aplicó.
- Al hacer cambios: tocar solo lo pedido, conservar todas las etiquetas `\label` que se referencian en otras secciones y no inventar referencias bibliográficas.

---

## Los cuatro informes

### Reviewer 2 (en el mail)
- Abstract de 150–200 palabras.
- Reducir la longitud total un 20–30 %.
- Condensar la Sección 2: dejar solo lo que se usa y citar lo clásico.

### Reviewer 4 (`Comments_on_CMA2026a.pdf`)
1. Condensar el abstract, el párrafo de estructura de la introducción y las Conclusiones.
2. Dar referencias para la desigualdad de Young (2.1) y la de Gagliardo–Nirenberg (2.3). Notación: tiempo $z$ (p. 9) vs. $t$ (p. 17).
3. Notación: $u(g\mathbf r)=e^{in\theta}u(\mathbf r)$ (p. 6) y "solutions $(v,\varphi)$" (p. 12).
4. Unificar el formato de las referencias.

### Informe PDF
- A.1: la igualdad de Young con mínimo en 2.1, y su referencia.
- A.2: el núcleo debe ser $K(\nu t/2)$, no $K(\nu t)$, en (20).
- A.3: el caso $P=P_0$ no se discute, y la dependencia de $P_0$ en los coeficientes no está establecida.
- A.4: $V_{n_1}V_{n_2}=V_{n_1+n_2}$ debería ser una inclusión.
- A.5: explicitar la novedad, dado que la convergencia ya está probada en general.
- A.6: hay typos y notación inconsistente.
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

### Informe Word (`.docx`)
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

---

## Hecho hasta ahora (Secciones 1–3)

- **Longitud:** las secciones 1 a 3 pasaron de ~6950 a ~4100 palabras (−41 %); el artículo completo, de ~11 240 a ~8150 (−28 %).
- **Introducción:**
  - condensada;
  - contribuciones como un único párrafo corrido;
  - párrafo de estructura reducido.
- **Sección 2:**
  - se eliminó la subsección de Young;
  - Gagliardo–Nirenberg se redujo a Ladyzhenskaya (2) más la desigualdad (3) en $L^3$ por interpolación;
  - DST mínima, con la errata de la fórmula inversa corregida;
  - TSM breve;
  - el material de vórtices pasó a la Subsección 3.4.
- **Sección 3** (reescrita). Notación: $\|\cdot\|=L^2$, $\langle\cdot,\cdot\rangle$ el producto interno real, $\mathcal Q$, $\mathcal B$, $\mathcal J=\mathcal Q-\mathcal B=\mathcal E+\mathcal I$.
  - **Teorema 3.1:** la cota $H^1$ está en la prueba; los $\mathcal P_j$ conservados están en el enunciado; Young para convoluciones se cita como Lieb–Loss, Teorema 4.2.
  - **Lema 3.1:** $|\mathcal B|\le\delta\mathcal Q+C_\delta\mathcal P^4$, de donde $\mathcal J\ge\frac12\mathcal Q-C\mathcal P^4$. Corrige una falla de la versión original, que no daba coercividad.
  - **Proposición 3.1:**
    - $-\infty<I_P\le0$;
    - (i) $P<P_0$: $\mathcal J>0$ y el ínfimo no se alcanza;
    - (ii) $P>P_0$: el ínfimo se alcanza en funciones radiales, no negativas y decrecientes;
    - (iii) $I_{P_0}=0$;
    - cota $P_0\ge\tilde P=\frac{q}{4C_L^2}\min_j\sigma_j/\gamma_j^2$.
  - **Observación 3.1** (escala): $P_0=\mu P_0^*$, con $P_0$ proporcional a $q$ e independiente de $\nu$. Los autores la reescribieron normalizando con $\sigma_{tot}$ y $\gamma_{tot}$.
  - **Proposición 3.2:** une los casos de una restricción y multifase; el núcleo está corregido, $K(\nu t/2)$ con fuente $w$; da la identidad $\frac{d}{dt}\mathcal J=-\|\partial_tv\|^2-\|\partial_t\varphi\|^2$.
  - **Observación 3.2:** (a) los estados estacionarios del flujo; (b) residuo de cuadrado integrable, sin afirmar convergencia; (c) estabilidad de la restricción, con (19)=`eq: epsilon_neg`.
  - Atendidos: A.1, A.2, A.3, A.4, M4, M5–M8, M10 y los puntos 3, 4 y 6 (parte teórica) del informe Word.
- **Propuesta en azul en la Sección 1** (`BRS_CMA_rev_1_intro.tex`, líneas 136 y 138):
  - afirmación del umbral moderada;
  - novedad numérica explícita;
  - párrafo de estructura actualizado;
  - se cerró una llave `{` que había quedado abierta en la línea 138.
- **Abstract propuesto** (~165 palabras, un párrafo). Verificar si ya se insertó; el archivo tenía un marcador `...`.
- **MSC 2020 propuesto:** `35Q55 \sep 76A15 \sep 78A60 \sep 35A15 \sep 65M70 \sep 65M12`. Verificar en msc2020.org.

## Pendiente en las Secciones 1–3

1. Completar los tres `\textbf{[REF]}` de la Sección 1. Candidatas, **a verificar**:
   - Bao, Jaksch y Markowich, JCP (2003);
   - Antoine, Bao y Besse, CPC (2013);
   - Bao y Du, SISC (2004);
   - Bao, Jiang, Tang y Zhang, JCP (2015);
   - Hansen y Ostermann, BIT (2009);
   - Castella, Chartier, Descombes y Vilmart, BIT (2009).

   Confirmar también dos frases: "often of low order" y "not directly applicable to the real-valued material response".
2. **`\cite{Borgna2014}` en las líneas 136 y 1148:** para el resultado con $N=1$ está mal citado; Borgna2014 es el artículo de splitting. La autora dijo que ya lo corrigió; verificar. Probablemente debe ser `Panayotaros2014` o `Borgna2018`. La cita de la línea 196 (Sección 2.3) sí es correcta.
3. **Afiliaciones:** están comentadas y el PDF muestra "1,1" sin direcciones. Descomentarlas (M1, M2).
4. **`\MSC[2008]`:** pasar a 2020 (M3).
5. **Sección 2:**
   - citar Lie–Trotter y Strang;
   - la entrada bibliográfica de Britanak2007 figura como "Preface, pages ix–x" y está mal.
6. **Lema 3.1:** $\delta$ se usa a la vez para el enunciado y para el $\varepsilon$ de Young; separarlos.
7. **Prueba de la Proposición 3.2:**
   - aclarar que la no linealidad es localmente Lipschitz de $H^1$ en $L^2$ y que se usa el efecto regularizante $\|e^{t\Delta}f\|_{H^1}\le C(1+t^{-1/2})\|f\|$;
   - "locally well-posed in $C^\infty((0,\infty),H^\infty)$" es impreciso.
8. **Observación 3.2(c), "considering a rescale":** reescalar con $\lambda<1$ aumenta $\mathcal J$. Alternativa rigurosa, la identidad sin restricción:
   $$\tfrac{d}{dt}\mathcal J=-\|\partial_tv\|^2-\|\partial_t\varphi\|^2+\tfrac{2}{P}\mathcal E^2\big(\tfrac{\mathcal P(v)}{P}-1\big).$$
   Con ella, por bootstrap, si $\eta=-\mathcal J(v_0,\varphi_0)>0$ y $\mathcal P(v_0)-P\le P\eta^2/(8C_1^2)$ con $C_1=C\mathcal P(v_0)^4$, entonces $\mathcal P(v(t))\to P$ exponencialmente.
9. **Etiqueta duplicada:** `eq: evol_P` está definida dos veces en la Sección 3.
10. **Marcador pendiente:** borrar `\textcolor{blue}{seguir desde aca}` al final de la Sección 3.
11. **Teorema 3.1:** se cita (2) dos veces seguidas en la prueba.
12. **Coeficientes iguales:** con $\sigma_j=\sigma$ y $\gamma_j=\gamma$, el problema variacional se reduce a un haz. Se toma $\rho=(\sum|v_j|^2)^{1/2}$, que cumple $|\nabla\rho|^2\le\sum|\nabla v_j|^2$, así que $I_P^{(N)}=I_P^{(1)}$. Falta decidir si se incluye. Propuesta positiva:
    $$\frac{\sigma_{\min}q}{\gamma_{\max}^2}P_0^{(1)*}\le P_0\le qP_0^{(1)*}\min_j\frac{\sigma_j}{\gamma_j^2}.$$
    La dinámica, en cambio, no se reduce.
13. **Citas a verificar:**
    - Lieb–Loss: Teorema 4.2, Sección 3.3, Teorema 3.4, Teorema 6.17 y Lema 7.17;
    - Cazenave: Proposición 1.7.1 (Strauss).
14. **Remark 3.2(b)** promete que "convergence is assessed numerically in Section 5"; la Sección 5 tiene que mostrar el residuo.

## Pendiente en las Secciones 4–6 (todavía no se trabajaron)

- **Sección 4:**
  - "for $m=1,\dots,M$" debe usar $N$ (M9);
  - pseudocódigo completo (Word, punto 8);
  - la solución exacta de B1 supone $\gamma_j=\gamma$.
- **Sección 5:**
  - curvas de error vs. CPU y comparación a igual precisión (Word, punto 5);
  - efecto del radio $R$ y convergencia espacial (Word, punto 7; recomendación del informe PDF);
  - residuo estacionario (Word, punto 6);
  - perturbaciones y sensibilidad de la ruptura de simetría (Word, punto 9);
  - parámetros faltantes: $h$, $R$ y $c$ (Word, punto 8);
  - "radius stabilizes" (M11);
  - la frase final de 5.2 quedó incompleta ("If we consider the initial data $\tilde v_0$…");
  - el carácter mal codificado en "Intel" (encoding).
- **Sección 6:**
  - condensar (Reviewer 4, punto 1);
  - moderar "remove the gap" y "complete description" (Word, punto 3);
  - evitar "ground state" (Word, punto 6);
  - "dimension $N$" (M12);
  - Borgna2014 (ver pendiente 2).
- **Consistencia:** la introducción dice que el costo es "cuadrático, lineal en paralelo"; la Sección 5 dice "lineal".
- La bibliografía incluye `Hauer2021` (Kurdyka–Łojasiewicz–Simon), posiblemente pensado para el punto 6 del informe Word.

## Carta de respuesta (`CAMWA_answer.tex`)

- **Falta el informe Word completo** (los 10 puntos); agregarlo como un referí más.
- El número del referí del informe PDF está como `\todo{number}`.
- Responder juntos el punto 2 del informe Word y el comentario A.5 del informe PDF.
- Para A.2 y el punto 4 del informe Word, la fórmula correcta es:
  $$\varphi(t)=e^{-qt}K(\tfrac{\nu t}{2})*\varphi_0+\int_0^t e^{-q(t-s)}K(\tfrac{\nu(t-s)}{2})*w(s)\,ds,\qquad K(\mathbf r,\tau)=(4\pi\tau)^{-1}e^{-|\mathbf r|^2/(4\tau)}.$$
- Para A.1: la igualdad con el mínimo era correcta, pero la subsección se eliminó y Young se cita donde se usa (Evans, Apéndice B.2).
