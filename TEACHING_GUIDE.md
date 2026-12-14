# Laboratorio 5 — Fotónica programable

Guía docente del repositorio independiente `ipsp-lab5`.
El material para estudiantes está en inglés, como el resto del curso.

## Material y ejecución

- [Notebook del laboratorio](./50_Programmable_Photonics.ipynb): teoría, esquemas,
  dos ejemplos ejecutados y ejercicios con espacios para las respuestas.
- [Modelo de PUC y malla](./programmable_photonics.py): NumPy y Matplotlib;
  solución de la realimentación mediante un sistema lineal de campos complejos.
- [Comprobaciones físicas](./tests/test_physics.py): conservación de potencia,
  reciprocidad, resonancia, acoplamiento crítico y apertura del anillo.

Ejecutar `uv sync` desde la raíz de este repositorio y seleccionar su entorno
`.venv` / Python 3.12. La simulación solo utiliza NumPy y Matplotlib;
no necesita el entorno, archivos ni instalación del laboratorio 4, ni ejecutar
FEMWELL, SAX o GDSfactory. Véanse las instrucciones del [README](./README.md).

Para verificar el modelo desde la raíz, con el entorno del proyecto:

```bash
uv run python -m unittest discover -s tests -p test_physics.py -v
```

Las celdas están resueltas como ejemplos iniciales; no contienen `...` que
impidan ejecutar el notebook completo. Las tareas del estudiante consisten en
predecir, modificar la programación y justificar las observaciones.

## Secuencia docente propuesta

| Bloque | Tiempo orientativo | Resultado |
|---|---:|---|
| PUC tipo MZI | 30 min | Relación entre fases de brazos, reparto de potencia y fase común |
| Malla y ejemplo 1 | 40 min | Acoplador ajustable, encaminamiento y compensación de pérdidas |
| Ejemplo 2 | 65 min | Anillo de 4 BUL, FSR, acoplamiento crítico, sintonía y apertura del lazo |
| Discusión y entrega | 15–30 min | Interpretación y conexión con los calentadores del laboratorio 4 |

El hardware contiene **dos caras cuadradas y siete PUCs**, una por arista. Las
caras comparten una PUC. Se muestran los dos raíles y los puertos de cada PUC;
no se trata de una cuadrícula decorativa sobre un modelo de anillo independiente.
La misma lista de conexiones se usa en los dos ejemplos.

Una PUC tiene dos híbridos 2×2 y dos fases independientes. No es simplemente
el MZI de un solo calentador y divisores 1×2 del laboratorio 4: esa diferencia
se explica antes de introducir el modelo.

## Guía breve para el docente

Valores de referencia con los parámetros iniciales, no especificaciones de un chip:

| Magnitud | Resultado esperado |
|---|---:|
| Longitud de una BUL, incluida su PUC | 250 µm |
| Pérdida por BUL | 0.15 dB |
| Longitud de vuelta del anillo | 1000 µm |
| Pérdida de potencia por vuelta | 0.60 dB |
| FSR alrededor de 1550 nm | ≈ 0.5720 nm |
| Acoplamiento crítico de potencia | κ ≈ 0.1290 |
| κ para igual potencia en las dos salidas externas del ejemplo 1 | ≈ 0.5173 |
| Desplazamiento por π/2 de fase adicional | ≈ +0.1430 nm |

- **Ejercicio 1:** 20:80 exige κ = 0.8; 70:30 exige κ = 0.3. Usar
  θ = arcsin(√κ). La fase común cambia campos pero no las potencias de una PUC
  aislada. No debe eliminarse al simular interferencia o realimentación.
- **Ejercicio 2:** la salida directa atraviesa 1 BUL y la desviada 3 BUL.
  Al cambiar `v0_1` de cross a bar, la luz desviada sale por `h0_0:a1`.
  La compensación de pérdidas requiere κ > 0.5.
- **Ejercicio 3:** a resonancia y acoplamiento crítico, la potencia por through
  tiende a cero. No hay puerto drop: la energía se absorbe en las pérdidas del
  modelo. La potencia circulante puede superar a la de entrada sin ganancia.
  Un anillo single-bus ideal sin pérdidas tiene potencia through igual a uno,
  aunque su fase sí presenta resonancias. Abrir `h0_0` elimina las resonancias
  y desvía luz hacia `h0_0:a1`.
- Al duplicar la longitud de cada BUL, el FSR se reduce aproximadamente a la
  mitad. También cambia la pérdida por vuelta: hay que recalcular κ crítico y
  la fase de referencia, no solo el eje de longitudes de onda.

### Convenciones importantes

La transferencia ideal utiliza una convención de fases de híbridos explícita:
`U = exp(iφ) [[cosθ, i sinθ], [i sinθ, cosθ]]`. En sentido inverso se usa
`U.T`, no su adjunta. El módulo incluye propagación y pérdida de inserción
también en la PUC acopladora. La atenuación de vuelta usada para el cálculo
crítico incluye las cuatro BUL. Las esquinas son conexiones ideales sin
retardo adicional.

La fase de actuador se supone constante en el pequeño intervalo espectral.
No se afirman corrientes, potencia eléctrica ni una calibración experimental.
La conexión con Δneff(I) del laboratorio 4 queda como extensión opcional.

### Elección de topología

Se implementa una **malla cuadrada real a nivel de conectividad**, no una malla
hexagonal. El objetivo es empezar con un recorrido de solo cuatro PUCs y un
mapa de puertos corto. Una versión hexagonal necesita otro grafo de conexiones
y su propia validación. El notebook enlaza trabajos originales sobre ambas
arquitecturas; no pretende reproducir sus chips ni sus parámetros medidos.

El modelo no incluye reflexiones, dispersión de acopladores, errores de
fabricación ni crosstalk térmico. La figura es un esquema de conectividad,
no un layout fabricable. Las PUCs no utilizadas se aparcan en cross para
evitar resonadores aislados ideales y facilitar la interpretación.
