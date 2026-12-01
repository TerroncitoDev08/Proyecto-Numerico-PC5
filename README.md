# PROYECTO-NUMERICO-PC5

## SALIDA DE LA CONSOLA

### Datos de la señal

| Parámetro | Valor |
|---|---|
| N (muestras) | 243938 |
| Duración | 20.328 s |
| RPM en archivo | 1796 → 29.9333 Hz |

#### Verificación numérica

| Prueba | Error |
|---|---|
| QR | 2.13e-15 |
| Ecuaciones normales | 5.38e-15 |
| Cholesky vs NumPy | 3.23e-14 |

### Estimación de f0 (señal completa)

| Método | f0 (Hz) | Iteraciones | Evaluaciones de J |
|---|---|---|---|
| Suma armónica | 29.93068 | – | – |
| Secante | 29.931178 | 7 | 16 |
| Bisección | 29.931178 | 26 | 56 |
| Híbrido | 29.931178 | 7 | 18 |

#### Referencias

| Referencia | Valor (Hz) |
|---|---|
| Etiqueta (tag) | 29.93333 |
| FFT con padding, 1x | 29.95228 |
| FFT con padding, 12x | 29.93127 |
| FFT sin padding, 1x | 29.95843 |
| df (señal completa) | 0.04919 |

### Armónicos

Amplitud en unidades del registro.

| Armónico | Frecuencia (Hz) | Amplitud |
|---|---|---|
| 1x | 29.931 | 2.251e-03 |
| 2x | 59.862 | 9.638e-04 |
| 3x | 89.794 | 3.094e-03 |
| 4x | 119.725 | 4.439e-03 |
| 5x | 149.656 | 4.386e-03 |
| 6x | 179.587 | 8.730e-04 |
| 7x | 209.518 | 2.045e-04 |
| 8x | 239.449 | 4.873e-04 |
| 9x | 269.381 | 1.547e-04 |
| 10x | 299.312 | 6.362e-05 |
| 11x | 329.243 | 4.052e-04 |
| 12x | 359.174 | 1.590e-02 |
| Línea 60 Hz | 60.000 | 3.156e-03 |

### Frecuencias de falla

| Falla | Frecuencia (Hz) | Amplitud | Relación con el piso |
|---|---|---|---|
| FTF | 11.921 | 3.106e-05 | 0.4 × |
| BSF (2x) | 141.081 | 1.948e-04 | 2.4 × |
| BPFO | 107.297 | 2.635e-04 | 3.3 × |
| BPFI | 162.083 | 6.012e-04 | 7.4 × |

- **Piso de ruido** (mediana de 40 frecuencias vacías): 8.08e-05
- **Varianza explicada por el modelo:** 3.02 %

### Ventanas de 2 s

| Ventana | Secante (Hz) | Bisección (Hz) | Híbrido (Hz) | It. sec | It. bis | It. híb | Secante fuera del intervalo |
|---|---|---|---|---|---|---|---|
| 0 | 29.931127 | 29.931127 | 29.931127 | 6 | 29 | 6 | No |
| 1 | 30.165622 | 29.933788 | 29.933788 | 9 | 29 | 7 | Sí |
| 2 | 29.637557 | 29.932651 | 29.932651 | 16 | 29 | 7 | Sí |
| 3 | 29.969178 | 29.932176 | 29.932176 | 10 | 29 | 7 | Sí |
| 4 | 29.931464 | 29.931464 | 29.931464 | 6 | 29 | 6 | No |
| 5 | 30.171767 | 29.932333 | 29.932333 | 9 | 29 | 7 | Sí |
| 6 | 29.804335 | 29.932703 | 29.932703 | 10 | 29 | 7 | Sí |
| 7 | 29.931048 | 29.931048 | 29.931048 | 6 | 29 | 6 | No |
| 8 | 29.932018 | 29.932018 | 29.932018 | 6 | 29 | 6 | No |
| 9 | 29.932117 | 29.932117 | 29.932117 | 6 | 29 | 6 | No |

**Estadísticos (n = 10):**

| Media | Desv. | Mínimo | Máximo |
|---|---|---|---|
| 29.932143 | 0.000818 | 29.931048 | 29.933788 |

### Sensibilidad a T

| T (s) | df (Hz) | FFT (Hz) | Secante (Hz) | \|err\| | Iteraciones |
|---|---|---|---|---|---|
| 0.25 | 4.0000 | 32.0000 | 29.11597 | 8.15e-01 | 10 |
| 0.50 | 2.0000 | 34.0000 | 29.94604 | 1.49e-02 | 8 |
| 1.00 | 1.0000 | 34.0000 | 29.93321 | 2.04e-03 | 7 |
| 2.00 | 0.5000 | 34.5000 | 29.93113 | 5.14e-05 | 6 |
| 5.00 | 0.2000 | 34.4000 | 29.93170 | 5.25e-04 | 7 |
| 10.00 | 0.1000 | 30.0000 | 29.93119 | 1.32e-05 | 7 |
| 20.33 | 0.0492 | 29.9584 | 29.93118 | 0.00e+00 | 7 |

### Condicionamiento

Modelo con 2x y 60 Hz + frecuencias de falla.

| T (s) | k(A) | k(AᵀA) | Error QR | Error ec. normales |
|---|---|---|---|---|
| 0.02 | 1.10e+16 | 1.21e+32 | 7.2e+02 | nan |
| 0.05 | 5.30e+03 | 2.81e+07 | 6.2e-13 | 8.6e-10 |
| 0.10 | 8.81e+01 | 7.76e+03 | 1.8e-14 | 3.9e-13 |
| 0.25 | 3.23e+01 | 1.04e+03 | 1.1e-14 | 1.3e-14 |
| 0.50 | 1.61e+01 | 2.59e+02 | 2.2e-15 | 1.3e-14 |
| 1.00 | 8.07e+00 | 6.51e+01 | 2.8e-15 | 3.9e-15 |
| 2.00 | 4.09e+00 | 1.67e+01 | 3.0e-15 | 4.0e-15 |
| 5.00 | 1.80e+00 | 3.25e+00 | 5.4e-15 | 2.7e-15 |
| 20.00 | 1.48e+00 | 2.18e+00 | 4.7e-15 | 1.3e-14 |

### Costo computacional

| Concepto | Valor |
|---|---|
| N | 243938 |
| p | 27 |
| Flops QR | 355,648,482 |
| Flops ecuaciones normales | 177,837,363 |
| Tiempo QR | 0.7844 s |
| Tiempo ecuaciones normales | 0.0294 s |
| Tiempo FFT (pad 16) | 1.2994 s |

### Otros

- **Diferencia relativa máx. de amplitudes (diezmada vs original):** 0.003171
- **Orden observado de la secante:** 0.259, 17.635, 0.183, 10.323, 1.162, 1.828

### Salidas generadas

- `figuras/`
- `resultados_4_5.json`