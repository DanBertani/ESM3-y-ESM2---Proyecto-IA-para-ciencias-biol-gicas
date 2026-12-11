# Réplica del experimento "500 millones de años" con ESM3 — familia RFP - TagRFP

TagRFP, estructura 3M22 del Protein Data Bank. Se compara ESM3 (que acepta instrucciones de secuencia y estructura) con ESM-2 (solo secuencia).

> Es un **estudio piloto**: la muestra es pequeña por límites de cómputo (GPU T4 de Colab) y no hay validación experimental.

### Datos utilizados:
| Archivo | Qué contiene | Fuente | Cómo se obtuvo | Para qué se usa |
|---|---|---|---|---|
| `reference_rfp.pdb` | Estructura experimental de la RFP de referencia, TagRFP [PDB 3M22: confirma] | RCSB Protein Data Bank | Descarga directa de la entrada | Fuente de las coordenadas del prompt y del cromóforo |
| `reference_rfp.fasta` | Secuencia de la referencia (235 residuos) | RCSB PDB | Descarga del FASTA de la misma entrada | Secuencia base del prompt y de las anclas |
| `natural_fps.fasta` | Secuencias de proteínas fluorescentes conocidas (el «mundo conocido») | FPbase | API REST de FPbase, filtrando secuencias válidas y duplicadas | Medir novedad (vecino más cercano), controles naturales y aleatorios |
| `fpbase_meta.csv` | Metadatos (nombre, emisión, UniProt, etc.) | FPbase | Misma descarga | Opcional, análisis de la Sección 7 |
| `clock_calibration.csv` | Pares de proteínas fluorescentes de especies de antozoos, con identidad y millones de años desde su ancestro común (`species_a, species_b, mya, identity`) | [UniProt para las secuencias y TimeTree para los tiempos: confirma] | [con `00b_build_clock_calibration.py`] | Calibrar el «reloj evolutivo» (Sección 5) |

Los datos ; se reconstruyen con `functions/00_download_data.py` y `functions/00b_build_clock_calibration.py`.


### Orden de ejecución: 
1. src/00_downlodad_data.py
2. src/00b_build_clock_calibration.py
3. notebooks/ESM3_RFP.ipnyb

### Secciones del notebook
1. Lectura de la estructura de referencia. Se detecta el cromóforo, que aparece como un residuo modificado, se lista los residuos a menos de 4.5 å y se guarda las coordenadas del esqueleto.
2. Generación con ESM3 por cadena de pensamiento - propone una estructura desde el prompt, filtra por cercanía al motivo del cromóforo, genera la secuencia y alterna plegado y re-secuenciación
3. Muestreo enmascarado iterativo con ESM-2:  muestreo enmascarado iterativo con solo las identidades de las anclas
4. Escalera de validación-Cada secuencia se pliega de nuevo con ESMFold - replegado con ESMFold, perplejidad con ESM-2, identidad al vecino natural, hidrofóbicos expuestos y Jacobiano categórico, con controles naturales y aleatorios
5. Reloj Evolutivo - ajuste identidad–tiempo y conversión de cada diseño a «años equivalentes»
6. Figuras análogas al artículo

### Configuración utilizada (`config.yaml`)

- Prompt: 7 anclas (cromóforo: posiciones 64–66; entorno del sitio activo: 92, 148, 165 y 203) y fragmento estructural 60–70; 12 residuos con coordenadas.
- Generación: 4 pasos de decodificación por pista, temperatura 0.7, 3 rondas, rechazo si la desviación del motivo es mayor a 3 Å.
- Intentos: 5 diseños aceptados de 300 (1.7 %), limitado por recursos.
- Evaluación final: 3 diseños ESM3, 2 de ESM-2, 3 naturales y 1 control aleatorio.

### Extras
- Config ##configuración exacta usada
- src/common.py
- src/utils.py

### Fuentes externas
El modelo abierto es esm3-sm-open-v1 (1.4B). El artículo usó el 7B, que solo se ofrece por Forge (API, acceso beta). Documenta qué tamaño usaste: con 1.4B el resultado puede ser peor que el del artículo.

Los pesos abiertos son de uso no comercial y exigen aceptar la licencia en Hugging Face.

### Lo que el análisis computacional no puede demostrar 
Fluorescencia: Los predictores de estructura no codifican la química del cromóforo y probablemente no se plieguen igual de bien

Los controles que sí discriminan: mutaciones aleatorias equiparadas en número (deben degradar pLDDT y perplejidad) y el baseline ESM-2.

Alta confianza no es igual a función

