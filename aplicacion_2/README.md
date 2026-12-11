# Réplica del experimento "500 millones de años" con ESM3 — familia RFP - TagRFP

TagRFP, estructura 3M22 del Protein Data Bank

### Datos utilizados:

data/reference_rfp.pdb + .fasta	- RFP de referencia (estructura y secuencia madura)	- RCSB PDB / UniProt / FPbase

data/natural_fps.fasta -	FPs naturales y de ingeniería, el "mundo conocido"	- FPbase (se exportaron secuencias)

data/clock_calibration.csv -	pares de FPs de antozoos: identidad y MYA del ancestro común	- TimeTree


### Orden de ejecución: 
1. src/00_downlodad_data.py
2. src/00b_build_clock_calibration.py
3. notebooks/ESM3_RFP.ipnyb

### Secciones del notebook
1. Lectura de la estructura de referencia. Se detecta el cromóforo, que aparece como un residuo modificado, se lista los residuos a menos de 4.5 å y se guarda las coordenadas del esqueleto.
2. Generación con ESM3 por cadena de pensamiento 
3. Muestreo enmascarado iterativo con ESM-2
4. Escalera de validación-Cada secuencia se pliega de nuevo con ESMFold
5. Reloj Evolutivo
6. Figuras análogas al artículo

### Extras
- Config
- src/common.py
- src/utils.py

### Fuentes externas
El modelo abierto es esm3-sm-open-v1 (1.4B). El artículo usó el 7B, que solo se ofrece por Forge (API, acceso beta). Documenta qué tamaño usaste: con 1.4B el resultado puede ser peor que el del artículo.

Los pesos abiertos son de uso no comercial y exigen aceptar la licencia en Hugging Face.

### Lo que el análisis computacional no puede demostrar 
Fluorescencia: Los predictores de estructura no codifican la química del cromóforo y probablemente no se plieguen igual de bien

Los controles que sí discriminan: mutaciones aleatorias equiparadas en número (deben degradar pLDDT y perplejidad) y el baseline ESM-2.

Alta confianza no es igual a función

