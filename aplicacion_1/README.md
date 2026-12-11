# Rediseño con ESM3 de una enzima conservada de una ruta de antibiótico - IPNS

Este módulo evalúa hasta qué punto la confianza predictiva de ESM3 (pTM, pLDDT) se corresponde con la similitud estructural respecto a una proteína de referencia. El caso de estudio es la **isopenicilina N sintasa (IPNS)**, una enzima de la ruta de biosíntesis de la penicilina.

La estrategia se inspira en la generación del esmGFP de Hayes et al. (2025): se fijan los residuos catalíticos (identidad y coordenadas del esqueleto) y ESM3 genera el resto de la proteína. Se trata de una **evaluación puramente computacional**; no hay validación experimental.


## Proteína de estudio

| Campo | Valor |
|---|---|
| Enzima | Isopenicilina N sintasa (IPNS), EC 1.21.3.1 |
| Organismo | *Aspergillus nidulans* |
| UniProt | P05326 |
| Estructura | PDB 1BK0, cadena A |
| Resolución | 1.30 Å, estructura silvestre, complejo con Fe y sustrato ACV |
| Residuos modelados | 329 de 331 (faltan Met1 y Gly2; la numeración PDB empieza en el residuo 3) |
| Motivo catalítico | His214, Asp216 e His270, que coordinan el hierro a 2.07–2.21 Å |

**Por qué esta proteína.** Pertenece a una ruta antibiótica corta (en hongos intervienen tres genes y aquí solo se interviene uno), es una enzima con muchos homólogos y existe una estructura silvestre de alta resolución con el sitio activo ocupado.

| Dato | Fuente | Cómo se obtuvo | Uso |
|---|---|---|---|
| Estructura de referencia | RCSB PDB, entrada 1BK0 | Descarga del archivo en formato PDB | Referencia estructural, coordenadas del motivo y control positivo |
| Motivo catalítico | Estructura 1BK0 | Búsqueda con Biopython de los residuos a menos de 2.8 Å del hierro | Prompt de ESM3 y cálculo del cRMSD |
| Homólogos (búsqueda funcional) | UniProt | Búsqueda por número EC 1.21.3.1 y descarga en FASTA (`[uniprot_ec.fasta]`) | Alineamiento y análisis de conservación |
| Homólogos (búsqueda por similitud) | UniProt BLAST | BLAST de P05326 contra UniRef90 (500 resultados). Del archivo de salida se reconstruyeron las secuencias con identidad ≥40 % y cobertura ≥85 % (`ipns_blast_reconstruida.fasta`) | Alineamiento y análisis de conservación |
| Alineamiento múltiple | Generado en este trabajo | MAFFT (`--auto`) sobre los homólogos filtrados y la secuencia de referencia (REF) | Entropía por posición, identidad media por pares y novelty |
| Modelo | ESM3 abierto (`esm3_sm_open_v1`) `[confirmar tamaño de parámetros]` | Pesos preentrenados cargados con el paquete `esm` | Generación de estructura y secuencia, y plegado de los diseños |

**Preprocesamiento de homólogos.** Se partió de **95 secuencias** . Se descartaron las que tenían más del 1 % de letras no estándar y las de longitud fuera de ±15 % de la referencia. Después se aplicó un filtro de identidad mínima con la referencia (`--min-id [valor usado]`) y se eliminó la redundancia por encima del 90 % de identidad. Quedaron **66 homólogos no redundantes**, que con la referencia suman **67 secuencias alineadas**.

**Resumen de conservación.** Identidad media por pares de 51 %. El 7.6 % de las posiciones tiene conservación ≥95 %. La variabilidad por posición se mide con la entropía de Shannon, H_i = −Σ p_i(a) log₂ p_i(a). `[añadir conservación y entropía de H214, D216 e H270]`.

**Datos generados.** 44 diseños de ESM3 con sus métricas (pTM, pLDDT, cRMSD del motivo, identidad máxima contra homólogos) y dos controles, la secuencia nativa y una secuencia barajada.

### Orden de ejecución: 
1. src/preparar_alineamiento.py
2. notebooks/ESM3_1BK0.ipnyb

### Secciones del notebook
1. Preprocesamiento: Se obtiene la proteína y sus homólogos
2. Conservación: Entropía por posición, % conservado, identidad media por pares; verifica que el motivo sea conservado
3. Prompt: Fija identidad y coordenadas (N, CA, C) de los residuos catalíticos y enmascara el resto
4. Generación: Estructura → filtro por cRMSD → secuencia → rondas de re-enmascarado y re-plegado
5. Evaluación: cRMSD del motivo <1.5 Å, pTM >0.8, pLDDT >0.8
6. Controles: Nativa (positivo) y secuencia barajada (negativo)
7. Novedad: Identidad máxima contra homólogos naturales
8. Gráficas

### Fuentes externas
El modelo abierto es esm3-sm-open-v1 (1.4B). El artículo usó el 7B, que solo se ofrece por Forge (API, acceso beta). Documenta qué tamaño usaste: con 1.4B el resultado puede ser peor que el del artículo.

Los pesos abiertos son de uso no comercial y exigen aceptar la licencia en Hugging Face.

