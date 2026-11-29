# Trabajo-final-de-Principios-de-Programacion-Bioinformatica
Trabajo final de Principios de Programación Bioinformática: desarrollo de dos scripts con tres análisis bioinformáticos cada uno para el procesamiento de archivos de secuencias en formato FASTQ.



# DIES IRAE
### Auditoría comparativa de librerías FASTQ mediante análisis composicional y cobertura teórica

## 1. Descripción general

DIES IRAE es un script desarrollado en Bash para automatizar el procesamiento y la comparación de múltiples librerías de secuenciación en formato FASTQ paired-end.

El programa detecta automáticamente los archivos R1 y R2 presentes en el directorio de trabajo, extrae las secuencias y realiza análisis comparativos utilizando una referencia genómica común.

El script comprende tres componentes principales:

1. **GC Fingerprint & Semáforo:** calcula el porcentaje GC de cada librería, lo compara con el de la referencia y clasifica las desviaciones mediante un semáforo.
2. **K-mer Signature:** identifica la presencia o ausencia de los 256 tetrámeros posibles (k=4) y compara los perfiles de las librerías mediante el índice de similitud de Jaccard.
3. **Coverage Estimation:** estima la cobertura teórica dividiendo el total de bases procesadas entre la longitud de la referencia.

El propósito es facilitar una auditoría composicional preliminar, identificar desviaciones entre librerías y generar reportes comparativos que permitan una revisión inicial de los datos.

## 2. Objetivo

Automatizar el procesamiento de múltiples librerías FASTQ paired-end para comparar su composición de nucleótidos, identificar desviaciones en el contenido GC, evaluar similitudes mediante tetrámeros y estimar la cobertura teórica respecto a un genoma de referencia.

## 3. Requisitos

### 3.1. Entorno de ejecución

- Sistema operativo GNU/Linux.
- Intérprete Bash.
- Archivos FASTQ paired-end previamente descomprimidos.
- Genoma de referencia en formato FASTA, previamente descomprimido.
- Todas las librerías de una misma ejecución deben ser compatibles con una referencia común.

### 3.2. Comandos utilizados

El script utiliza los siguientes comandos y herramientas:

| Comando | Función dentro del script |
|---|---|
| `cat` | Combina los archivos R1 y R2. |
| `sed` | Extrae las líneas correspondientes a las secuencias FASTQ. |
| `tr` | Convierte las bases a mayúsculas y elimina saltos de línea. |
| `grep` | Filtra cabeceras, identifica bases y cuenta coincidencias. |
| `wc` | Cuenta bases, líneas y coincidencias. |
| `cut` | Extrae los campos de los resultados intermedios. |
| `awk` | Procesa secuencias, calcula estadísticas y compara perfiles. |
| `mkdir` | Crea el directorio de resultados. |
| `printf` | Genera las tablas TSV y muestra los estados del semáforo. |
| `echo` | Muestra mensajes informativos. |
| `rm` | Elimina archivos temporales. |

También se utilizan variables, arrays, bucles `for`, condicionales `if`, operaciones aritméticas, sustitución de comandos, tuberías y redirecciones.

En AWK se emplea la función `substr()` para recorrer las secuencias y extraer los tetrámeros.

## 4. Organización de los archivos de entrada

El programa detecta automáticamente los archivos que terminan en `_1.fq` y busca su correspondiente archivo `_2.fq`.

Ejemplo de organización para un análisis de ADN mitocondrial humano:

```text
proyecto_dies_irae/
├── dies_irae.sh
├── chrM.fa
├── M117-bl_1.fq
├── M117-bl_2.fq
├── M117-ch_1.fq
├── M117-ch_2.fq
├── M117C1-bl_1.fq
├── M117C1-bl_2.fq
├── M117C1-ch_1.fq
└── M117C1-ch_2.fq
```

Los nombres de las librerías pueden variar, siempre que se mantenga la siguiente nomenclatura:

- `_1.fq`: primera lectura (R1).
- `_2.fq`: segunda lectura (R2).

**Importante:** no deben mezclarse librerías de organismos incompatibles con la misma referencia. Por ejemplo, las librerías mitocondriales humanas deben analizarse utilizando `chrM.fa`, mientras que las de *Escherichia coli* requieren su propia referencia genómica.

Para analizar diferentes organismos, se deben organizar los archivos en directorios separados y ejecutar el script con la referencia correspondiente a cada conjunto.

## 5. Configuración del script

La configuración se encuentra al inicio del archivo:

```bash
REF="chrM.fa"
OUT="resultados_dies_irae"
UMBRAL_VERDE=2
UMBRAL_AMARILLO=5
```

Descripción de las variables:

| Variable | Función |
|---|---|
| `REF` | Nombre del archivo FASTA de referencia. |
| `OUT` | Directorio donde se almacenarán los resultados. |
| `UMBRAL_VERDE` | Diferencia máxima de GC para obtener el estado verde (2 puntos porcentuales). |
| `UMBRAL_AMARILLO` | Límite superior de la categoría amarilla (5 puntos porcentuales). |

Para utilizar otro genoma de referencia, se modifica la variable `REF` antes de ejecutar el script.

## 6. Instrucciones de ejecución

1. Colocar el script, los archivos FASTQ y la referencia FASTA en el mismo directorio.
2. Verificar que los archivos R1 y R2 estén correctamente emparejados.
3. Modificar la variable `REF` si se utiliza una referencia diferente.
4. Ejecutar el siguiente comando:

```bash
bash dies_irae.sh
```

5. El programa detectará las librerías disponibles, procesará sus secuencias y generará automáticamente el directorio `resultados_dies_irae`.

## 7. Metodología de análisis

### 7.1. Detección y validación de librerías

El script busca automáticamente los archivos que cumplen el patrón `*_1.fq` mediante un bucle `for`.

A partir del nombre de cada R1, identifica el nombre base de la librería y localiza el archivo R2 correspondiente.

Antes de continuar, comprueba:

- Existencia y contenido de la referencia.
- Presencia de al menos un archivo R1.
- Existencia de su correspondiente archivo R2.
- Que los archivos FASTQ no estén vacíos.
- Que se hayan extraído secuencias para realizar el análisis.

Cuando alguna de estas condiciones falla, el programa muestra un mensaje de error y finaliza la ejecución mediante `exit 1`.

### 7.2. Extracción y procesamiento de secuencias

Los archivos R1 y R2 se combinan mediante `cat`.

Posteriormente, `sed -n '2~4p'` extrae las líneas que contienen las secuencias de los registros FASTQ (líneas 2, 6, 10, 14, etc.).

Finalmente, `tr 'acgt' 'ACGT'` convierte las bases minúsculas a mayúsculas para estandarizar el procesamiento.

Las secuencias obtenidas se almacenan temporalmente para realizar los análisis posteriores.

### 7.3. GC Fingerprint & Semáforo

Se contabilizan las bases G y C de cada librería y se calcula su porcentaje GC:

\[
GC(\%)=\frac{G+C}{\text{Bases totales}}\times100
\]

El porcentaje GC de cada librería se compara con el de la referencia mediante la diferencia absoluta:

\[
\Delta GC=|GC_{\text{librería}}-GC_{\text{referencia}}|
\]

La desviación se clasifica mediante tres estados:

| Diferencia absoluta | Estado | Interpretación |
|---|---|---|
| ≤ 2 pp | VERDE | GC cercano al de la referencia. |
| > 2 y ≤ 5 pp | AMARILLO | Revisar posibles sesgos o mezcla de material genético. |
| > 5 pp | ROJO | Desviación elevada; investigar posibles fuentes de contaminación. |

Los estados se muestran mediante colores ANSI en la terminal y también se registran en `semaforo_gc.tsv`.

**Interpretación:** el semáforo funciona como un indicador exploratorio de desviaciones composicionales. Una diferencia de GC no confirma contaminación, ya que también puede deberse a sesgos de secuenciación, preparación de librerías o características de la muestra.

### 7.4. K-mer Signature: identificación de tetrámeros

El programa analiza los tetrámeros presentes en las secuencias mediante ventanas consecutivas superpuestas de cuatro bases, utilizando `substr()`.

Para una secuencia de ADN formada por las bases A, C, G y T existen:

\[
4^4=256
\]

combinaciones posibles de tetrámeros.

Cada tetrámero se representa mediante un valor binario:

- **1:** tetrámero detectado al menos una vez en la librería.
- **0:** tetrámero no detectado.

De esta manera, cada librería obtiene un perfil binario de 256 posiciones.

Posteriormente, se contabilizan los tetrámeros presentes y ausentes, y se registra individualmente cada tetrámero ausente.

### 7.5. Comparación de perfiles mediante Jaccard

Los perfiles binarios obtenidos se utilizan para comparar las librerías entre sí.

Para cada pareja se identifican:

- **Intersección:** tetrámeros presentes en ambas librerías.
- **Unión:** tetrámeros presentes en al menos una de las dos librerías.

La similitud se calcula mediante el índice de Jaccard:

[
J(A,B)=\frac{|A\cap B|}{|A\cup B|}\times100
]

El resultado se expresa como porcentaje y permite construir una matriz de similitud entre todas las librerías procesadas.

Un valor elevado representa una mayor coincidencia en los tetrámeros detectados, aunque no demuestra que las muestras pertenezcan al mismo organismo.

7.6. Coverage Estimation: cobertura teórica

La cobertura se estima mediante la relación entre el total de bases procesadas y la longitud de la referencia:

[
C_{\text{teórica}}=\frac{\text{Bases totales de R1 y R2}}{\text{Longitud de referencia}}
]

El resultado se expresa como un múltiplo de cobertura (X).

Esta estimación considera todas las bases de las lecturas y no verifica si realmente se alinean con la referencia.

Por tanto, representa una cobertura teórica y no sustituye la cobertura efectiva obtenida mediante alineamiento.

8. Archivos de salida

El programa genera seis archivos TSV dentro del directorio resultados_jurado.

Archivo

Descripción

gc_muestras.tsv

Registra el porcentaje GC de cada librería, el GC de la referencia y su diferencia absoluta.

semaforo_gc.tsv

Presenta la diferencia GC, la clasificación mediante semáforo y su interpretación.

perfil_kmers.tsv

Resume la cantidad de tetrámeros presentes y ausentes por librería.

kmers_ausentes.tsv

Registra individualmente los tetrámeros que no fueron detectados.

matriz_jaccard.tsv

Contiene los porcentajes de similitud entre las librerías comparadas.

cobertura.tsv

Presenta las bases procesadas, la longitud de referencia y la cobertura teórica estimada.

Los archivos TSV utilizan tabuladores como separadores, por lo que pueden visualizarse mediante herramientas de hojas de cálculo o procesarse desde la terminal.

9. Interpretación de resultados

Los resultados deben interpretarse de manera conjunta y considerando las características de las librerías analizadas.

Una diferencia pequeña de GC indica que la composición global de la librería es cercana a la referencia.

Una diferencia elevada de GC representa una desviación que requiere investigación, pero no confirma contaminación.

Un número elevado de tetrámeros presentes indica que se detectaron más combinaciones de cuatro bases.

Una similitud de Jaccard elevada indica que dos librerías comparten una proporción considerable de sus tetrámeros detectados.

Una cobertura teórica elevada representa una mayor cantidad de bases secuenciadas respecto a la longitud de referencia, pero no garantiza que todas correspondan al genoma esperado.

10. Limitaciones del programa

Los archivos FASTQ deben estar previamente descomprimidos y utilizar la extensión .fq.

La nomenclatura de las librerías debe seguir el patrón _1.fq para R1 y _2.fq para R2.

Se utiliza una única referencia por ejecución, por lo que no deben mezclarse librerías incompatibles con ella.

El programa no comprueba que el número de líneas de los FASTQ sea múltiplo de cuatro ni que R1 y R2 contengan exactamente el mismo número de lecturas.

El porcentaje GC se calcula mediante división entera, por lo que los resultados no conservan decimales.

Los umbrales del semáforo son criterios exploratorios y no estándares universales para detectar contaminación.

La identificación de tetrámeros utiliza exclusivamente presencia o ausencia, sin considerar su frecuencia de aparición.

La saturación de los 256 tetrámeros puede reducir la capacidad de diferenciación entre librerías, especialmente cuando se procesan grandes cantidades de lecturas.

El índice de Jaccard no permite identificar por sí solo el organismo de origen.

La cobertura calculada es teórica y no considera alineamiento, lecturas no mapeadas ni posibles duplicados.

11. Consulta de resultados

Después de ejecutar el programa, se pueden visualizar los resultados mediante los siguientes comandos:

ls resultados_dies_irae

cat resultados_dies_irae/gc_muestras.tsv
cat resultados_dies_irae/semaforo_gc.tsv
cat resultados_dies_irae/perfil_kmers.tsv
cat resultados_dies_irae/kmers_ausentes.tsv
cat resultados_dies_irae/matriz_jaccard.tsv
cat resultados_dies_irae/cobertura.tsv

12. Información del proyecto

Característica

Descripción

Nombre

DIES IRAE

Lenguaje

Bash

Entorno

GNU/Linux

Formato de entrada

FASTQ paired-end (.fq)

Referencia

FASTA (.fa)

Procesamiento

Automatizado y multi-librería

Análisis principales

GC, tetrámeros y cobertura teórica

Método de comparación

Índice de Jaccard

Formato de salida

TSV
