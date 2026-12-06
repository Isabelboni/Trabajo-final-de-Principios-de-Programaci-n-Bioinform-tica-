# DIES IRAE
### Auditoría comparativa de librerías FASTQ mediante análisis composicional y cobertura teórica

## 1. Descripción general

DIES IRAE es un script desarrollado en Bash para automatizar el procesamiento y la comparación de múltiples librerías de secuenciación en formato FASTQ paired-end (Illumina).

El programa detecta automáticamente los pares R1/R2 presentes en el directorio de trabajo, extrae las secuencias y realiza análisis comparativos utilizando una referencia genómica común.

El script comprende tres componentes principales:

1. **GC Fingerprint & Semáforo:** calcula el porcentaje GC de cada librería, lo compara con el de la referencia y clasifica las desviaciones mediante un semáforo.
2. **K-mer Signature:** identifica la presencia o ausencia de los 256 tetrámeros posibles (k=4) y compara los perfiles de las librerías mediante el índice de similitud de Jaccard.
3. **Coverage Estimation:** estima la cobertura teórica dividiendo el total de bases procesadas entre la longitud de la referencia.

El propósito es facilitar una auditoría composicional preliminar, identificar desviaciones entre librerías y generar reportes comparativos que permitan una revisión inicial de los datos.

## 2. Objetivo

Automatizar el procesamiento de múltiples librerías FASTQ paired-end para comparar su composición de nucleótidos, identificar desviaciones en el contenido GC, evaluar similitudes mediante tetrámeros y estimar la cobertura teórica respecto a un genoma de referencia.

## 3. Requisitos

### 3.1. Entorno de ejecución

- Sistema operativo GNU/Linux (se utilizan únicamente comandos disponibles en Google Cloud Shell).
- Intérprete Bash.
- Archivos FASTQ paired-end **descomprimidos**, con extensión `.fq`.
- Genoma de referencia en formato FASTA, descomprimido, con el nombre `GENOMA_DE_REFERENCIA.fa` (o el nombre que se configure en la variable `REF`, ver sección 5).
- Todas las librerías de una misma ejecución deben ser compatibles con la referencia común.
- No requiere instalar paquetes ni conda.

### 3.2. Comandos utilizados

| Comando | Función dentro del script |
|---|---|
| `cat` | Combina los archivos R1 y R2 de cada librería. |
| `sed` | Extrae las líneas de secuencia de los registros FASTQ (`sed -n '2~4p'`). |
| `tr` | Elimina retornos de carro (`\r`) y convierte las bases a mayúsculas. |
| `grep` | Excluye las cabeceras de la referencia y cuenta bases G/C y tetrámeros presentes. |
| `wc` | Cuenta bases y coincidencias. |
| `cut` | Extrae los campos de los resultados intermedios. |
| `awk` | Detecta las librerías, recorre las secuencias, calcula estadísticas y la matriz de similitud. |
| `mkdir` | Crea el directorio de resultados. |
| `printf` y `echo` | Generan las tablas TSV y muestran el semáforo y los mensajes. |
| `rm` | Elimina los archivos temporales (mediante `trap ... EXIT`). |

También se utilizan variables, arrays de Bash, bucles `for`, condicionales `if/elif/else`, operaciones aritméticas, sustitución de comandos, tuberías y redirecciones.

En AWK se emplea la función `substr()` para recorrer las secuencias y extraer los tetrámeros.

## 4. Organización de los archivos de entrada

El programa detecta automáticamente los archivos que terminan en `_1.fq` y busca su correspondiente archivo `_2.fq`. El nombre de la librería es todo lo que precede a `_1.fq`.

Ejemplo de organización para un análisis de ADN mitocondrial humano:

```text
proyecto_dies_irae/
├── dies_irae.sh
├── GENOMA_DE_REFERENCIA.fa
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

**Importante:** el script debe ejecutarse **dentro de la carpeta** que contiene los datos, porque busca los archivos en el directorio actual. No deben mezclarse librerías de organismos incompatibles con la misma referencia: para analizar diferentes organismos, se deben organizar los archivos en carpetas separadas, cada una con su referencia, y ejecutar el script en cada una.

## 5. Opciones del script

El script **no recibe argumentos**: se ejecuta dentro de la carpeta de datos y su configuración está al inicio del archivo (Bloque 0):

```bash
REF="GENOMA_DE_REFERENCIA.fa"
OUT="resultados_dies_irae"
UMBRAL_VERDE=2
UMBRAL_AMARILLO=5
```

| Variable | Función | Valor por defecto |
|---|---|---|
| `REF` | Nombre del archivo FASTA de referencia. | `GENOMA_DE_REFERENCIA.fa` |
| `OUT` | Directorio donde se almacenarán los resultados. | `resultados_dies_irae` |
| `UMBRAL_VERDE` | Diferencia máxima de GC para obtener el estado verde (puntos porcentuales). | `2` |
| `UMBRAL_AMARILLO` | Límite superior de la categoría amarilla (puntos porcentuales). | `5` |

Para utilizar otro genoma de referencia, se renombra el archivo FASTA a `GENOMA_DE_REFERENCIA.fa` o se modifica la variable `REF` antes de ejecutar el script. Los umbrales se modifican de la misma forma.

## 6. Instrucciones de ejecución

1. Colocar el script, los archivos FASTQ y la referencia FASTA en el mismo directorio.
2. Verificar que cada `_1.fq` tenga su `_2.fq` correspondiente.
3. Modificar las variables del Bloque 0 si se desea otra referencia, otra carpeta de salida u otros umbrales.
4. Ejecutar:

```bash
bash dies_irae.sh
```

o, dando permisos de ejecución:

```bash
chmod +x dies_irae.sh
./dies_irae.sh
```

5. El programa detectará las librerías, procesará sus secuencias, mostrará el semáforo en pantalla y generará el directorio `resultados_dies_irae`.

**Para una prueba rápida con archivos grandes**, se puede crear un subconjunto de lecturas de cada par (manteniendo la misma cantidad en R1 y R2; cada lectura ocupa 4 líneas):

```bash
head -n 40000 muestra_1.fq > mini/muestra_1.fq
head -n 40000 muestra_2.fq > mini/muestra_2.fq
```

## 7. Metodología de análisis

### 7.1. Detección y validación de librerías

El script busca automáticamente los archivos que cumplen el patrón `*_1.fq` mediante un bucle `for` y guarda el nombre base de cada librería en un array. Los archivos R1 vacíos se ignoran.

Antes y durante el procesamiento, comprueba:

- Que la referencia exista y no esté vacía.
- Que la referencia contenga secuencia.
- Que exista al menos un archivo `_1.fq` con contenido.
- Que para cada librería existan R1 y R2 con contenido.
- Que se hayan extraído bases de cada librería.

| Situación | Mensaje | Código de salida |
|---|---|---|
| Falta la referencia o está vacía | `Falta GENOMA_DE_REFERENCIA.fa` | `1` |
| La referencia no contiene secuencia | `La referencia no contiene secuencia` | `1` |
| No hay archivos `*_1.fq` | `No se encontraron archivos *_1.fq` | `1` |
| Falta o está vacío R1 o R2 de una librería | `Falta el par FASTQ de <librería>` | `1` |
| No se extrajeron bases de una librería | `No se extrajeron lecturas de <librería>` | `1` |

Los archivos temporales (`secuencias.tmp`, `fila.tmp`, `perfiles.tmp`) se eliminan siempre al terminar, incluso si el script falla, gracias a `trap ... EXIT`.

### 7.2. Extracción y procesamiento de secuencias

Los archivos R1 y R2 de cada librería se combinan mediante `cat`. Luego se aplican, en tubería:

```bash
cat R1 R2 | tr -d '\r' | sed -n '2~4p' | tr 'acgt' 'ACGT'
```

- `tr -d '\r'` elimina retornos de carro de archivos creados en Windows.
- `sed -n '2~4p'` extrae las líneas 2, 6, 10, 14... (las secuencias de cada registro FASTQ).
- `tr 'acgt' 'ACGT'` pasa las bases minúsculas a mayúsculas para estandarizar el procesamiento.

Las secuencias se guardan temporalmente y un único `awk` recorre cada lectura base por base, contando lecturas, bases totales y bases G/C, y registrando los tetrámeros observados.

### 7.3. Análisis 1: GC Fingerprint & Semáforo

Se calcula el porcentaje GC de la referencia y de cada librería (división entera):

```text
GC(%) = (Número de G + Número de C) × 100 / Total de bases
```

El porcentaje GC de cada librería se compara con el de la referencia mediante la diferencia absoluta:

```text
ΔGC = | GC_librería − GC_referencia |
```

La desviación se clasifica mediante tres estados:

| Diferencia absoluta | Estado | Interpretación |
|---|---|---|
| ≤ 2 pp | VERDE | GC cercano a la referencia. |
| > 2 y ≤ 5 pp | AMARILLO | Revisar sesgo o posible mezcla. |
| > 5 pp | ROJO | Desviación alta; investigar posible contaminación. |

Los estados se muestran mediante colores ANSI en la terminal y también se registran en `semaforo_gc.tsv`.

**Interpretación:** el semáforo funciona como un indicador exploratorio de desviaciones composicionales. Una diferencia de GC no confirma contaminación, ya que también puede deberse a sesgos de secuenciación, preparación de librerías o características de la muestra.

### 7.4. Análisis 2: K-mer Signature

El programa analiza los tetrámeros presentes en las secuencias mediante ventanas consecutivas superpuestas de cuatro bases, utilizando `substr()`.

Para una secuencia de ADN formada por las bases A, C, G y T existen:

```text
4^4 = 256
```

combinaciones posibles de tetrámeros. Cada tetrámero se representa mediante un valor binario:

- **1:** tetrámero detectado al menos una vez en la librería.
- **0:** tetrámero no detectado.

De esta manera, cada librería obtiene un perfil binario de 256 posiciones (en orden alfabético AAAA, AAAC, ..., TTTT). Se contabilizan los tetrámeros presentes y ausentes, y se registra individualmente cada tetrámero ausente.

**Similitud de Jaccard.** Los perfiles de todas las librerías se comparan de a pares:

```text
J(A, B) = |A ∩ B| / |A ∪ B| × 100
```

donde A y B son los conjuntos de tetrámeros presentes en cada librería. En el script se calcula como la suma de los mínimos entre la suma de los máximos de los vectores binarios, lo que equivale al índice de Jaccard. El resultado es una matriz simétrica con 100 % en la diagonal.

### 7.5. Análisis 3: Coverage Estimation

La cobertura se estima mediante la relación entre el total de bases procesadas y la longitud de la referencia:

```text
C_teórica = Bases totales de R1 y R2 / Longitud de la referencia
```

La longitud de la referencia es el total de caracteres de secuencia (sin cabeceras ni saltos de línea). Si el FASTA tiene varios registros, se suman todos.

El resultado se expresa como un múltiplo de cobertura (X). Esta estimación considera todas las bases de las lecturas y no verifica si realmente se alinean con la referencia. Por tanto, representa una cobertura teórica y no sustituye la cobertura efectiva obtenida mediante alineamiento.

## 8. Archivos de salida

El programa genera seis archivos TSV dentro del directorio `resultados_dies_irae`.

| Archivo | Columnas | Descripción |
|---|---|---|
| `gc_muestras.tsv` | `Muestra`, `GC_muestra_pct`, `GC_referencia_pct`, `Diferencia_pp` | Porcentaje GC de cada librería, el GC de la referencia y su diferencia absoluta. |
| `semaforo_gc.tsv` | `Muestra`, `Diferencia_pp`, `Semaforo`, `Interpretacion` | Diferencia GC, clasificación mediante semáforo y su interpretación. |
| `perfil_kmers.tsv` | `Muestra`, `Kmers_presentes`, `Kmers_ausentes` | Cantidad de tetrámeros presentes y ausentes por librería (suman 256). |
| `kmers_ausentes.tsv` | `Muestra`, `Kmer_ausente` | Un tetrámero no detectado por fila y librería. |
| `matriz_jaccard.tsv` | una columna por librería | Porcentaje de similitud de Jaccard entre cada par de librerías. |
| `cobertura.tsv` | `Muestra`, `Bases`, `Longitud_referencia`, `Cobertura_X` | Bases procesadas (R1 + R2), longitud de la referencia y cobertura teórica. |

Los archivos TSV utilizan tabuladores como separadores, por lo que pueden abrirse en hojas de cálculo o procesarse desde la terminal. Si se ejecuta el script de nuevo, los resultados anteriores se sobrescriben.

## 9. Interpretación de resultados

Los resultados deben interpretarse de manera conjunta y considerando las características de las librerías analizadas.

- Una diferencia pequeña de GC indica que la composición global de la librería es cercana a la referencia.
- Una diferencia elevada de GC representa una desviación que requiere investigación, pero no confirma contaminación.
- Un número elevado de tetrámeros presentes indica que se detectaron más combinaciones de cuatro bases. Si todas las librerías tienen 256, el perfil está saturado y no discrimina.
- Una similitud de Jaccard elevada indica que dos librerías comparten una proporción considerable de sus tetrámeros detectados.
- Una cobertura teórica elevada representa una mayor cantidad de bases secuenciadas respecto a la longitud de referencia, pero no garantiza que todas correspondan al genoma esperado.

## 10. Limitaciones del programa

- Los archivos FASTQ deben estar previamente descomprimidos y utilizar la extensión `.fq`.
- La nomenclatura de las librerías debe seguir el patrón `_1.fq` para R1 y `_2.fq` para R2.
- Se utiliza una única referencia por ejecución, por lo que no deben mezclarse librerías incompatibles con ella. La referencia y los umbrales se cambian editando el script (no hay argumentos de línea de comandos).
- El script debe ejecutarse en la carpeta que contiene los datos.
- El programa no comprueba que el número de líneas de los FASTQ sea múltiplo de cuatro ni que R1 y R2 contengan exactamente el mismo número de lecturas.
- Si una librería falla la validación, la ejecución se detiene y las librerías posteriores no se procesan (los resultados parciales quedan en la carpeta de salida).
- El porcentaje GC se calcula mediante división entera, por lo que los resultados no conservan decimales y el semáforo trabaja con valores enteros.
- Las bases `N` cuentan en el total de bases (denominador del GC y de la cobertura), pero no como G ni C.
- Los umbrales del semáforo son criterios exploratorios y no estándares universales para detectar contaminación.
- La identificación de tetrámeros utiliza exclusivamente presencia o ausencia, sin considerar su frecuencia de aparición.
- La saturación de los 256 tetrámeros reduce la capacidad de diferenciación entre librerías: con muchas lecturas todas las librerías tienden a 256 presentes y a una similitud de Jaccard de 100 %.
- El índice de Jaccard no permite identificar por sí solo el organismo de origen.
- La cobertura calculada es teórica y no considera alineamiento, lecturas no mapeadas ni posibles duplicados.
- El recorrido base por base en AWK es lento con archivos de varios GB; para pruebas conviene usar subconjuntos de lecturas.

## 11. Consulta de resultados

Después de ejecutar el programa, se pueden visualizar los resultados mediante los siguientes comandos:

```bash
ls resultados_dies_irae

cat resultados_dies_irae/gc_muestras.tsv
cat resultados_dies_irae/semaforo_gc.tsv
cat resultados_dies_irae/perfil_kmers.tsv
cat resultados_dies_irae/kmers_ausentes.tsv
cat resultados_dies_irae/matriz_jaccard.tsv
cat resultados_dies_irae/cobertura.tsv
```

Ejemplo de salida con tres librerías (A, B y C) de datos de prueba sintéticos, solo ilustrativos. En pantalla:

```text
A: AMARILLO
B: VERDE
C: ROJO
Analisis terminado. Librerias procesadas: 3. Resultados en resultados_dies_irae/
```

`semaforo_gc.tsv`:

```text
Muestra   Diferencia_pp   Semaforo   Interpretacion
A         3               AMARILLO   Revisar sesgo o posible mezcla
B         1               VERDE      GC cercano a referencia
C         23              ROJO       Desviacion alta; investigar posible contaminacion
```

`perfil_kmers.tsv`:

```text
Muestra   Kmers_presentes   Kmers_ausentes
A         199               57
B         204               52
C         178               78
```

`matriz_jaccard.tsv`:

```text
Muestra   A       B       C
A         100.0   68.6    59.1
B         68.6    100.0   59.8
C         59.1    59.8    100.0
```

`cobertura.tsv`:

```text
Muestra   Bases   Longitud_referencia   Cobertura_X
A         400     2000                  0.2
B         400     2000                  0.2
C         400     2000                  0.2
```

## 12. Información del proyecto

| Característica | Descripción |
|---|---|
| Nombre | DIES IRAE |
| Lenguaje | Bash |
| Entorno | GNU/Linux |
| Formato de entrada | FASTQ paired-end (`.fq`) |
| Referencia | FASTA (`.fa`) |
| Procesamiento | Automatizado y multi-librería |
| Análisis principales | GC con semáforo, tetrámeros con Jaccard y cobertura teórica |
| Método de comparación | Índice de Jaccard |
| Formato de salida | TSV |
| Curso | 1ABL0053 Principios de Programación Bioinformática, UPC, 2026-2 |
| Autores | Alache Chuquillanqui, Diego André · Bonifacio Cabrera, Mireya Isabel |
| Docentes | Dr. Frank Guzman · MSc. Manuel Ramirez |

---
