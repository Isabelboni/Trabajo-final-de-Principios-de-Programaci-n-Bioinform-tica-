# LIBER SCRIPTUS
### Diagnóstico de calidad, largo y homopolímeros de un archivo FASTQ de Nanopore mediante filtros simulados

## 1. Descripción general

LIBER SCRIPTUS es un script desarrollado en Bash para evaluar un único archivo FASTQ de secuenciación Nanopore antes de limpiarlo o filtrarlo.

El programa recibe un archivo FASTQ, comprueba que su formato sea válido y, solo si la validación es exitosa, ejecuta tres análisis sobre una misma muestra. El archivo original nunca se modifica.

El script comprende tres componentes principales:

1. **Perfil de calidad y largo:** cuenta lecturas y bases, calcula el largo mínimo, medio y máximo, el N50, la calidad media (Q) y el porcentaje de lecturas con Q ≥ 10.
2. **Homopolymer Hunter:** detecta las repeticiones de 5 o más bases iguales, las clasifica por largo y por base, y las expresa por kilobase secuenciada.
3. **Quality Threshold Simulator:** simula tres filtros (suave, moderado y estricto) por calidad y largo, y calcula qué porcentaje de lecturas y de bases se conservaría con cada uno.

El propósito es facilitar una revisión inicial de la calidad de una corrida Nanopore y ayudar a decidir con qué umbrales conviene filtrar, sin alterar los datos originales.

## 2. Objetivo

Evaluar la estructura y la calidad de un archivo FASTQ de una sola muestra, validando su formato, caracterizando la distribución de largos y calidades, cuantificando los homopolímeros y simulando el efecto de distintos filtros antes de aplicarlos.

## 3. Requisitos

### 3.1. Entorno de ejecución

- Sistema operativo GNU/Linux (se utilizan únicamente comandos disponibles en Google Cloud Shell).
- Intérprete Bash.
- Un archivo FASTQ de una sola muestra, preferiblemente de Nanopore, en formato `.fastq` o `.fastq.gz`. No es necesario descomprimirlo manualmente.
- Espacio libre en `/tmp` (si el archivo es `.gz`, se descomprime allí una copia temporal).
- Archivo con fin de línea de Linux (LF). Si viene de Windows (CRLF), convertirlo antes con `dos2unix`.
- No requiere instalar paquetes ni conda.

### 3.2. Comandos utilizados

| Comando | Función dentro del script |
|---|---|
| `awk` | Valida el formato, convierte la calidad a Q, calcula estadísticas, clasifica homopolímeros y simula los filtros. |
| `grep` | Valida que N sea numérico (`-Eq`) y extrae los homopolímeros (`-oE`). |
| `sort` | Ordena los largos (para mínimo, máximo y N50) y agrupa los homopolímeros. |
| `uniq` | Cuenta los homopolímeros por base y por largo (`-c`). |
| `head` | Selecciona las primeras N lecturas y se queda con el primer error de validación. |
| `wc` | Cuenta líneas (lecturas) y filas de la tabla por lectura. |
| `cp` y `gzip -d` | Descomprimen una copia temporal si el archivo es `.gz`. |
| `cat` | Muestra el informe final en pantalla y escribe el log. |
| `date` | Genera el nombre de la carpeta por defecto y las fechas del informe y del log. |
| `mkdir` | Crea la carpeta de resultados. |
| `rm` | Elimina los archivos temporales. |
| `printf` y `echo` | Generan las tablas y los mensajes informativos. |

También se utilizan variables, condicionales `if`, operaciones aritméticas, sustitución de comandos, tuberías, redirecciones y *here-documents*. Dentro de AWK se emplean arrays, bucles `for` y las funciones `substr()`, `length()`, `sprintf()` y `log()`.

## 4. Organización de los archivos de entrada

El programa recibe **un único archivo FASTQ** por ejecución. Cada lectura ocupa 4 líneas:

```text
@read_0001 canal=45 hora_inicio=2026-03-12T14:22:10Z    <- línea 1: @ + identificador y metadatos
GATTACAGGCTTAACGGTCATTGCAAGTCC                          <- línea 2: secuencia
+                                                       <- línea 3: separador
&,-/0.+>=1320#-,?0I1/-+*A.$+)(                          <- línea 4: calidad (un símbolo por base)
```

Ejemplo de organización:

```text
proyecto_liber_scriptus/
├── liber_scriptus.sh
├── muestra.fastq
└── muestra_comprimida.fastq.gz
```

El archivo puede estar en cualquier ruta, ya que el script no usa rutas fijas. Para analizar varias muestras, se ejecuta el script una vez por cada archivo.

**Importante:** el script está pensado para lecturas Nanopore (largas y de largo variable). Con lecturas cortas de Illumina el análisis funciona, pero los umbrales de filtrado y la lectura de los resultados no serían representativos.

## 5. Opciones del script

Los datos se reciben como argumentos posicionales:

```bash
./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]
```

| Argumento | Función | Obligatorio | Valor por defecto |
|---|---|---|---|
| `archivo.fastq` | FASTQ a analizar (`.fastq` o `.fastq.gz`). | Sí | n/a |
| `carpeta_salida` | Directorio donde se almacenarán los resultados. | No | `resultados_AAAAMMDD_HHMM` |
| `N` | Número de lecturas a analizar (primeras N). `0` = todas. Si N supera el total de lecturas, se analizan todas. | No | `0` |
| `-h`, `--help`, `help` | Muestra la ayuda y termina. | No | n/a |

Para indicar N sin elegir carpeta no se puede omitir el segundo argumento: la carpeta debe escribirse primero.

### Parámetros de filtrado (editables)

Los tres perfiles del análisis 3 se definen en el bloque `BEGIN` del `awk` correspondiente dentro del script:

```awk
nombre[1] = "suave";    qm[1] = 7;   lm[1] = 200
nombre[2] = "moderado"; qm[2] = 10;  lm[2] = 500
nombre[3] = "estricto"; qm[3] = 12;  lm[3] = 1000
```

| Variable | Función |
|---|---|
| `nombre` | Nombre de cada perfil de filtrado. |
| `qm` | Calidad media mínima (Q) que debe tener una lectura para conservarse. |
| `lm` | Largo mínimo (en pb) que debe tener una lectura para conservarse. |

Para cambiar un umbral, se edita el valor correspondiente antes de ejecutar el script.

## 6. Instrucciones de ejecución

1. Colocar el script y el archivo FASTQ en el mismo directorio (o indicar la ruta del archivo).
2. Dar permisos de ejecución al script:

```bash
chmod +x liber_scriptus.sh
```

3. Ejecutar el script con alguno de los siguientes comandos:

```bash
# Todas las lecturas, carpeta de salida automática
./liber_scriptus.sh muestra.fastq

# Todas las lecturas, carpeta elegida
./liber_scriptus.sh muestra.fastq resultados_muestra1

# Solo las primeras 500 lecturas (útil para pruebas rápidas)
./liber_scriptus.sh muestra.fastq resultados_muestra1 500

# Archivo comprimido, sin descomprimir antes
./liber_scriptus.sh muestra.fastq.gz resultados_gz 1000
```

4. Para ver la ayuda: `./liber_scriptus.sh`, `./liber_scriptus.sh -h` o `./liber_scriptus.sh help`.
5. El programa validará el archivo, ejecutará los tres análisis, mostrará el informe en pantalla y generará automáticamente la carpeta de salida.

## 7. Metodología de análisis

### 7.1. Validación de datos y control de errores

El script comprueba los datos antes de analizar. Primero:

- Que se haya indicado un archivo (si no, muestra la ayuda y termina con `exit 0`).
- Que N sea `0` o un entero sin ceros a la izquierda, mediante `grep -Eq`.
- Que la carpeta de salida pueda crearse.

Después verifica que el archivo exista y no esté vacío, y que cumpla las reglas del formato FASTQ mediante un único `awk`:

1. El número de líneas es múltiplo de 4.
2. La línea 1 de cada lectura empieza con `@`.
3. La línea 3 de cada lectura empieza con `+`.
4. La secuencia (línea 2) y la calidad (línea 4) tienen el mismo largo.
5. El archivo no tiene fin de línea de Windows (CRLF).

`head -n 1` conserva solo el primer error encontrado. La carpeta de salida se crea **antes** de validar para que el fallo quede registrado en `log.txt`.

| Situación | Mensaje | Código de salida |
|---|---|---|
| Sin argumentos, `-h`, `--help` o `help` | Muestra la ayuda | `0` |
| N no es un entero (`abc`, `-3`, `008`) | `ERROR: N debe ser un numero entero sin ceros a la izquierda...` | `1` |
| No se puede crear la carpeta de salida | (termina sin mensaje) | `1` |
| El archivo no existe o está vacío | `ERROR: No se encuentra el archivo o esta vacio: ...` | `1` (queda en el log) |
| No se puede descomprimir el `.gz` | `ERROR: No se pudo descomprimir el archivo .gz` | `1` (queda en el log) |
| Líneas no múltiplo de 4 | `ERROR: el numero de lineas (X) no es multiplo de 4` | `1` (queda en el log) |
| La línea 1 no empieza con `@` | `ERROR: linea X: el nombre no empieza con @` | `1` (queda en el log) |
| La línea 3 no empieza con `+` | `ERROR: linea X: el separador no empieza con +` | `1` (queda en el log) |
| Secuencia y calidad de distinto largo | `ERROR: linea X: secuencia y calidad de distinto largo` | `1` (queda en el log) |
| Archivo con CRLF | `ERROR: linea X: fin de linea de Windows (usar dos2unix)` | `1` (queda en el log) |
| Todas las lecturas tienen largo 0 | `ERROR: Todas las lecturas estan vacias (largo 0)` | `1` (queda en el log) |

### 7.2. Preparación de la muestra de trabajo

Si el archivo termina en `.gz`, se copia a `/tmp` y se descomprime esa copia con `gzip -d`; el original no se toca. Si es texto plano, se lee directamente.

Si `N = 0`, se analizan todas las lecturas. Si `N > 0`, `head -n` selecciona las primeras N lecturas. Como cada lectura ocupa 4 líneas, el número de líneas que se toma es N × 4.

Las tablas intermedias se guardan en archivos temporales en `/tmp`, cuyo nombre incluye el número del proceso (`$$`) para no chocar entre ejecuciones. Estos archivos se eliminan al terminar.

### 7.3. Análisis 1: Perfil de calidad y largo

Se recorren las lecturas de 4 en 4 y se genera una tabla con una fila por lectura (largo y calidad). Las lecturas de largo 0 se omiten y se informa cuántas fueron. A partir de la tabla se calcula:

- Número de lecturas y bases totales.
- Largo mínimo, medio y máximo.
- **N50:** el largo desde el cual, sumando las lecturas de mayor a menor, se alcanza la mitad de las bases totales.
- **Calidad media (Q)** y **porcentaje de lecturas con Q ≥ 10**.

**Cómo se calcula Q.** Cada símbolo de la línea de calidad se convierte a Q mediante la codificación Phred+33:

```text
Q = código ASCII del símbolo − 33
```

Para obtener la calidad de una lectura no se promedian los Q directamente. Cada Q se convierte a probabilidad de error, se promedian esas probabilidades y el resultado se vuelve a convertir a Q:

```text
P = 10^(−Q/10)
Q_lectura = −10 · log10( promedio de P en la lectura )
```

Esto se hace porque Q es una escala logarítmica: una base de mala calidad pesa mucho más que lo que mostraría un promedio simple de Q. Por ejemplo, una lectura con calidades Q30, Q20 y Q10 tiene un Q promedio simple de 20, pero su Q real (por probabilidades de error) es aproximadamente 14.

La calidad media global es el promedio aritmético de los Q de cada lectura, sin ponderar por largo. El porcentaje con Q ≥ 10 es la fracción de lecturas cuyo Q es 10 o más.

### 7.4. Análisis 2: Homopolymer Hunter

Los homopolímeros (repeticiones de la misma base) son una fuente típica de error en Nanopore.

Se extrae la secuencia de cada lectura (línea 2) y `grep -oE` busca las repeticiones de 5 o más bases iguales mediante la expresión regular:

```text
(A{5}A*|C{5}C*|G{5}G*|T{5}T*)
```

La opción `-o` imprime solo la coincidencia, una por línea. Luego `awk` identifica la base y mide el largo de cada homopolímero, lo clasifica en 5, 6, 7 u 8+, y se cuentan mediante `sort | uniq -c`.

Finalmente, los conteos se expresan **por kilobase** secuenciada:

```text
homopolímeros por kb = total de homopolímeros / (bases totales / 1000)
```

Esto permite comparar muestras de distinto tamaño. El informe muestra dos tablas con barras: una por largo del homopolímero y otra por base (A, C, G, T). Si no se encuentran homopolímeros, los conteos salen en 0 y el script continúa sin errores.

### 7.5. Análisis 3: Quality Threshold Simulator

Se definen tres perfiles de filtrado:

| Filtro | Q mínimo | Largo mínimo |
|---|---|---|
| Suave | 7 | 200 |
| Moderado | 10 | 500 |
| Estricto | 12 | 1000 |

Para cada perfil, el script evalúa cada lectura de la tabla del análisis 1. Una lectura se conserva solo si cumple **a la vez** el Q mínimo y el largo mínimo. Con ello se calcula el porcentaje de lecturas y el porcentaje de bases que se conservarían, y se dibuja una barra de 20 bloques (20 bloques = 100 %).

Q7 es el umbral de "pass" habitual en el basecalling de Nanopore. Este análisis no elimina ninguna lectura del archivo original: solo simula el resultado. El script **no elige** un filtro: los umbrales dependen del objetivo del experimento.

### 7.6. Guardado de resultados

El informe se construye en `informe_liber_scriptus.txt` y al final se muestra en pantalla con `cat`. Se registra además un archivo `log.txt` con los datos de la ejecución, y al finalizar se eliminan los archivos temporales y se muestra un mensaje con la ubicación de los resultados.

## 8. Archivos de salida

El programa genera dos archivos dentro de la carpeta de salida.

| Archivo | Descripción |
|---|---|
| `informe_liber_scriptus.txt` | Informe completo: fecha, archivo, lecturas analizadas y los tres análisis con tablas y barras. Es el mismo que se muestra en pantalla. |
| `log.txt` | Registro de la ejecución: fecha, archivo, N pedido, resultado de la validación (`OK` o `FALLO`) y un detalle (en caso de fallo, el mensaje exacto del error). |

Los archivos son de texto plano, por lo que pueden visualizarse con cualquier editor o desde la terminal.

## 9. Interpretación de resultados

Los resultados deben interpretarse de manera conjunta y considerando las características de la corrida.

- Una **calidad media** más alta indica lecturas con menor probabilidad de error. Valores cercanos a Q10 indican alrededor de un 10 % de error por base.
- Un **N50** alto respecto al largo medio indica que la mayoría de las bases está en lecturas largas.
- Una diferencia grande entre el largo medio y el N50 indica una distribución de largos muy variable, algo habitual en Nanopore.
- Una **densidad de homopolímeros** elevada por kilobase sugiere mayor riesgo de errores de tipo indel en esas regiones.
- Si una base predomina entre los homopolímeros (por ejemplo, la A), puede reflejar la composición de la muestra y no necesariamente un problema técnico.
- En la **tabla de filtros**, un perfil que conserva mucho porcentaje de lecturas pero poco de bases indica que se están descartando principalmente las lecturas largas. Un perfil estricto que conserva pocas lecturas puede ser demasiado exigente para esa corrida.

## 10. Limitaciones del programa

- No es un reemplazo de herramientas especializadas (NanoPlot, FastQC, NanoFilt): es un diagnóstico con comandos básicos de Bash.
- Está pensado para Nanopore: los umbrales de los filtros y el análisis de homopolímeros se eligieron para lecturas largas.
- La calidad media global no está ponderada por largo: una lectura corta pesa igual que una larga.
- Solo reconoce homopolímeros de 5 o más bases, en mayúsculas (A, C, G, T); no distingue minúsculas ni bases `N`.
- La validación lee el archivo completo aunque se pida un N pequeño. Es más segura, pero lenta en archivos de varios GB.
- Para archivos `.gz` se crea una copia descomprimida en `/tmp`, que requiere espacio libre equivalente al archivo descomprimido.
- Si la ejecución se interrumpe manualmente (Ctrl + C), pueden quedar archivos temporales en `/tmp`.
- Los análisis dependen unos de otros: el análisis 2 usa las bases totales y el 3 usa la tabla por lectura del análisis 1, por lo que no se pueden ejecutar por separado.
- Los parámetros se pasan por posición: para indicar N hay que escribir primero la carpeta de salida.
- Procesa un único archivo por ejecución. Para varias muestras se debe ejecutar una vez por archivo.
- Los umbrales de los filtros son criterios exploratorios y no estándares universales.
- Solo se informa el primer error de validación encontrado.
- Si el archivo no existe o es inválido, igualmente se crea la carpeta de salida (con solo el `log.txt` dentro) para dejar registro del fallo.

## 11. Consulta de resultados

Después de ejecutar el programa, se pueden visualizar los resultados mediante los siguientes comandos:

```bash
ls resultados_muestra1

cat resultados_muestra1/informe_liber_scriptus.txt
cat resultados_muestra1/log.txt
```

Ejemplo de salida (datos de prueba sintéticos, solo ilustrativos):

```text
=======================================================
 ANALISIS 1: Perfil de calidad y largo
=======================================================
  Lecturas analizadas (largo > 0): 100
  Lecturas vacias omitidas:        0
  Bases totales:                   311897
  Largo minimo / medio / maximo:   281 / 3119.0 / 5999
  N50:                             4112
  Calidad media (Q):               12.53
  Lecturas con Q>=10 (%):          100.0

=======================================================
 ANALISIS 2: Homopolimeros (>= 5 bases iguales seguidas)
=======================================================
  Homopolimeros encontrados: 1134
  Por kilobase secuenciada:  3.64

  Largo      Cantidad     Por kb
  5               691       2.22  ██████████████████████████████
  6               241       0.77  ██████████
  7                71       0.23  ███
  8+              131       0.42  █████

  Base       Cantidad     Por kb
  A               305       0.98  ██████████████████████████
  C               250       0.80  █████████████████████
  G               342       1.10  ██████████████████████████████
  T               237       0.76  ████████████████████

=======================================================
 ANALISIS 3: Filtros simulados (el archivo original no se modifica)
=======================================================
  Filtro      Q min  Largo min   Lecturas      Bases
  suave           7        200     100.0%     100.0%
             lecturas ████████████████████
             bases    ████████████████████
  moderado       10        500      94.0%      99.2%
             lecturas ██████████████████
             bases    ███████████████████
  estricto       12       1000      88.0%      97.6%
             lecturas █████████████████
             bases    ███████████████████
```

Ejemplo de `log.txt` tras una ejecución exitosa:

```text
Fecha: 2026-12-06 22:11:37
Archivo: nano.fastq
N pedido: 100 (0 = todas)
Validacion: OK
Detalle: Lecturas analizadas: 100. Informe: res1/informe_liber_scriptus.txt
```

## 12. Información del proyecto

| Característica | Descripción |
|---|---|
| Nombre | LIBER SCRIPTUS |
| Lenguaje | Bash |
| Entorno | GNU/Linux |
| Formato de entrada | FASTQ de una sola muestra (`.fastq` o `.fastq.gz`) |
| Tipo de datos | Lecturas largas de Nanopore |
| Procesamiento | Automatizado, mono-muestra |
| Análisis principales | Calidad y largo, homopolímeros y filtros simulados |
| Método de comparación | Simulación de tres perfiles de filtrado (Q y largo) |
| Formato de salida | Informe de texto (`.txt`) y log |
| Curso | 1ABL0053 Principios de Programación Bioinformática, UPC, 2026-2 |
| Autores | Alache Chuquillanqui, Diego André · Bonifacio Cabrera, Mireya Isabel |
| Docentes | Dr. Frank Guzman · MSc. Manuel Ramirez |

---
