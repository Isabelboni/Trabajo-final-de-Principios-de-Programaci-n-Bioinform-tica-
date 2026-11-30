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

- Sistema operativo GNU/Linux (probado en Google Cloud Shell).
- Intérprete Bash.
- Un archivo FASTQ de una sola muestra, preferiblemente de Nanopore, en formato `.fastq` o `.fastq.gz`. No es necesario descomprimirlo.
- No requiere instalar paquetes ni conda.

### 3.2. Comandos utilizados

El script utiliza los siguientes comandos y herramientas:

| Comando | Función dentro del script |
|---|---|
| `gzip -dcf` | Lee el FASTQ, descomprimiéndolo si es `.gz` y dejándolo igual si es texto plano. |
| `awk` | Valida el formato, convierte la calidad a Q, calcula estadísticas, clasifica homopolímeros y simula los filtros. |
| `grep` | Valida que N sea numérico y extrae los homopolímeros con `-oE`. |
| `sort` | Ordena los largos (para mínimo, máximo y N50) y agrupa los homopolímeros. |
| `uniq` | Cuenta los homopolímeros por base y por largo (`-c`). |
| `cut` | Extrae el campo del largo de la tabla por lectura. |
| `head` | Selecciona las primeras N lecturas y obtiene el valor mínimo. |
| `tail` | Obtiene el valor máximo. |
| `wc` | Cuenta líneas (lecturas) y homopolímeros. |
| `tee` | Muestra el informe en pantalla y lo guarda a la vez. |
| `date` | Genera el nombre de la carpeta por defecto y las fechas del informe y del log. |
| `mkdir` | Crea la carpeta de resultados. |
| `rm` | Elimina los archivos temporales. |
| `which` | Comprueba que existan los comandos requeridos. |
| `printf` y `echo` | Generan las tablas y los mensajes informativos. |

También se utilizan variables, arrays, bucles `for`, condicionales `if`, funciones de Bash, operaciones aritméticas, sustitución de comandos, tuberías y redirecciones.

En AWK se emplean las funciones `substr()` y `length()` para recorrer las secuencias y las calidades, y `sprintf()` y `log()` para el cálculo de Q.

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

## 5. Configuración del script

El script no usa variables de configuración fijas: los datos se reciben como argumentos.

```bash
./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]
```

| Argumento | Función | Obligatorio | Valor por defecto |
|---|---|---|---|
| `archivo.fastq` | FASTQ a analizar (`.fastq` o `.fastq.gz`). | Sí | n/a |
| `carpeta_salida` | Directorio donde se almacenarán los resultados. | No | `resultados_AAAAMMDD_HHMM` |
| `N` | Número de lecturas a analizar (primeras N). `0` = todas. | No | `0` |

Los únicos parámetros que se modifican dentro del script son los tres perfiles de filtrado del Bloque 4:

```bash
nombres=(suave moderado estricto)
q_min=(7 10 12)
l_min=(200 500 1000)
```

| Variable | Función |
|---|---|
| `nombres` | Nombre de cada perfil de filtrado. |
| `q_min` | Calidad media mínima (Q) que debe tener una lectura para conservarse. |
| `l_min` | Largo mínimo (en pb) que debe tener una lectura para conservarse. |

Los tres arreglos son paralelos: la posición 1 de cada uno define el filtro suave, la 2 el moderado y la 3 el estricto. Para cambiar un umbral, se edita el valor correspondiente antes de ejecutar el script.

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

Para indicar N sin elegir carpeta no se puede omitir el segundo argumento: la carpeta debe escribirse primero.

## 7. Metodología de análisis

### 7.1. Validación de datos y control de errores

El script comprueba los datos antes de analizar. Primero, en el Bloque 0:

- Que se haya indicado un archivo (si no, muestra la ayuda y termina con `exit 0`).
- Que N sea un entero sin ceros a la izquierda, mediante `grep -E`.
- Que existan todos los comandos requeridos, mediante `which`.

Después, en el Bloque 1, verifica que el archivo exista y se pueda leer, y que cumpla las 4 reglas del formato FASTQ:

1. El número de líneas es múltiplo de 4.
2. La línea 1 de cada lectura empieza con `@`.
3. La línea 3 de cada lectura empieza con `+`.
4. La secuencia (línea 2) y la calidad (línea 4) tienen el mismo largo.

Cuando alguna condición falla, el programa muestra un mensaje de error, lo registra en el log (en los fallos de archivo) y finaliza la ejecución mediante `exit 1`.

| Situación | Mensaje | Código de salida |
|---|---|---|
| Sin argumentos, `-h`, `--help` o `help` | Muestra la ayuda | `0` |
| N no es un entero (`abc`, `-3`, `008`) | `ERROR: N debe ser un numero entero...` | `1` |
| Falta un comando requerido | `ERROR: falta el comando '...'` | `1` |
| No se puede crear la carpeta de salida | `ERROR: no se pudo crear la carpeta de salida` | `1` |
| El archivo no existe o no se puede leer | `ERROR: No se encuentra o no se puede leer el archivo` | `1` (queda en el log) |
| Archivo vacío o líneas no múltiplo de 4 | `ERROR: el archivo esta vacio o sus lineas no son multiplo de 4` | `1` (queda en el log) |
| La línea 1 no empieza con `@` | `ERROR en linea X: El nombre no empieza con @` | `1` (queda en el log) |
| La línea 3 no empieza con `+` | `ERROR en linea X: El separador no empieza con +` | `1` (queda en el log) |
| Secuencia y calidad de distinto largo | `ERROR en linea X: Secuencia y calidad de distinto largo` | `1` (queda en el log) |

### 7.2. Preparación de la muestra de trabajo

La lectura del archivo se realiza con `gzip -dcf`, que descomprime si el archivo es `.gz` y lo deja pasar igual si es texto plano.

Si `N = 0`, se analizan todas las lecturas. Si `N > 0`, `head -n` selecciona las primeras N lecturas. Como cada lectura ocupa 4 líneas, el número de líneas que se toma es N × 4.

La muestra de trabajo y las tablas intermedias se guardan en archivos temporales en `/tmp`, cuyo nombre incluye el número del proceso (`$$`) para no chocar entre ejecuciones. Estos archivos se eliminan al terminar.

### 7.3. Análisis 1: Perfil de calidad y largo

Se recorren las lecturas de 4 en 4 y se genera una tabla con una fila por lectura (largo y calidad). A partir de ella se calcula:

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
(A{5,}|C{5,}|G{5,}|T{5,})
```

La opción `-o` imprime solo la coincidencia, una por línea. Luego se mide el largo de cada homopolímero, se clasifica en 5, 6, 7 u 8 o más, y se cuentan por base y por largo mediante `sort | uniq -c`.

Finalmente, los conteos se expresan **por kilobase** secuenciada:

```text
homopolímeros por kb = total de homopolímeros / (bases totales / 1000)
```

Esto permite comparar muestras de distinto tamaño. Si no se encuentran homopolímeros, los conteos salen en 0 y el script continúa sin errores.

### 7.5. Análisis 3: Quality Threshold Simulator

Se definen tres perfiles de filtrado:

| Filtro | Q mínimo | Largo mínimo |
|---|---|---|
| Suave | 7 | 200 |
| Moderado | 10 | 500 |
| Estricto | 12 | 1000 |

Para cada perfil, el script evalúa cada lectura de la tabla del análisis 1. Una lectura se conserva solo si cumple **a la vez** el Q mínimo y el largo mínimo. Con ello se calcula el porcentaje de lecturas y el porcentaje de bases que se conservarían.

Q7 es el umbral de "pass" habitual en el basecalling de Nanopore. Este análisis no elimina ninguna lectura del archivo original: solo simula el resultado.

El script **no elige** un filtro: los umbrales dependen del objetivo del experimento.

### 7.6. Guardado de resultados

El informe se muestra en pantalla y se guarda a la vez mediante `tee`. Se registra además un archivo `log.txt` con los datos de la ejecución, y al finalizar se eliminan los archivos temporales y se muestra un mensaje con la ubicación de los resultados.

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
- Solo reconoce homopolímeros de 5 o más bases, y no distingue mayúsculas de minúsculas ni bases `N`.
- La validación lee el archivo completo aunque se pida un N pequeño. Es más segura, pero lenta en archivos de varios GB.
- Los análisis dependen unos de otros: el análisis 2 usa las bases totales y el 3 usa la tabla por lectura del análisis 1, por lo que no se pueden ejecutar por separado.
- Procesa un único archivo por ejecución. Para varias muestras se debe ejecutar una vez por archivo.
- Los umbrales de los filtros son criterios exploratorios y no estándares universales.
- Probado solo en Linux / Cloud Shell. No usa rutas fijas.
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
  Lecturas analizadas          200
  Bases totales                629769
  Largo minimo                 335
  Largo medio                  3148.8
  Largo maximo                 5987
  N50                          4231
  Calidad media (Q)            16.63
  Lecturas con Q>=10 (%)       100.0

=======================================================
 ANALISIS 2: Homopolimeros (>= 5 bases iguales seguidas)
=======================================================
  Homopolimeros encontrados    4158
  Por kilobase secuenciada     6.60

  Por largo del homopolimero
  Largo      Cantidad     Por kb
  5              1852       2.94  ██████████████████████████████
  6               897       1.42  ██████████████
  7               518       0.82  ████████
  8+              891       1.41  ██████████████

=======================================================
 ANALISIS 3: Filtros simulados (el archivo original no se modifica)
=======================================================
  Filtro      Q min  Largo min   Lecturas      Bases
  suave           7        200     100.0%     100.0%
  moderado       10        500      96.0%      99.5%
  estricto       12       1000      85.0%      96.9%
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
