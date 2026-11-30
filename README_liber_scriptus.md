# Liber Scriptus

**Diagnóstico de un archivo FASTQ de Nanopore (una sola muestra) con Bash**

Script 1 del Trabajo Final · 1ABL0053 Principios de Programación Bioinformática · UPC · 2026-2

Liber Scriptus evalúa un archivo FASTQ **antes de limpiarlo**: primero valida que el formato sea correcto y luego ejecuta tres análisis (calidad y largo, homopolímeros y filtros simulados). El archivo original **nunca se modifica**.

---

## 1. Requisitos

- Bash (probado en Google Cloud Shell / Linux).
- Solo comandos estándar: `awk`, `grep`, `sort`, `uniq`, `wc`, `head`, `tail`, `cut`, `gzip`, `tee`, `date`, `mkdir`, `rm`, `which`.
- Sin instalación de paquetes ni conda. El script comprueba al inicio que todos estos comandos existan y avisa cuál falta.
- Un archivo FASTQ (`.fastq` o `.fastq.gz`), preferiblemente de Nanopore.

## 2. Instalación

```bash
chmod +x liber_scriptus.sh
```

No necesita rutas fijas: se puede ejecutar desde cualquier carpeta indicando la ruta del archivo.

## 3. Uso

```bash
./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]
```

| Argumento | Descripción | Obligatorio | Valor por defecto |
|---|---|---|---|
| `archivo.fastq` | FASTQ a analizar (`.fastq` o `.fastq.gz`) | Sí | n/a |
| `carpeta_salida` | Carpeta donde se guardan los resultados | No | `resultados_AAAAMMDD_HHMM` |
| `N` | Analizar solo las primeras N lecturas (`0` = todas) | No | `0` |

Para ver la ayuda: `./liber_scriptus.sh`, `./liber_scriptus.sh -h` o `./liber_scriptus.sh help`.

### Ejemplos

```bash
# Analizar todas las lecturas, carpeta de salida automática
./liber_scriptus.sh muestra.fastq

# Analizar todas las lecturas y elegir la carpeta
./liber_scriptus.sh muestra.fastq resultados_muestra1

# Analizar solo las primeras 500 lecturas (útil para pruebas rápidas)
./liber_scriptus.sh muestra.fastq resultados_muestra1 500

# Archivo comprimido, sin descomprimir antes
./liber_scriptus.sh muestra.fastq.gz resultados_gz 1000
```

> Para indicar N sin elegir carpeta no se puede saltar el segundo argumento: hay que escribir la carpeta primero.

---

## 4. Qué hace el script

El script está organizado en 6 bloques:

| Bloque | Función |
|---|---|
| 0 | Recibe y valida los datos del usuario (ayuda, valores por defecto, N numérico, comandos disponibles) |
| 1 | Valida el archivo FASTQ y prepara la muestra de trabajo (primeras N lecturas) |
| 2 | **Análisis 1:** perfil de calidad y largo |
| 3 | **Análisis 2:** Homopolymer Hunter (homopolímeros) |
| 4 | **Análisis 3:** Quality Threshold Simulator (filtros simulados) |
| 5 | Guarda el informe y el log, y limpia los archivos temporales |

### Validación del formato (Bloque 1)

Antes de analizar, se comprueba que el archivo existe, se puede leer y cumple las 4 reglas del formato FASTQ:

1. El número de líneas es múltiplo de 4.
2. La línea 1 de cada lectura empieza con `@`.
3. La línea 3 de cada lectura empieza con `+`.
4. La secuencia (línea 2) y la calidad (línea 4) tienen el mismo largo.

Si alguna regla falla, el script muestra la línea del error, lo registra en el log y termina con `exit 1`.

### Análisis 1: Perfil de calidad y largo

Calcula, sobre las lecturas analizadas:

- Número de lecturas y bases totales.
- Largo mínimo, medio y máximo.
- **N50:** el largo desde el cual, sumando las lecturas de mayor a menor, se alcanza la mitad de las bases totales.
- **Calidad media (Q)** y **% de lecturas con Q ≥ 10**.

**Cómo se calcula Q.** Cada símbolo de la línea de calidad se convierte a Q = código ASCII − 33 (codificación Phred+33). Para obtener la calidad de una lectura **no se promedian los Q directamente**: se convierte cada Q a probabilidad de error (P = 10^(−Q/10)), se promedian esas probabilidades y el resultado se vuelve a convertir a Q (Q = −10·log₁₀(P)). Esto se hace porque Q es una escala logarítmica y una base de mala calidad pesa mucho más que lo que mostraría un promedio simple.

La **calidad media global** es el promedio aritmético de los Q de cada lectura (sin ponderar por largo). El **% con Q ≥ 10** es la fracción de lecturas cuyo Q es 10 o más.

### Análisis 2: Homopolymer Hunter

Los homopolímeros (repeticiones de la misma base) son una fuente típica de error en Nanopore. El script:

- Extrae las repeticiones de **5 o más bases iguales** (`AAAAA`, `CCCCC`, `GGGGG`, `TTTTT`) con una expresión regular.
- Las clasifica por **largo** (5, 6, 7 y 8 o más) y por **base** (A, C, G, T).
- Muestra la cantidad y la densidad **por kilobase** secuenciada, para poder comparar muestras de distinto tamaño.

Si no hay homopolímeros, los conteos salen en 0 y el script continúa sin errores.

### Análisis 3: Quality Threshold Simulator

Simula tres filtros y calcula qué porcentaje de lecturas y de bases se conservaría con cada uno. Una lectura se conserva solo si cumple **a la vez** el Q mínimo y el largo mínimo.

| Filtro | Q mínimo | Largo mínimo |
|---|---|---|
| Suave | 7 | 200 |
| Moderado | 10 | 500 |
| Estricto | 12 | 1000 |

Q7 es el umbral de "pass" habitual en el basecalling de Nanopore. El script **no elige** un filtro: los umbrales dependen del experimento. Para cambiarlos, editar los arreglos `q_min` y `l_min` del Bloque 4.

---

## 5. Resultados generados

Dentro de la carpeta de salida:

```
carpeta_salida/
├── informe_liber_scriptus.txt   # informe completo (el mismo que se ve en pantalla)
└── log.txt                      # registro de la ejecución
```

**`informe_liber_scriptus.txt`:** fecha, archivo, lecturas analizadas y los tres análisis, con tablas y barras.

**`log.txt`:** fecha, archivo, N pedido, resultado de la validación (`OK` o `FALLO`) y un detalle (en caso de fallo, el mensaje exacto del error).

### Ejemplo de salida

*(datos de prueba sintéticos, solo ilustrativos)*

```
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

---

## 6. Control de errores

| Situación | Mensaje | Código de salida |
|---|---|---|
| Sin argumentos, `-h`, `--help` o `help` | Muestra la ayuda | `0` |
| N no es un entero (`abc`, `-3`, `008`) | `ERROR: N debe ser un numero entero...` | `1` |
| Falta un comando requerido | `ERROR: falta el comando '...'` | `1` |
| El archivo no existe o no se puede leer | `ERROR: No se encuentra o no se puede leer el archivo` | `1` (queda en el log) |
| Archivo vacío o líneas no múltiplo de 4 | `ERROR: el archivo esta vacio o sus lineas no son multiplo de 4` | `1` (queda en el log) |
| La línea 1 no empieza con `@` | `ERROR en linea X: El nombre no empieza con @` | `1` (queda en el log) |
| La línea 3 no empieza con `+` | `ERROR en linea X: El separador no empieza con +` | `1` (queda en el log) |
| Secuencia y calidad de distinto largo | `ERROR en linea X: Secuencia y calidad de distinto largo` | `1` (queda en el log) |
| No se puede crear la carpeta de salida | `ERROR: no se pudo crear la carpeta de salida` | `1` |

Los archivos temporales se crean en `/tmp` con el número del proceso (`$$`) para no chocar entre ejecuciones y se eliminan al terminar.

## 7. Limitaciones

- **No es un reemplazo de herramientas especializadas** (NanoPlot, FastQC, NanoFilt): es un diagnóstico educativo con comandos básicos de Bash.
- **Pensado para Nanopore:** los umbrales de los filtros (Q7, largos de 200 a 1000 pb) y el análisis de homopolímeros se eligieron para lecturas largas. Con Illumina los resultados no serían representativos.
- **La calidad media global no está ponderada por largo:** una lectura corta pesa igual que una larga.
- **Solo reconoce homopolímeros de 5 o más bases** y no distingue mayúsculas de minúsculas ni bases `N`.
- **La validación lee el archivo completo** aunque se pida un N pequeño. Es más seguro, pero lento en archivos de varios GB.
- **Los análisis dependen unos de otros:** el análisis 2 usa las bases totales y el 3 usa la tabla por lectura del análisis 1, por lo que no se pueden ejecutar por separado.
- **Sin rutas fijas, pero probado solo en Linux / Cloud Shell.**
- Si el archivo no existe o es inválido, igualmente se crea la carpeta de salida (con solo el `log.txt` dentro) para dejar registro del fallo.

## 8. Autores

- Alache Chuquillanqui, Diego André
- Bonifacio Cabrera, Mireya Isabel

Docentes: Dr. Frank Guzman / MSc. Manuel Ramirez
UPC, Carrera de Biología. Lima, Perú, 2026.

## 9. Referencias

Completar en formato Vancouver con las fuentes de la presentación (formato FASTQ y codificación Phred).
