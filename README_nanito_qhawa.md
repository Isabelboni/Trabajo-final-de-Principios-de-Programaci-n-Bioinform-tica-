# NANITOQHAWA
### Evaluación previa de lecturas FASTQ de Nanopore: calidad, largo, homopolímeros y filtros simulados

## 1. Descripción general

NANITOQHAWA es un script desarrollado en Bash para evaluar **una muestra** de secuenciación Nanopore en formato FASTQ antes de limpiarla con herramientas como NanoFilt o Filtlong.

El programa verifica que el archivo sea un FASTQ válido, describe la calidad y el largo de las lecturas, mide el tipo de error característico de la plataforma (los homopolímeros) y simula cuántas lecturas y bases se perderían al aplicar distintos filtros.

El script comprende tres análisis principales:

1. **Perfil de calidad y largo:** cuenta lecturas y bases, calcula el largo mínimo, medio y máximo, el N50, la calidad media y el porcentaje de lecturas con Q10 o más.
2. **Homopolymer Hunter:** busca repeticiones de una misma base (5 o más), las clasifica por largo (5, 6, 7 y 8 o más) y por base (A, C, G, T) y las expresa por kilobase secuenciada.
3. **Quality Threshold Advisor:** simula tres filtrados (suave, moderado y estricto) y muestra qué porcentaje de lecturas y de bases se conservaría con cada uno.

El propósito es decidir con datos qué parámetros usar al filtrar (calidad mínima y largo mínimo) y descartar archivos defectuosos antes de gastar tiempo en ellos. En Nanopore, exigir más calidad implica perder lecturas, y este script muestra cuántas.

## 2. Objetivo

Evaluar un archivo FASTQ de Nanopore antes de su limpieza: verificar su validez, describir su calidad y largo, estimar la presencia de homopolímeros y simular el costo, en lecturas y bases, de distintas estrategias de filtrado.

## 3. Requisitos

### 3.1. Entorno de ejecución

- Sistema operativo GNU/Linux (probado en Cloud Shell).
- Intérprete Bash.
- Un archivo FASTQ de Nanopore, descomprimido (`.fastq`) o comprimido (`.fastq.gz`).
- Formato FASTQ de **4 líneas por lectura** (no se admiten secuencias partidas en varias líneas).

No requiere instalar programas adicionales: solo usa comandos que ya vienen con el sistema.

### 3.2. Comandos utilizados

Al inicio, el script comprueba con `which` que los comandos principales existan. Si falta alguno, muestra cuál y termina.

| Comando | Función dentro del script |
|---|---|
| `zcat -f` | Lee el archivo, esté comprimido o no. |
| `awk` | Valida el formato, convierte símbolos de calidad a Q, calcula estadísticas, clasifica homopolímeros y simula filtros. |
| `grep` | Comprueba que N sea un número y extrae los homopolímeros (`grep -oE`). |
| `sort`, `uniq` | Ordenan para el N50 y cuentan homopolímeros (`sort \| uniq -c`). |
| `wc` | Cuenta líneas y lecturas. |
| `head`, `tail` | Seleccionan las primeras N lecturas y el largo mínimo y máximo. |
| `cut` | Extrae columnas de la tabla por lectura. |
| `tee` | Muestra el informe en pantalla y lo guarda a la vez. |
| `date` | Genera el nombre de la carpeta de salida y las fechas del informe y del log. |
| `which` | Comprueba que los comandos existan. |
| `mkdir` | Crea la carpeta de salida. |
| `rm` | Elimina los archivos temporales. |
| `printf`, `echo` | Dan formato a las tablas y muestran mensajes. |

También se utilizan variables, arrays, bucles `for`, condicionales `if`, operaciones aritméticas, funciones, sustitución de comandos, tuberías y redirecciones.

## 4. Uso

```bash
bash nanito_qhawa.sh archivo.fastq [carpeta_salida] [N]
```

o bien, tras dar permiso de ejecución (`chmod u+x nanito_qhawa.sh`):

```bash
./nanito_qhawa.sh archivo.fastq [carpeta_salida] [N]
```

| Argumento | Obligatorio | Descripción |
|---|---|---|
| `$1` archivo | Sí | Archivo `.fastq` o `.fastq.gz` a analizar. |
| `$2` carpeta de salida | No | Carpeta donde se guardan los resultados. Por defecto: `resultados_AAAAMMDD_HHMM`. |
| `$3` N | No | Número de lecturas a analizar (las primeras N). Por defecto: `0`, que significa todas. |

Ejemplos:

```bash
./nanito_qhawa.sh muestra.fastq                        # todo, carpeta con fecha
./nanito_qhawa.sh muestra.fastq.gz                     # archivo comprimido
./nanito_qhawa.sh muestra.fastq resultados 500         # solo las primeras 500 lecturas
./nanito_qhawa.sh help                                 # muestra la ayuda
```

Si se ejecuta sin argumentos o con `help`, el script muestra la ayuda y termina sin error (`exit 0`).

## 5. Estructura del proyecto

```text
proyecto_nanito_qhawa/
├── nanito_qhawa.sh
├── README.md
├── muestra.fastq                  # archivo de entrada (o .fastq.gz)
└── resultados_AAAAMMDD_HHMM/      # se crea al ejecutar
    ├── informe_qhawa.txt
    └── log.txt
```

## 6. Metodología de análisis

El script se organiza en bloques, de modo que cada uno depende del anterior.

### 6.1. Datos de entrada y comprobaciones previas

- Guarda `$1`, `$2` y `$3` en variables con nombre.
- Asigna valores por defecto: carpeta con fecha y hora, y N = 0.
- Comprueba que N sea un número entero con `grep -Eq '^[0-9]+$'`.
- Comprueba con `which` que existan todos los comandos necesarios.

Cuando alguna condición falla, el script muestra un mensaje claro y finaliza con `exit 1`.

### 6.2. Validación del formato FASTQ

Primero se comprueba que el archivo exista y se pueda leer (`-f` y `-r`). Luego, `awk` lee el archivo de 4 en 4 líneas y revisa cuatro reglas:

1. El número total de líneas es múltiplo de 4 y el archivo no está vacío.
2. La línea 1 de cada lectura empieza con `@`.
3. La línea 3 de cada lectura empieza con `+`.
4. La secuencia (línea 2) y la calidad (línea 4) tienen el mismo largo.

Si alguna regla falla, el script indica **el número de línea** donde ocurrió el primer error, avisa que el archivo no es un FASTQ válido y se detiene. Si todo está bien, continúa.

### 6.3. Muestra de trabajo

Si N = 0 se analiza todo el archivo. Si N > 0 se toman solo las primeras N lecturas (`head -n N×4`). Los archivos temporales se guardan en `/tmp` con el número del proceso (`$$`) en su nombre para no chocar con otras ejecuciones, y se borran al final.

### 6.4. Análisis 1: perfil de calidad y largo

`awk` recorre las lecturas y convierte cada símbolo de calidad a un valor Q:

$$
Q = \text{código ASCII} - 33
$$

Para obtener la calidad de una lectura **no se promedian los Q directamente**, sino sus probabilidades de error:

$$
P_{error} = 10^{-Q/10} \qquad Q_{lectura} = -10 \cdot \log_{10}\left(\frac{\sum P_{error}}{\text{largo}}\right)
$$

Esto es más correcto porque la escala Q es logarítmica: un Q bajo pesa mucho más que uno alto.

A partir de la tabla de una fila por lectura (largo y Q) se calculan:

- **Lecturas y bases totales.**
- **Largo mínimo, medio y máximo.**
- **N50:** el largo desde el cual, sumando las lecturas de mayor a menor, se alcanza la mitad de las bases totales.
- **Calidad media:** promedio de la calidad de las lecturas.
- **% de lecturas con Q ≥ 10.**

### 6.5. Análisis 2: homopolímeros

Los homopolímeros son repeticiones de una misma base, y son una fuente típica de error en Nanopore.

1. Se extraen las secuencias (línea 2 de cada lectura).
2. `grep -oE '(A{5,}|C{5,}|G{5,}|T{5,})'` deja una repetición de 5 o más bases por línea.
3. `awk` mide su largo y las clasifica en 5, 6, 7 y 8 o más.
4. `sort | uniq -c` las cuenta por base y por largo.
5. Se dividen entre las kilobases analizadas para obtener la cifra **por kb**.

Se muestran dos tablas (por largo y por base) con barras `█` de hasta 30 bloques, proporcionales al valor más alto de cada tabla.

### 6.6. Análisis 3: filtros simulados

Cada lectura se evalúa contra tres perfiles. Una lectura se conserva si cumple **ambas** condiciones (calidad y largo):

| Filtro | Calidad mínima (Q) | Largo mínimo (pb) |
|---|---|---|
| Suave | 7 | 200 |
| Moderado | 10 | 500 |
| Estricto | 12 | 1000 |

Para cada filtro se calcula el porcentaje de lecturas y de bases que se conservaría, y se muestra con barras de 20 bloques (20 bloques = 100 %). **El archivo original no se modifica**: es solo una simulación.

### 6.7. Guardado de la información

- Se crea la carpeta de salida y los archivos `informe_qhawa.txt` y `log.txt`.
- El informe se muestra en pantalla y se guarda a la vez con `tee`.
- El log registra fecha, archivo, N pedido, lecturas analizadas, resultado de la validación, ruta del informe y tiempo de ejecución (`$SECONDS`).
- Se eliminan los archivos temporales y se muestra un mensaje final con la ubicación de los resultados.

## 7. Archivos de salida

| Archivo | Descripción |
|---|---|
| `informe_qhawa.txt` | Informe completo: encabezado, tabla resumen, tablas de homopolímeros y tabla de filtros simulados. |
| `log.txt` | Registro de la ejecución: fecha, archivo, N, lecturas analizadas, validación, informe y tiempo. |

## 8. Ejemplo de ejecución

```text
<PEGAR AQUÍ LA SALIDA REAL DEL SCRIPT>
```

El informe tiene esta forma:

```text
=======================================================
 NANITOQHAWA - Informe de evaluacion FASTQ (Nanopore)
=======================================================
  Fecha:    <fecha y hora>
  Archivo:  <archivo>
  Lecturas: <todas o primeras N> (analizadas: <n>)
  Formato:  FASTQ valido

 ANALISIS 1: Perfil de calidad y largo
  Lecturas analizadas, Bases totales, Largo minimo/medio/maximo,
  N50, Calidad media (Q), Lecturas con Q>=10 (%)

 ANALISIS 2: Homopolimeros (>= 5 bases iguales seguidas)
  Homopolimeros encontrados, Por kilobase secuenciada
  Tabla por largo (5, 6, 7, 8+) y tabla por base (A, C, G, T), con barras

 ANALISIS 3: Filtros simulados
  Tabla suave / moderado / estricto con % de lecturas y bases conservadas
```

## 9. Interpretación de resultados

- **Largo medio y N50:** el N50 es mayor que el largo medio cuando unas pocas lecturas muy largas concentran muchas bases. Compararlos indica qué tan dispersa es la distribución.
- **Calidad media y % con Q ≥ 10:** resumen qué proporción del archivo tiene una calidad aceptable para análisis posteriores.
- **Homopolímeros por kb:** un valor alto indica que una parte importante del archivo es propensa al error típico de Nanopore. Los homopolímeros largos (8 o más) son los más problemáticos.
- **Filtros simulados:** muestran el costo de cada exigencia. Si el filtro estricto conserva muy pocas lecturas, conviene un umbral más suave. Los umbrales dependen del experimento: **el script no decide por ti**.

## 10. Limitaciones del programa

- Solo analiza **una muestra por ejecución**.
- Los tres perfiles de filtrado son fijos; no se pueden indicar valores propios de calidad y largo desde la línea de comandos.
- Solo reconoce FASTQ con 4 líneas por lectura.
- La validación se detiene en el **primer** error encontrado.
- Si se usa N, se analizan las **primeras N lecturas**, que no son necesariamente una muestra representativa de todo el archivo.
- No indica en qué parte de la lectura baja la calidad.
- Un homopolímero no es necesariamente un error: el script solo detecta dónde pueden ocurrir.
- La calidad se calcula por lectura y luego se promedia; no es una calidad por posición.
- Las lecturas se filtran por calidad media y largo, sin evaluar otras características (adaptadores, quimeras, etc.).
- Los umbrales de los filtros son criterios exploratorios, no estándares universales.

## 11. Información del proyecto

| Característica | Descripción |
|---|---|
| Nombre | NANITOQHAWA |
| Lenguaje | Bash |
| Entorno | GNU/Linux (Cloud Shell) |
| Formato de entrada | FASTQ de Nanopore (`.fastq` o `.fastq.gz`) |
| Análisis principales | Calidad y largo, homopolímeros y filtros simulados |
| Formato de salida | Informe de texto (`.txt`) y log |
| Autores | Alache Chuquillanqui Diego André, Bonifacio Cabrera Mireya Isabel |

---
