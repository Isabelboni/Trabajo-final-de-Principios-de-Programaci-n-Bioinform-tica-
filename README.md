# Trabajo-final-de-Principios-de-Programacion-Bioinformatica
Trabajo final de Principios de Programación Bioinformática: desarrollo de dos scripts con tres análisis bioinformáticos cada uno para el procesamiento de archivos de secuencias en formato FASTQ.


















DIES IRAE
Auditoría comparativa de librerías FASTQ mediante contenido GC, perfiles de tetrámeros y cobertura teórica.
1. Descripción general
DIES IRAE es un script desarrollado en Bash para procesar varias librerías de secuenciación en formato FASTQ paired-end. El programa detecta automáticamente los pares de archivos R1/R2 presentes en el directorio de trabajo, extrae sus secuencias y genera indicadores comparativos utilizando una referencia FASTA común.

El análisis se organiza en tres componentes principales:
1. Huella GC y semáforo: calcula el porcentaje GC de cada librería, lo compara con el porcentaje GC de la referencia y clasifica la diferencia mediante un semáforo.
2. Firma de tetrámeros (k=4): detecta la presencia o ausencia de los 256 tetrámeros posibles y compara las librerías mediante el índice de Jaccard.
3. Cobertura teórica: divide el número total de bases procesadas entre la longitud de la referencia.
El propósito es facilitar una auditoría composicional preliminar y la comparación entre librerías. Los indicadores no constituyen por sí solos una confirmación de contaminación, identidad taxonómica ni cobertura real por alineamiento.
2. Requisitos
- Entorno GNU/Linux con Bash.
- Comandos disponibles: cat, sed, tr, grep, wc, cut, awk, mkdir, rm, echo y printf.
- Archivos FASTQ paired-end previamente descomprimidos.
- Una referencia genómica en formato FASTA, también descomprimida.
- Todas las librerías de una misma ejecución deben ser compatibles con la misma referencia.
El script utiliza arrays, bucles for, condicionales if, variables, sustitución de comandos, operaciones aritméticas, tuberías y redirecciones. En AWK emplea substr() para recorrer secuencias y extraer tetrámeros.
3. Organización de los archivos de entrada
El script se ejecuta desde el directorio que contiene la referencia y los FASTQ. Detecta automáticamente los archivos que cumplen el patrón *_1.fq y busca el archivo pareado con el mismo nombre base terminado en _2.fq.

Ejemplo de organización para un análisis de ADN mitocondrial humano:
proyecto_dies_irae/
├── dies_irae.sh
├── chrM.fa
├── M117-bl_1.fq
├── M117-bl_2.fq
├── M117-ch_1.fq
├── M117-ch_2.fq
├── M117C1-bl_1.fq
└── M117C1-bl_2.fq
Los nombres de las librerías pueden variar, pero deben conservar el sufijo _1.fq para R1 y _2.fq para R2.

Importante: no mezclar en una misma ejecución librerías de organismos distintos si se utiliza una única referencia. Por ejemplo, las librerías mitocondriales humanas deben analizarse con chrM.fa; las librerías de Escherichia coli deben analizarse en otra carpeta y con su referencia correspondiente.
4. Configuración
Al inicio del script se definen la referencia, el directorio de salida y los umbrales del semáforo:
REF="chrM.fa"
OUT="resultados_dies_irae"
UMBRAL_VERDE=2
UMBRAL_AMARILLO=5
- REF: nombre del archivo FASTA de referencia.
- OUT: directorio donde se almacenan los resultados.
- UMBRAL_VERDE: diferencia máxima, en puntos porcentuales, para la categoría verde.
- UMBRAL_AMARILLO: límite superior, en puntos porcentuales, para la categoría amarilla. Las diferencias mayores se clasifican en rojo.
Para utilizar otra referencia, se debe modificar REF antes de ejecutar el script. La referencia debe corresponder al conjunto de librerías que se analizará.
5. Ejecución
1. Colocar el script, la referencia FASTA y los archivos FASTQ descomprimidos en el directorio de trabajo.
2. Verificar que cada librería tenga sus archivos R1 y R2.
3. Ajustar la variable REF para señalar la referencia adecuada.
4. Ejecutar:
bash dies_irae.sh
El script crea automáticamente el directorio resultados_dies_irae/ y procesa las librerías encontradas.
6. Metodología de análisis
6.1. Detección y validación de librerías
El programa busca archivos cuyo nombre termine en _1.fq. A partir de cada archivo detectado obtiene el identificador de la librería y comprueba que exista su par _2.fq y que ambos archivos no estén vacíos. También comprueba que la referencia exista, no esté vacía y contenga una secuencia.
6.2. Extracción de secuencias
Los archivos R1 y R2 se concatenan con cat. Mediante sed -n '2~4p' se extraen las líneas de secuencia de los registros FASTQ (líneas 2, 6, 10, etc.). Después, tr convierte las bases minúsculas a, c, g y t a mayúsculas.
6.3. Huella GC y semáforo
Se contabilizan las bases G y C de las lecturas y se calcula:
\[
GC(\%) = \frac{G+C}{\text{bases totales}} \times 100
\]
El porcentaje GC de la librería se compara con el de la referencia. Se calcula la diferencia absoluta en puntos porcentuales (pp):
\[
\Delta GC = |GC_{\text{librería}}-GC_{\text{referencia}}|
\]
La clasificación implementada es:
Diferencia absoluta de GC	Estado	Interpretación del script
≤ 2 pp	VERDE	GC cercano a la referencia
> 2 y ≤ 5 pp	AMARILLO	Revisar sesgo o posible mezcla
> 5 pp	ROJO	Desviación alta; investigar posible contaminación


Los estados se muestran en la terminal con colores ANSI y se guardan como texto en semaforo_gc.tsv.

Interpretación: el semáforo es una alerta exploratoria. Una diferencia de GC no demuestra contaminación; puede estar relacionada con sesgos de secuenciación, preparación de librerías, composición de la muestra u otras causas.
6.4. Firma de tetrámeros
El programa recorre las secuencias y examina ventanas superpuestas de cuatro bases mediante substr(). A continuación, genera las 256 combinaciones posibles de A, C, G y T (4^4 = 256).

Cada tetrámero recibe un valor binario:
- 1: el tetrámero se detectó al menos una vez en la librería.
- 0: el tetrámero no se detectó.
El perfil binario se utiliza para contar tetrámeros presentes y ausentes y para calcular la similitud entre librerías.
6.5. Similitud de Jaccard
Para cada pareja de librerías se comparan las 256 posiciones de sus perfiles binarios. La similitud se calcula como:
\[
J(A,B)=\frac{|A\cap B|}{|A\cup B|}\times 100
\]
- Intersección: tetrámeros presentes en ambas librerías.
- Unión: tetrámeros presentes en al menos una de las dos librerías.
El resultado se expresa como porcentaje y se presenta en una matriz. Un valor alto indica que las librerías comparten una gran proporción de los tetrámeros detectados; no demuestra que procedan del mismo organismo.
6.6. Cobertura teórica
La cobertura se estima mediante:
\[
C_{\text{teórica}}=\frac{\text{bases totales de R1 y R2}}{\text{longitud de la referencia}}
\]
El resultado se expresa como múltiplo (X). Es una estimación basada en todas las bases de las lecturas; no considera si estas realmente se alinean con la referencia y, por tanto, no equivale a cobertura efectiva.
7. Archivos de salida
Los resultados se guardan en resultados_jurado/:
Archivo	Contenido
gc_muestras.tsv	Porcentaje GC de cada librería, porcentaje GC de referencia y diferencia absoluta en pp.
semaforo_gc.tsv	Diferencia GC, categoría del semáforo e interpretación asignada.
perfil_kmers.tsv	Número de tetrámeros presentes y ausentes por librería.
kmers_ausentes.tsv	Lista de tetrámeros no detectados en cada librería.
matriz_jaccard.tsv	Similitud porcentual de Jaccard entre todas las parejas de librerías.
cobertura.tsv	Bases procesadas, longitud de referencia y cobertura teórica estimada.


Los archivos se generan en formato TSV (valores separados por tabuladores), por lo que pueden abrirse con programas de hojas de cálculo o procesarse desde la terminal.
8. Controles y limitaciones
Controles implementados
- Comprueba que la referencia exista y no esté vacía.
- Comprueba que la referencia contenga una secuencia de longitud mayor que cero.
- Detecta los archivos R1 disponibles.
- Comprueba que cada R1 tenga un R2 correspondiente y que ambos archivos no estén vacíos.
- Comprueba que se hayan extraído bases antes de calcular el porcentaje GC.
- Detiene la ejecución con un mensaje si falla alguna de estas comprobaciones.
Limitaciones actuales
- Los FASTQ deben estar descomprimidos y conservar la nomenclatura _1.fq y _2.fq.
- Se utiliza una referencia común por ejecución; no se deben mezclar librerías incompatibles con ella.
- No se verifica que el número de líneas de cada FASTQ sea múltiplo de cuatro ni que R1 y R2 tengan igual número de lecturas.
- El porcentaje GC se calcula como valor entero, por lo que se pierden decimales.
- El semáforo no identifica ni cuantifica directamente contaminación; sus umbrales son criterios exploratorios configurables.
- La presencia/ausencia de tetrámeros puede saturarse cuando se analizan muchas lecturas. En ese caso, muchas librerías pueden presentar los 256 tetrámeros y obtener similitudes de Jaccard elevadas.
- El análisis de k-mers no considera su frecuencia ni permite identificar por sí solo la especie.
- La cobertura es teórica y no sustituye un análisis de alineamiento.
- El procesamiento presupone registros FASTQ con estructura estándar de cuatro líneas.
9. Comandos para consultar los resultados
ls resultados_dies_irae
cat resultados_dies_irae/gc_muestras.tsv
cat resultados_dies_irae/semaforo_gc.tsv
cat resultados_dies_irae/perfil_kmers.tsv
cat resultados_dies_irae/kmers_ausentes.tsv
cat resultados_dies_irae/matriz_jaccard.tsv
cat resultados_dies_irae/cobertura.tsv
10. Identificación del proyecto
Nombre del script: DIES IRAE
Lenguaje: Bash (GNU/Linux)
Formato de entrada: FASTQ paired-end (.fq) y referencia FASTA (.fa)
Tipo de procesamiento: comparativo, multi-librería
Resultados: tablas TSV y clasificación GC en consola
