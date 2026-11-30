#!/bin/bash
# =====================================================================
# Script  : liber_scriptus.sh
# Objetivo: Evaluar un FASTQ de Nanopore antes de limpiarlo:
#           validez, calidad y largo, homopolimeros y filtros simulados
# Uso     : ./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]
# Entrada : $1 archivo .fastq o .fastq.gz (obligatorio)
#           $2 carpeta de salida (opcional)
#           $3 numero de lecturas a analizar (opcional, 0 = todas)
# Salida  : Informe en pantalla, informe_liber_scriptus.txt y log.txt
# Requisitos: Solo comandos que ya vienen con Bash / Cloud Shell
#           (awk, grep, sort, uniq, wc, head, tail, cut, gzip, tee,
#            date, mkdir, rm, which)
# Autores : Alache Chuquillanqui Diego Andre
#           Bonifacio Cabrera Mireya Isabel
# =====================================================================

#======================================================================
#   BLOQUE 0. Datos que recibe el usuario
#======================================================================

# - - - - 0.1 Guardar $1, $2 y $3 en variables - - - - - - - - - - - -
# $1 = archivo FASTQ, $2 = carpeta de salida, $3 = N lecturas
archivo="$1"
salida="$2"
numero_lecturas="$3"

# - - - - 0.2 Ayuda - - - - - - - - - - - - - - - - - - - - - - - - - -
# Sin argumentos, o con help / -h / --help, muestra el uso y termina
# (exit 0 = termino sin error)
mostrar_ayuda() {
    echo "Liber Scriptus: Evalua un FASTQ de Nanopore antes de limpiarlo"
    echo ""
    echo "Uso: ./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]"
    echo "  archivo.fastq   archivo FASTQ (o .fastq.gz) a analizar => obligatorio"
    echo "  carpeta_salida  carpeta para los resultados            => opcional"
    echo "  N               analizar solo las primeras N lecturas  => opcional, 0 = todas"
    echo ""
    echo "Ejemplo: ./liber_scriptus.sh muestra.fastq resultados 500"
}

if [ "$archivo" = "" ] || [ "$archivo" = "--help" ]; then
    mostrar_ayuda
    exit 0
fi

# - - - - 0.3 Valores por defecto - - - - - - - - - - - - - - - - - - -
# Si no dieron carpeta, se crea un nombre con la fecha y la hora
if [ "$salida" = "" ]; then
    salida="resultados_$(date +"%Y%m%d_%H%M")"
fi

# Si no dieron N, se usa 0 (significa analizar todas las lecturas)
if [ "$numero_lecturas" = "" ]; then
    numero_lecturas=0
fi

# - - - - 0.4 Comprobar que N sea un numero entero - - - - - - - - - -
# Acepta 0 o un entero sin ceros a la izquierda (rechaza "-3", "abc", "008")
if ! echo "$numero_lecturas" | grep -Eq '^(0|[1-9][0-9]*)$'; then
    echo "ERROR: N debe ser un numero entero sin ceros a la izquierda (0 = todas). Recibido: $numero_lecturas"
    exit 1
fi

# - - - - - 0.5 Comprobar que existen los comandos que se usan - - - -
faltan=0
for comando in awk grep sort uniq wc head tail cut gzip tee date mkdir rm; do
    if ! which "$comando" > /dev/null 2>&1; then
        echo "ERROR: falta el comando '$comando'"
        faltan=1
    fi
done
if [ "$faltan" -eq 1 ]; then
    exit 1
fi

#======================================================================
#   BLOQUE 1. Validacion del formato FASTQ
#======================================================================

# - - - - - 1.0 Crear la carpeta de salida y definir el log - - - - - -
# Se crea aqui para poder registrar en el log tambien los fallos
if ! mkdir -p "$salida"; then
    echo "ERROR: No se pudo crear la carpeta de salida: $salida"
    exit 1
fi
informe="$salida/informe_liber_scriptus.txt"
log="$salida/log.txt"

# Escribe el log: $1 = resultado de la validacion, $2 = detalle
registrar_log() {
    {
        echo "Fecha: $(date +"%Y-%m-%d %H:%M:%S")"
        echo "Archivo: $archivo"
        echo "N pedido: $numero_lecturas (0 = todas)"
        echo "Validacion: $1"
        echo "Detalle: $2"
    } > "$log"
}

# - - - - - 1.1 El archivo existe y se puede leer - - - - - - - - - - -
if [ ! -f "$archivo" ] || [ ! -r "$archivo" ]; then
    echo "ERROR: No se encuentra o no se puede leer el archivo: $archivo"
    registrar_log "FALLO" "No se encuentra o no se puede leer el archivo"
    exit 1
fi

# - - - - - - - - 1.2 Reglas de formato FASTQ - - - - - - - - - - - - -
# Regla 1: El numero de lineas es multiplo de 4 (se revisa en END)
# Regla 2: La linea 1 de cada lectura empieza con @
# Regla 3: La linea 3 de cada lectura empieza con +
# Regla 4: Secuencia (linea 2) y calidad (linea 4) tienen el mismo largo
# gzip -dcf descomprime si es .gz y deja pasar igual si es texto plano
validar_fastq() {
    gzip -dcf "$1" | awk '
    NR%4==1 && substr($0,1,1)!="@" {print "ERROR en linea " NR ": El nombre no empieza con @"; fallo=1; exit 1}
    NR%4==2 {largo=length($0)}
    NR%4==3 && substr($0,1,1)!="+" {print "ERROR en linea " NR ": El separador no empieza con +"; fallo=1; exit 1}
    NR%4==0 && length($0)!=largo {print "ERROR en linea " NR ": Secuencia y calidad de distinto largo"; fallo=1; exit 1}
    END {
        if (fallo) exit 1
        if (NR==0 || NR%4!=0) {print "ERROR: el archivo esta vacio o sus lineas no son multiplo de 4"; exit 1}
    }'
}

# - - - - - 1.3 Decision: Si falla, avisar, registrar y salir - - - - -
echo ""
echo "Validando el formato FASTQ de: $archivo"
echo ""
resultado_validacion=$(validar_fastq "$archivo")
estado_validacion=$?
if [ "$estado_validacion" -ne 0 ]; then
    echo "$resultado_validacion"
    echo "El archivo NO es un FASTQ valido. Se detiene el analisis."
    registrar_log "FALLO" "$resultado_validacion"
    exit 1
fi
echo "Formato FASTQ valido."

# - - - - 1.4 Preparar la muestra de trabajo (primeras N lecturas) - - -
# Los archivos temporales llevan el numero del proceso ($$) para no chocar
tmp="/tmp/liber_scriptus_$$"
trabajo="$tmp.fastq"     # lecturas que se van a analizar
tabla="$tmp.tsv"         # tabla con una fila por lectura (largo y calidad)

if [ "$numero_lecturas" -eq 0 ]; then
    gzip -dcf "$archivo" > "$trabajo"
else
    # cada lectura = 4 lineas, por eso se multiplica N por 4
    gzip -dcf "$archivo" | head -n $(( numero_lecturas * 4 )) > "$trabajo"
fi
lecturas_analizadas=$(( $(wc -l < "$trabajo") / 4 ))

#======================================================================
#   BLOQUE 2. Analisis 1: Perfil de calidad y largo
#======================================================================
titulo() {
    echo ""
    echo "======================================================="
    echo " $1"
    echo "======================================================="
}

analisis_1() {
    titulo "ANALISIS 1: Perfil de calidad y largo"

    # - - - - 2.1 Recorrer las lecturas de 4 en 4 (tabla por lectura) - -
    # Cada simbolo de calidad es un Q = codigo ASCII - 33. Para promediar
    # se usan probabilidades de error (10^(-Q/10)), no los Q directos.
    awk '
    BEGIN { for (i = 33; i < 127; i++) perr[sprintf("%c", i)] = 10^(-(i - 33) / 10) }
    NR%4==2 { largo = length($0) }
    NR%4==0 {
        suma = 0
        for (j = 1; j <= largo; j++) suma += perr[substr($0, j, 1)]
        if (suma == 0) suma = 1e-10
        q = -10 * log(suma / largo) / log(10)
        printf "%d\t%.4f\n", largo, q
    }' "$trabajo" > "$tabla"

    # - - - - 2.2 Lecturas, bases y largos (minimo, medio, maximo) - - -
    n_lecturas=$(wc -l < "$tabla")
    bases_totales=$(awk '{s += $1} END {printf "%.0f", s}' "$tabla")
    largo_min=$(cut -f1 "$tabla" | sort -n | head -n 1)
    largo_max=$(cut -f1 "$tabla" | sort -n | tail -n 1)
    largo_medio=$(awk '{s += $1} END {printf "%.1f", s / NR}' "$tabla")

    # - - - - 2.3 N50 - - - - - - - - - - - - - - - - - - - - - - - - -
    # El largo desde el cual, sumando de mayor a menor, se alcanza la mitad
    # de las bases totales
    n50=$(cut -f1 "$tabla" | sort -rn | awk -v total="$bases_totales" '
        { acum += $1; if (acum >= total / 2) { print $1; exit } }')

    # - - - - 2.4 Calidad media y % de lecturas con Q10 o mas - - - - -
    calidad_media=$(awk '{s += $2} END {printf "%.2f", s / NR}' "$tabla")
    pct_q10=$(awk '{ if ($2 >= 10) k++ } END {printf "%.1f", 100 * k / NR}' "$tabla")

    # - - - - 2.5 Tabla resumen - - - - - - - - - - - - - - - - - - - -
    printf "  %-28s %s\n" "Lecturas analizadas"      "$n_lecturas"
    printf "  %-28s %s\n" "Bases totales"            "$bases_totales"
    printf "  %-28s %s\n" "Largo minimo"             "$largo_min"
    printf "  %-28s %s\n" "Largo medio"              "$largo_medio"
    printf "  %-28s %s\n" "Largo maximo"             "$largo_max"
    printf "  %-28s %s\n" "N50"                      "$n50"
    printf "  %-28s %s\n" "Calidad media (Q)"        "$calidad_media"
    printf "  %-28s %s\n" "Lecturas con Q>=10 (%)"   "$pct_q10"
}

#======================================================================
#   BLOQUE 3. Analisis 2: Homopolimeros (Homopolymer Hunter)
#======================================================================
analisis_2() {
    titulo "ANALISIS 2: Homopolimeros (>= 5 bases iguales seguidas)"

    # - - - - 3.1 Extraer los homopolimeros de las secuencias - - - - - -
    # Linea 2 de cada lectura = secuencia; grep -o deja una repeticion por linea
    awk 'NR%4==2' "$trabajo" | grep -oE '(A{5,}|C{5,}|G{5,}|T{5,})' > "$tmp.homo"

    # - - - - 3.2 Medir su largo y clasificarlos (5, 6, 7, 8+) - - - - -
    awk '{ l = length($0); if (l >= 8) l = "8+"; print substr($0, 1, 1), l }' \
        "$tmp.homo" > "$tmp.clase"

    # - - - - 3.3 Contarlos por base y por largo - - - - - - - - - - - -
    sort "$tmp.clase" | uniq -c > "$tmp.conteo"

    # - - - - 3.4 Pasarlo a "por kilobase" (1 kb = 1000 bases) - - - - -
    total_homo=$(wc -l < "$tmp.homo")
    kb=$(awk -v b="$bases_totales" 'BEGIN {printf "%.3f", b / 1000}')
    homo_por_kb=$(awk -v t="$total_homo" -v kb="$kb" 'BEGIN {printf "%.2f", t / kb}')

    printf "  %-28s %s\n" "Homopolimeros encontrados" "$total_homo"
    printf "  %-28s %s\n" "Por kilobase secuenciada"  "$homo_por_kb"

    # - - - - - - - - - 3.5 Tablas con barras - - - - - - - - - - - - - -
    awk -v kb="$kb" '
    function barra(v, m,   n, i, s) {
        n = (m > 0) ? int(30 * v / m) : 0
        s = ""
        for (i = 0; i < n; i++) s = s "█"
        return s
    }
    { por_largo[$3] += $1; por_base[$2] += $1 }
    END {
        split("5 6 7 8+", L, " ")
        split("A C G T", B, " ")

        max = 0
        for (i = 1; i <= 4; i++) if (por_largo[L[i]] > max) max = por_largo[L[i]]
        print ""
        print "  Por largo del homopolimero"
        printf "  %-8s %10s %10s\n", "Largo", "Cantidad", "Por kb"
        for (i = 1; i <= 4; i++)
            printf "  %-8s %10d %10.2f  %s\n", L[i], por_largo[L[i]], por_largo[L[i]] / kb, barra(por_largo[L[i]], max)

        max = 0
        for (i = 1; i <= 4; i++) if (por_base[B[i]] > max) max = por_base[B[i]]
        print ""
        print "  Por base"
        printf "  %-8s %10s %10s\n", "Base", "Cantidad", "Por kb"
        for (i = 1; i <= 4; i++)
            printf "  %-8s %10d %10.2f  %s\n", B[i], por_base[B[i]], por_base[B[i]] / kb, barra(por_base[B[i]], max)
    }' "$tmp.conteo"
}

#======================================================================
#   BLOQUE 4. Analisis 3: Filtros simulados (Quality Threshold Simulator)
#   (usa la tabla por lectura que crea el analisis 1)
#======================================================================
analisis_3() {
    titulo "ANALISIS 3: Filtros simulados (el archivo original no se modifica)"

    # - - - - 4.1 Definir los 3 perfiles (suave, moderado, estricto) - -
    # Q7 es el umbral "pass" habitual del basecalling de Nanopore
    nombres=(suave moderado estricto)
    q_min=(7 10 12)
    l_min=(200 500 1000)

    # - - - - 4.2 y 4.3 Evaluar cada lectura y calcular lo que se conserva
    > "$tmp.filtros"
    for i in "${!nombres[@]}"; do
        awk -v nombre="${nombres[$i]}" -v qmin="${q_min[$i]}" -v lmin="${l_min[$i]}" '
        { n++; b += $1; if ($2 >= qmin && $1 >= lmin) { nk++; bk += $1 } }
        END { printf "%s %s %s %.1f %.1f\n", nombre, qmin, lmin, 100 * nk / n, 100 * bk / b }
        ' "$tabla" >> "$tmp.filtros"
    done

    # - - - - 4.4 Tabla comparativa con barras de retencion - - - - - - -
    awk '
    function barra(v,   n, i, s) {
        n = int(20 * v / 100)
        s = ""
        for (i = 0; i < n; i++) s = s "█"
        return s
    }
    BEGIN {
        printf "  %-10s %6s %10s %10s %10s\n", "Filtro", "Q min", "Largo min", "Lecturas", "Bases"
    }
    {
        printf "  %-10s %6s %10s %9s%% %9s%%\n", $1, $2, $3, $4, $5
        printf "  %-10s lecturas %s\n", "", barra($4)
        printf "  %-10s bases    %s\n", "", barra($5)
    }' "$tmp.filtros"
    echo ""
    echo "  Las barras muestran el % que se conserva (20 bloques = 100%)."
    echo "  El script no decide por ti: los umbrales dependen del experimento."
}

#======================================================================
#   BLOQUE 5. Guardar la informacion
#======================================================================

# - - - - - 5.1 Carpeta y archivos de salida (creados en el 1.0) - - - -
# informe = $salida/informe_liber_scriptus.txt   log = $salida/log.txt

# - - - - - 5.2 Mostrar el informe en pantalla y guardarlo a la vez - -
{
    titulo "LIBER SCRIPTUS - Informe de evaluacion FASTQ (Nanopore)"
    echo "  Fecha:    $(date +"%Y-%m-%d %H:%M")"
    echo "  Archivo:  $archivo"
    if [ "$numero_lecturas" -eq 0 ]; then
        echo "  Lecturas: todas ($lecturas_analizadas)"
    else
        echo "  Lecturas: primeras $numero_lecturas (analizadas: $lecturas_analizadas)"
    fi
    echo "  Formato:  FASTQ valido"
    analisis_1
    analisis_2
    analisis_3
} | tee "$informe"

# - - - - - 5.3 Registrar lo que paso en el log - - - - - - - - - - - -
registrar_log "OK" "Lecturas analizadas: $lecturas_analizadas. Informe: $informe"

# - - - - - 5.4 Mensaje final y limpieza de temporales - - - - - - - - -
rm -f "$tmp".*
echo ""
echo "Listo. Resultados guardados en: $salida/"
echo "  - informe_liber_scriptus.txt"
echo "  - log.txt"
