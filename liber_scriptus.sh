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
# $1 = archivo FASTQ, $2 = carpeta de salida, $3 = N lecturas
archivo="$1"
salida="$2"
numero_lecturas="$3"

# Se usa un here-document (<< 'EOF') para escribir el texto de ayuda
if [ -z "$archivo" ] || [ "$archivo" = "--help" ] || [ "$archivo" = "-h" ] || [ "$archivo" = "help" ]; then
cat << 'EOF'
Liber Scriptus: Evalua un FASTQ de Nanopore antes de limpiarlo

Uso: ./liber_scriptus.sh archivo.fastq [carpeta_salida] [N]
  archivo.fastq   archivo FASTQ (o .fastq.gz) a analizar => obligatorio
  carpeta_salida  carpeta para los resultados            => opcional
  N               analizar solo las primeras N lecturas  => opcional, 0 = todas

Notas:
  - El archivo original nunca se modifica.
  - Los .gz se descomprimen en una copia temporal en /tmp (necesita espacio).
  - Si el archivo viene de Windows (CRLF), convertirlo antes con dos2unix.

Ejemplo: ./liber_scriptus.sh muestra.fastq resultados 500
EOF
    exit 0
fi

# Si no dieron carpeta, se crea un nombre con la fecha y la hora
if [ -z "$salida" ]; then salida="resultados_$(date +"%Y%m%d_%H%M")"; fi

# Si no dieron N, se usa 0 (significa analizar todas las lecturas)
if [ "$numero_lecturas" = "" ]; then numero_lecturas=0; fi

# Acepta 0 o un entero sin ceros a la izquierda (rechaza "-3", "abc", "008")
echo "$numero_lecturas" | grep -Eq '^(0|[1-9][0-9]*)$'; then 
if [$? -ne 0 ]; then
    echo "ERROR: N debe ser un numero entero sin ceros a la izquierda (0 = todas). Recibido: $numero_lecturas"
    exit 1
fi

# La carpeta se crea antes de validar para poder guardar tambien los fallos en el log
mkdir -p "$salida" || exit 1
informe="$salida/informe_liber_scriptus.txt"
log="$salida/log.txt"
tmp="/tmp/liber_scriptus_$$"
completo="$tmp.completo"
error=""

#======================================================================
#   BLOQUE 1. Validacion del formato FASTQ
#======================================================================
# Verificamos si el archivo existe y s epuede leer
if [ -f "$archivo" ] && [ -s "$archivo" ]
then
    if [ "${archivo%.gz}" != "$archivo" ]; then
        cp "$archivo" "$completo.gz"
        gzip -d "$completo.gz" || error="No se pudo descomprimir el archivo .gz"
    else
        completo="$archivo"
    fi
else
    error="No se encuentra el archivo o esta vacio: $archivo"
fi

# Un solo awk revisa las reglas; head -n 1 se queda con el primer error:
# @ en la linea 1, + en la linea 3, mismo largo en 2 y 4, lineas multiplo de 4, sin CRLF
if [ -z "$error" ]
then
    error=$(awk '
    /\r$/ {print "linea " NR ": fin de linea de Windows (usar dos2unix)"}
    NR%4==1 && substr($0,1,1)!="@" {print "linea " NR ": el nombre no empieza con @"}
    NR%4==2 {largo=length($0)}
    NR%4==3 && substr($0,1,1)!="+" {print "linea " NR ": el separador no empieza con +"}
    NR%4==0 && length($0)!=largo {print "linea " NR ": secuencia y calidad de distinto largo"}
    END {if (NR==0 || NR%4!=0) print "el numero de lineas (" NR ") no es multiplo de 4"}
    ' "$completo" | head -n 1)
fi
# Muestra de trabajo (primeras N lecturas = 4*N lineas) y tabla por lectura:
# largo <tab> Q medio. Q = ASCII - 33; se promedian probabilidades 10^(-Q/10).
# Las lecturas de largo 0 se omiten.
if [ -z "$error" ]
then
    trabajo="$completo"
    if [ "$numero_lecturas" -gt 0 ]; then
        head -n $((numero_lecturas * 4)) "$completo" > "$tmp.fastq"
        trabajo="$tmp.fastq"
    fi
    lecturas_analizadas=$(( $(wc -l < "$trabajo") / 4 ))

    awk '
    BEGIN { for (i = 33; i < 127; i++) perr[sprintf("%c", i)] = 10^(-(i - 33) / 10) }
    NR%4==2 { largo = length($0) }
    NR%4==0 && largo > 0 {
        suma = 0
        for (j = 1; j <= largo; j++) suma += perr[substr($0, j, 1)]
        if (suma == 0) suma = 1e-10
        printf "%d\t%.4f\n", largo, -10 * log(suma / largo) / log(10)
    }' "$trabajo" > "$tmp.tsv"

    n_lecturas=$(wc -l < "$tmp.tsv")
    vacias=$((lecturas_analizadas - n_lecturas))
    if [ "$n_lecturas" -eq 0 ]; then error="Todas las lecturas estan vacias (largo 0)"; fi
fi

# Log (una sola vez, con el resultado de la validacion)
if [ -n "$error" ]; then estado="FALLO"; detalle="$error"
else estado="OK"; detalle="Lecturas analizadas: $lecturas_analizadas. Informe: $informe"
fi
cat > "$log" << EOF
Fecha: $(date +"%Y-%m-%d %H:%M:%S")
Archivo: $archivo
N pedido: $numero_lecturas (0 = todas)
Validacion: $estado
Detalle: $detalle
EOF

if [ -n "$error" ]
then
    echo "ERROR: $error"
    echo "El archivo NO es un FASTQ valido. Se detiene el analisis."
    rm -f "$tmp".*
    exit 1
fi

#======================================================================
#   BLOQUE 2,3 y 4. Analisis
#======================================================================
# Informe
bases_totales=$(awk '{s += $1} END {printf "%.0f", s}' "$tmp.tsv")

cat > "$informe" << EOF

=======================================================
 LIBER SCRIPTUS - Informe de evaluacion FASTQ (Nanopore)
=======================================================
  Fecha:    $(date +"%Y-%m-%d %H:%M")
  Archivo:  $archivo
  Lecturas: $lecturas_analizadas (N pedido: $numero_lecturas, 0 = todas)
  Formato:  FASTQ valido

 ANALISIS 1: Perfil de calidad y largo
-------------------------------------------------------
EOF

# Con los largos ordenados de mayor a menor: el primero es el maximo, el ultimo
# el minimo, y N50 = largo donde la suma acumulada llega a la mitad de las bases
sort -rn "$tmp.tsv" | awk -v vacias="$vacias" '
{ l[NR] = $1; q += $2; bases += $1; if ($2 >= 10) q10++ }
END {
    for (i = 1; i <= NR; i++) { acum += l[i]; if (acum >= bases / 2 && n50 == 0) n50 = l[i] }
    printf "  Lecturas analizadas (largo > 0): %d\n", NR
    printf "  Lecturas vacias omitidas:        %d\n", vacias
    printf "  Bases totales:                   %.0f\n", bases
    printf "  Largo minimo / medio / maximo:   %d / %.1f / %d\n", l[NR], bases / NR, l[1]
    printf "  N50:                             %d\n", n50
    printf "  Calidad media (Q):               %.2f\n", q / NR
    printf "  Lecturas con Q>=10 (%%):          %.1f\n", 100 * q10 / NR
}' >> "$informe"

cat >> "$informe" << EOF

 ANALISIS 2: Homopolimeros (>= 5 bases iguales seguidas)
-------------------------------------------------------
EOF

# Lineas de secuencia -> repeticiones de 5 o mas bases iguales (A{5}A* = 5 o mas A) -> base y largo 
# (5, 6, 7, 8+) -> conteo -> tablas con barras
awk 'NR%4==2' "$trabajo" | grep -oE '(A{5}A*|C{5}C*|G{5}G*|T{5}T*)' | awk '
/^A/ { b = "A" }
/^C/ { b = "C" }
/^G/ { b = "G" }
/^T/ { b = "T" }
{ l = length($0); if (l >= 8) l = "8+"; print b, l }' | sort | uniq -c | awk -v bases="$bases_totales" '
{ total += $1; cuenta[$2] += $1; cuenta[$3] += $1 }
END {
    kb = bases / 1000
    printf "  Homopolimeros encontrados: %d\n", total
    printf "  Por kilobase secuenciada:  %.2f\n", total / kb
    K[1] = "5"; K[2] = "6"; K[3] = "7"; K[4] = "8+"
    K[5] = "A"; K[6] = "C"; K[7] = "G"; K[8] = "T"
    titulo[0] = "Largo"; titulo[1] = "Base"
    for (g = 0; g < 2; g++) {
        max = 0
        for (i = 1; i <= 4; i++) if (cuenta[K[4*g + i]] > max) max = cuenta[K[4*g + i]]
        printf "\n  %-8s %10s %10s\n", titulo[g], "Cantidad", "Por kb"
        for (i = 1; i <= 4; i++) {
            c = cuenta[K[4*g + i]]
            barra = ""
            for (k = 1; max > 0 && k <= 30 * c / max; k++) barra = barra "█"
            printf "  %-8s %10d %10.2f  %s\n", K[4*g + i], c, c / kb, barra
        }
    }
}' >> "$informe"

cat >> "$informe" << EOF

 ANALISIS 3: Filtros simulados (el archivo original no se modifica)
-------------------------------------------------------
  Filtro      Q min  Largo min   Lecturas      Bases
EOF

# Tres perfiles en arrays paralelos (Q7 = umbral "pass" habitual de Nanopore)
awk '
BEGIN {
    nombre[1] = "suave";  qm[1] = 7;  lm[1] = 200
    nombre[2] = "moderado"; qm[2] = 10; lm[2] = 500
    nombre[3] = "estricto"; qm[3] = 12; lm[3] = 1000
}
{
    lect++; bases += $1
    for (i = 1; i <= 3; i++) if ($2 >= qm[i] && $1 >= lm[i]) { lk[i]++; bk[i] += $1 }
}
END {
    for (i = 1; i <= 3; i++) {
        pl = 100 * lk[i] / lect; pb = 100 * bk[i] / bases
        bl = ""; bb = ""
        for (k = 1; k <= 20 * pl / 100; k++) bl = bl "█"
        for (k = 1; k <= 20 * pb / 100; k++) bb = bb "█"
        printf "  %-10s %6s %10s %9.1f%% %9.1f%%\n", nombre[i], qm[i], lm[i], pl, pb
        printf "  %-10s lecturas %s\n  %-10s bases    %s\n", "", bl, "", bb
    }
}' "$tmp.tsv" >> "$informe"

echo ""                                                                   >> "$informe"
echo "  Las barras muestran el % que se conserva (20 bloques = 100%)."   >> "$informe"
echo "  El script no decide por ti: los umbrales dependen del experimento." >> "$informe"

##======================================================================
#   BLOQUE 5. Guardar resultados
#=======================================================================
cat "$informe"
rm -f "$tmp".*
echo ""
echo "Listo. Resultados guardados en: $salida/ (informe_liber_scriptus.txt y log.txt)"
