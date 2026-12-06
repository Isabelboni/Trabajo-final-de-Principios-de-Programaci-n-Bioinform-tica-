#!/bin/bash
# =====================================================================
# Script  : dies_irae.sh
# Objetivo: Evaluar un lote de muestras Illumina (pares *_1.fq / *_2.fq)
#           contra un genoma de referencia: GC con semaforo,
#           perfil de tetrameros (k=4) y cobertura estimada
# Uso     : ./dies_irae.sh   (ejecutar dentro de la carpeta con los datos)
# Entrada : GENOMA_DE_REFERENCIA.fa  genoma de referencia (obligatorio)
#           *_1.fq y *_2.fq          un par de archivos por muestra
# Salida  : Carpeta resultados_dies_irae/ con gc_muestras.tsv,
#           semaforo_gc.tsv, perfil_kmers.tsv, kmers_ausentes.tsv,
#           matriz_jaccard.tsv y cobertura.tsv; el semaforo tambien
#           se muestra en pantalla
# Requisitos: Solo comandos que ya vienen con Bash / Cloud Shell
#           (awk, grep, tr, wc, cat, sed, cut, mkdir, rm)
# Autores : Alache Chuquillanqui Diego Andre
#           Bonifacio Cabrera Mireya Isabel
# =====================================================================
#
#======================================================================
#   BLOQUE 0. Datos de entrada
#======================================================================
REF="GENOMA_DE_REFERENCIA.fa"
OUT="resultados_dies_irae"
UMBRAL_VERDE=2        # diferencia de GC (puntos porcentuales) hasta la que se considera normal
UMBRAL_AMARILLO=5     # por encima de esto -> ROJO

#======================================================================
#   BLOQUES 1,2,3,4 y 5 
#======================================================================
if [ ! -s "$REF" ]; then echo "Falta $REF"; exit 1; fi

# Longitud y GC de la referencia (se ignoran las lineas de cabecera ">")
REFLEN=$(grep -v "^>" "$REF" | tr -d '\n\r' | wc -c)
if [ "$REFLEN" -eq 0 ]; then echo "La referencia no contiene secuencia"; exit 1; fi
REFGC=$(grep -v "^>" "$REF" | grep -o "[GCgc]" | wc -l)
REFPCT=$((REFGC*100/REFLEN))   # entero, igual que para las muestras, asi la comparacion es consistente

mkdir -p "$OUT"

# Detectar muestras a partir de los archivos *_1.fq
MUESTRAS=()
for R1 in *_1.fq; do
  if [ -s "$R1" ]; then
    S=$(echo "$R1" | awk -F '_1[.]fq' '{print $1}')
    MUESTRAS+=("$S")
  fi
done
if [ ${#MUESTRAS[@]} -eq 0 ]; then echo "No se encontraron archivos *_1.fq"; exit 1; fi

# Encabezados de las tablas de salida
printf 'Muestra\tGC_muestra_pct\tGC_referencia_pct\tDiferencia_pp\n' > "$OUT/gc_muestras.tsv"
printf 'Muestra\tDiferencia_pp\tSemaforo\tInterpretacion\n'          > "$OUT/semaforo_gc.tsv"
printf 'Muestra\tKmers_presentes\tKmers_ausentes\n'                  > "$OUT/perfil_kmers.tsv"
printf 'Muestra\tKmer_ausente\n'                                     > "$OUT/kmers_ausentes.tsv"
printf 'Muestra\tBases\tLongitud_referencia\tCobertura_X\n'          > "$OUT/cobertura.tsv"

printf 'Muestra' > "$OUT/matriz_jaccard.tsv"
for S in "${MUESTRAS[@]}"; do printf '\t%s' "$S" >> "$OUT/matriz_jaccard.tsv"; done
printf '\n' >> "$OUT/matriz_jaccard.tsv"

PROFILES="$OUT/perfiles.tmp"
SEQ="$OUT/secuencias.tmp"
ROW="$OUT/fila.tmp"
: > "$PROFILES"
trap 'rm -f "$SEQ" "$ROW" "$PROFILES"' EXIT   # limpia temporales aunque el script falle

# Procesar cada par R1/R2
for S in "${MUESTRAS[@]}"; do
  R1="${S}_1.fq"
  R2="${S}_2.fq"
  if [ ! -s "$R1" ] || [ ! -s "$R2" ]; then echo "Falta el par FASTQ de $S"; exit 1; fi

  # Linea 2 de cada registro FASTQ = secuencia; se pasa todo a mayuscula
  cat "$R1" "$R2" | tr -d '\r' | sed -n '2~4p' | tr 'acgt' 'ACGT' > "$SEQ"

  # Una pasada: cuenta lecturas, bases, G+C y registra que tetrameros aparecen.
  # Salida: reads, bases, gc y una cadena de 256 bits (1 = tetramero presente, orden ACGT).
  awk -v ID="$S" -v ABS="$OUT/kmers_ausentes.tsv" '
  BEGIN{OFS="\t"}
  {
    reads++
    for(i=1; substr($0,i,1)!=""; i++){
      x=substr($0,i,1); bases++
      if(x=="G"||x=="C") gc++
      if(substr($0,i+3,1)!="") seen[substr($0,i,4)]=1
    }
  }
  END{
    a="ACGT"; bits=""; frec=""
    for(i=1;i<=4;i++) for(j=1;j<=4;j++) for(k=1;k<=4;k++) for(m=1;m<=4;m++){
      q=substr(a,i,1) substr(a,j,1) substr(a,k,1) substr(a,m,1)
      if(seen[q]>0) bits=bits "1"
      else { bits=bits "0"; print ID,q >> ABS }
      f=0; if(total>0) f=seen[q]/total
      if(frec=="") frec=f; else frec=frec "," f
    }
    print reads,bases,gc,bits
  }' "$SEQ" > "$ROW"

  READS=$(cut -f1 "$ROW"); BASES=$(cut -f2 "$ROW"); GC=$(cut -f3 "$ROW"); BITS=$(cut -f4 "$ROW")
  if [ "$BASES" -eq 0 ]; then echo "No se extrajeron lecturas de $S"; exit 1; fi

  # Diferencia absoluta de GC respecto a la referencia
  GC_PCT=$((GC*100/BASES))
  DIF=$((GC_PCT-REFPCT)); if [ "$DIF" -lt 0 ]; then DIF=$((-DIF)); fi

  if   [ "$DIF" -le "$UMBRAL_VERDE" ];    then ESTADO="VERDE";    COLOR=32; INTERP="GC cercano a referencia"
elif [ "$DIF" -le "$UMBRAL_AMARILLO" ]; then ESTADO="AMARILLO"; COLOR=33; INTERP="Revisar sesgo o posible mezcla"
else  ESTADO="ROJO";     COLOR=31; INTERP="Desviacion alta; investigar posible contaminacion"
  fi

  PRESENTES=$(echo "$BITS" | grep -o "1" | wc -l)
  AUSENTES=$((256-PRESENTES))
  COV=$(awk -v B="$BASES" -v R="$REFLEN" 'BEGIN{print B/R}')

  printf '%s\t%s\t%s\t%s\n' "$S" "$GC_PCT" "$REFPCT" "$DIF"      >> "$OUT/gc_muestras.tsv"
  printf '%s\t%s\t%s\t%s\n' "$S" "$DIF" "$ESTADO" "$INTERP"      >> "$OUT/semaforo_gc.tsv"
  printf '%s: \033[%sm%s\033[0m\n' "$S" "$COLOR" "$ESTADO"
  printf '%s\t%s\t%s\n'     "$S" "$PRESENTES" "$AUSENTES"        >> "$OUT/perfil_kmers.tsv"
  printf '%s\t%s\t%s\t%s\n' "$S" "$BASES" "$REFLEN" "$COV"       >> "$OUT/cobertura.tsv"
  printf '%s\t%s\n'         "$S" "$BITS"                         >> "$PROFILES"
done

# Matriz de similitud de Jaccard (en %) entre perfiles de presencia/ausencia
awk 'BEGIN{FS=OFS="\t"}
{ n++; name[n]=$1; m=split($2, tmp, ","); for(k=1;k<=m;k++) f[n,k]=tmp[k] }
END{
  for(i=1;i<=n;i++){
    row=name[i]
    for(j=1;j<=n;j++){
      suma_min=suma_max=0
      for(k=1;k<=256;k++){
        x=f[i,k]+0; y=f[j,k]+0
        if(x<y){ suma_min+=x; suma_max+=y } else { suma_min+=y; suma_max+=x }
      }
      if(suma_max==0) sim=0; else sim=suma_min*100/suma_max
      row=row OFS sprintf("%.1f", sim)
    }
    print row
  }
}' "$PROFILES" >> "$OUT/matriz_jaccard.tsv"

echo "Analisis terminado. Librerias procesadas: ${#MUESTRAS[@]}. Resultados en $OUT/"
