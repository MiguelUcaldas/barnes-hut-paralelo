#!/usr/bin/env bash
# Mide las versiones c_openmp, mpi y python_mp con 1 a 24 trabajadores y deja
# todo en el CSV común. Corre solo, sin intervención, e imprime cuánto falta.
#
# Uso, desde la raíz del repositorio (en WSL):
#   bash scripts/medir.sh
# Para una prueba rápida se pueden cambiar los valores por variables de entorno:
#   N=20000 PASOS=2 REPETICIONES=1 CSV=/tmp/prueba.csv bash scripts/medir.sh
#
# Salida:
#   resultados/mediciones_dylber_completas.csv   una fila por corrida (la escribe cada programa)
#   resultados/errores_dylber.csv                error de fuerzas de cada versión (N = 2000, θ = 0,5)
#   resultados/salidas/medir_*.log   salida completa de cada corrida

set -u
cd "$(dirname "$0")/.."

N="${N:-200000}"
N_PYTHON_REDUCIDO="${N_PYTHON_REDUCIDO:-100000}"
LIMITE_PYTHON_MS="${LIMITE_PYTHON_MS:-30000}"     # si 1 trabajador pasa de esto por paso, Python usa N reducido
PASOS="${PASOS:-5}"
REPETICIONES="${REPETICIONES:-3}"
TRABAJADORES="${TRABAJADORES:-1 2 4 6 8 12 16 24}"
DISTRIBUCIONES="${DISTRIBUCIONES:-uniforme concentrada}"
CSV="${CSV:-resultados/mediciones_dylber_completas.csv}"
ERRORES="${ERRORES:-resultados/errores_dylber.csv}"

if [ -z "${PYTHON:-}" ]; then
    for candidato in .venv/bin/python ~/barnes-hut-paralelo/.venv/bin/python python3; do
        if command -v "$candidato" > /dev/null 2>&1; then PYTHON="$candidato"; break; fi
    done
fi

mkdir -p resultados/salidas "$(dirname "$CSV")"
REGISTRO="resultados/salidas/medir_$(date +%Y%m%d_%H%M%S).log"

# MPI: hasta 8 procesos, opciones por defecto (WSL2 ve 8 núcleos);
# de 9 a 16 hay que contar los hilos; más de 16 necesita sobresuscribir.
opciones_mpirun() {
    if [ "$1" -le 8 ]; then echo ""
    elif [ "$1" -le 16 ]; then echo "--use-hwthread-cpus"
    else echo "--oversubscribe"
    fi
}

archivo_de() {   # distribución, N
    local ruta="datos/grandes/${1}_${2}.txt"
    [ "$2" = 2000 ] && ruta="datos/${1}_2000.txt"
    if [ ! -f "$ruta" ]; then
        # A stderr: la salida estándar de esta función es la ruta que se usa.
        echo "Generando $ruta" >&2
        "$PYTHON" comun/generar_particulas.py --distribucion "$1" --n "$2" --salida "$ruta" >> "$REGISTRO"
    fi
    echo "$ruta"
}

minutos() { printf "%d min %02d s" $(( $1 / 60 )) $(( $1 % 60 )); }

echo "Compilando"
make -C c_openmp > /dev/null || { echo "Falló la compilación de c_openmp"; exit 1; }
make -C mpi > /dev/null || { echo "Falló la compilación de mpi"; exit 1; }

# Python: si con 1 trabajador un paso con N partículas pasa del límite, se mide
# con N_PYTHON_REDUCIDO. Se decide con un paso de prueba por distribución.
declare -A N_DE_PYTHON
for distribucion in $DISTRIBUCIONES; do
    entrada=$(archivo_de "$distribucion" "$N")
    echo "Prueba de Python con 1 trabajador ($distribucion, N = $N, 1 paso)..."
    ms=$("$PYTHON" python_mp/barnes_hut.py --entrada "$entrada" --pasos 1 --trabajadores 1 --csv /dev/null 2>> "$REGISTRO" \
         | awk '/^  total /{print int($(NF-2))}')
    if [ -n "$ms" ] && [ "$ms" -gt "$LIMITE_PYTHON_MS" ]; then
        N_DE_PYTHON[$distribucion]=$N_PYTHON_REDUCIDO
        echo "  ${ms} ms por paso: Python se mide con N = $N_PYTHON_REDUCIDO"
    else
        N_DE_PYTHON[$distribucion]=$N
        echo "  ${ms:-?} ms por paso: Python se mide con N = $N"
    fi
done

# Error de fuerzas de cada versión con N = 2000 y θ = 0,5, para mostrarlo junto
# al tiempo cuando se comparan versiones (el criterio de Python es más estricto).
echo "Verificando fuerzas (N = 2000, θ = 0,5)"
[ -f "$ERRORES" ] || echo "version,distribucion,N,theta,error_promedio,error_maximo" > "$ERRORES"
for distribucion in $DISTRIBUCIONES; do
    entrada=$(archivo_de "$distribucion" 2000)
    for version in c_openmp_dinamico mpi_costo python_compartida_dinamico; do
        case $version in
            c_openmp*) c_openmp/bin/barnes_hut --entrada "$entrada" --pasos 0 --hilos 6 --guardar-aceleraciones /tmp/medir_acel.txt --csv /dev/null >> "$REGISTRO" ;;
            mpi*) mpirun -np 4 mpi/bin/barnes_hut --entrada "$entrada" --pasos 0 --guardar-aceleraciones /tmp/medir_acel.txt --csv /dev/null >> "$REGISTRO" 2>&1 ;;
            python*) "$PYTHON" python_mp/barnes_hut.py --entrada "$entrada" --pasos 0 --trabajadores 6 --guardar-aceleraciones /tmp/medir_acel.txt --csv /dev/null >> "$REGISTRO" ;;
        esac
        errores=$("$PYTHON" comun/verificar.py fuerzas --particulas "$entrada" --aceleraciones /tmp/medir_acel.txt --epsilon 0.01 \
                  | awk '/promedio:/{p=$4} /máximo:/{m=$4} END{print p "," m}')
        echo "$version,$distribucion,2000,0.5,$errores" >> "$ERRORES"
        echo "  $version $distribucion: promedio,máximo = $errores"
    done
done

# Lista de corridas: versión, distribución, N, trabajadores.
corridas=()
for repeticion in $(seq 1 "$REPETICIONES"); do
    for distribucion in $DISTRIBUCIONES; do
        for t in $TRABAJADORES; do
            corridas+=("c_openmp $distribucion $N $t")
            corridas+=("mpi $distribucion $N $t")
            corridas+=("python_mp $distribucion ${N_DE_PYTHON[$distribucion]} $t")
        done
    done
done
total=${#corridas[@]}
echo
echo "$total corridas ($REPETICIONES repeticiones, $PASOS pasos cada una). Registro: $REGISTRO"

inicio=$(date +%s)
hechas=0
for corrida in "${corridas[@]}"; do
    read -r version distribucion n t <<< "$corrida"
    entrada=$(archivo_de "$distribucion" "$n")
    case $version in
        c_openmp)
            comando="c_openmp/bin/barnes_hut --entrada $entrada --pasos $PASOS --hilos $t --csv $CSV" ;;
        mpi)
            comando="mpirun $(opciones_mpirun "$t") -np $t mpi/bin/barnes_hut --entrada $entrada --pasos $PASOS --csv $CSV" ;;
        python_mp)
            comando="$PYTHON python_mp/barnes_hut.py --entrada $entrada --pasos $PASOS --trabajadores $t --csv $CSV" ;;
    esac
    echo "### $comando" >> "$REGISTRO"
    marca=$(date +%s)
    if ! $comando >> "$REGISTRO" 2>&1; then
        echo "  FALLÓ: $comando (ver $REGISTRO)"
    fi
    hechas=$((hechas + 1))
    ahora=$(date +%s)
    transcurrido=$((ahora - inicio))
    # Estimación simple: el promedio de lo hecho hasta ahora por las corridas que faltan.
    falta=$(( transcurrido * (total - hechas) / hechas ))
    printf "[%3d/%d] %-9s %-11s N=%-6s %2s trabajadores: %3d s | transcurrido %s | faltan ~%s\n" \
        "$hechas" "$total" "$version" "$distribucion" "$n" "$t" $((ahora - marca)) \
        "$(minutos $transcurrido)" "$(minutos $falta)"
done

echo
echo "Listo en $(minutos $(( $(date +%s) - inicio ))). Mediciones en $CSV; errores de fuerzas en $ERRORES."
echo "Gráficas: $PYTHON comun/graficas.py"
