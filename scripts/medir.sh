#!/usr/bin/env bash
# Mide el escalado de las tres versiones de CPU (OpenMP, MPI y Python) y deja
# una fila por corrida en un CSV. Las gráficas y tablas salen después con
# comun/graficas.py.
#
# Uso, desde la raíz del repositorio y en el equipo de la demostración:
#   bash scripts/medir.sh                 escalado de las tres versiones
#   bash scripts/medir.sh openmp          solo una versión (openmp, mpi o python)
#   bash scripts/medir.sh comparaciones   repartos de OpenMP, particiones de MPI
#                                         y estrategias de Python con 6 y 12
#
# Todo se puede cambiar con variables de entorno, por ejemplo para una prueba
# rápida:
#   PASOS=2 REPETICIONES=1 N=20000 N_PYTHON=20000 TRABAJADORES="1 2" \
#       CSV=/tmp/prueba.csv bash scripts/medir.sh
set -euo pipefail

PASOS="${PASOS:-10}"                     # pasos por corrida (se reporta el tiempo por paso)
REPETICIONES="${REPETICIONES:-3}"        # se usa la mediana de las repeticiones
N="${N:-200000}"                         # partículas para OpenMP y MPI
N_PYTHON="${N_PYTHON:-200000}"           # partículas para Python (es la más lenta)
TRABAJADORES="${TRABAJADORES:-1 2 4 6 8 12 16}"
DISTRIBUCIONES="${DISTRIBUCIONES:-uniforme dos_cumulos}"
DISTRIBUCIONES_COMPARACION="${DISTRIBUCIONES_COMPARACION:-dos_cumulos concentrada}"
TRABAJADORES_COMPARACION="${TRABAJADORES_COMPARACION:-6 12}"
CSV="${CSV:-resultados/mediciones_cpu.csv}"
PYTHON="${PYTHON:-.venv/bin/python}"
SALIDAS="${SALIDAS:-resultados/salidas}"  # salida completa de cada corrida (no se sube a git)

QUE="${1:-escalado}"

NUCLEOS_FISICOS=$(lscpu -p=core | grep -v '^#' | sort -u | wc -l)
NUCLEOS_LOGICOS=$(nproc)

# ---------- Preparación ----------

revisar_datos() {
    local faltan=0
    for distribucion in $DISTRIBUCIONES $DISTRIBUCIONES_COMPARACION; do
        for n in "$N" "$N_PYTHON"; do
            if [[ ! -f "datos/grandes/${distribucion}_${n}.txt" ]]; then
                echo "Falta datos/grandes/${distribucion}_${n}.txt"
                faltan=1
            fi
        done
    done
    if (( faltan )); then
        echo "Genérelos con: bash scripts/generar_datos.sh $PYTHON"
        exit 1
    fi
}

guardar_entorno() {
    # Para el informe: en qué equipo y con qué versiones se midió.
    {
        echo "fecha: $(date '+%Y-%m-%d %H:%M')"
        echo "procesador: $(lscpu | sed -n 's/^Model name: *//p')"
        echo "núcleos físicos: $NUCLEOS_FISICOS, hilos de hardware: $NUCLEOS_LOGICOS"
        echo "memoria: $(free -h | awk '/^Mem:/ {print $2}')"
        echo "gcc: $(gcc --version | head -n 1)"
        echo "mpirun: $(mpirun --version 2>/dev/null | head -n 1)"
        echo "python: $("$PYTHON" --version 2>&1), numpy $("$PYTHON" -c 'import numpy; print(numpy.__version__)')"
        echo "pasos por corrida: $PASOS, repeticiones: $REPETICIONES, N: $N (Python: $N_PYTHON)"
    } > "${CSV%.csv}_entorno.txt"
}

# ---------- Una corrida ----------

CORRIDAS=0
INICIO=$SECONDS

# correr <nombre> <comando...>: guarda la salida completa y se detiene si falla.
correr() {
    local nombre=$1
    shift
    local salida="$SALIDAS/$nombre.txt"
    CORRIDAS=$((CORRIDAS + 1))
    printf '[%4d s] %s\n' $((SECONDS - INICIO)) "$nombre"
    if ! "$@" > "$salida" 2>&1; then
        echo "FALLÓ: $*"
        tail -n 20 "$salida"
        exit 1
    fi
}

# Opciones de mpirun según cuántos procesos se piden (ver ENTORNO.md):
# hasta los núcleos físicos alcanza con los slots por defecto, hasta los hilos
# de hardware hay que contar los hilos SMT y por encima hay que permitir más
# procesos que slots. --bind-to none deja que Linux reparta los procesos, igual
# que hace con los hilos de OpenMP y los procesos de Python, así las tres
# versiones se miden en las mismas condiciones.
opciones_mpirun() {
    local procesos=$1
    if (( procesos > NUCLEOS_LOGICOS )); then
        echo "--oversubscribe --bind-to none"
    elif (( procesos > NUCLEOS_FISICOS )); then
        echo "--use-hwthread-cpus --bind-to none"
    else
        echo "--bind-to none"
    fi
}

medir_openmp() {   # medir_openmp <distribucion> <n> <hilos> <reparto> <repeticion>
    correr "openmp_${4}_${1}_${2}_${3}_r${5}" \
        c_openmp/bin/barnes_hut --entrada "datos/grandes/${1}_${2}.txt" --pasos "$PASOS" \
        --hilos "$3" --reparto "$4" --csv "$CSV"
}

medir_mpi() {      # medir_mpi <distribucion> <n> <procesos> <particion> <repeticion>
    # shellcheck disable=SC2046  # las opciones se separan a propósito
    correr "mpi_${4}_${1}_${2}_${3}_r${5}" \
        mpirun $(opciones_mpirun "$3") -np "$3" mpi/bin/barnes_hut --entrada "datos/grandes/${1}_${2}.txt" \
        --pasos "$PASOS" --particion "$4" --csv "$CSV"
}

medir_python() {   # medir_python <distribucion> <n> <trabajadores> <estrategia> <repeticion>
    correr "python_${4}_${1}_${2}_${3}_r${5}" \
        "$PYTHON" python_mp/barnes_hut.py --entrada "datos/grandes/${1}_${2}.txt" --pasos "$PASOS" \
        --trabajadores "$3" --estrategia "$4" --reparto dinamico --csv "$CSV"
}

# ---------- Baterías ----------

# Escalado: la repetición va en el ciclo de afuera, así las tres corridas de una
# misma configuración quedan separadas en el tiempo y un rato en que el equipo
# se calienta o hace otra cosa no las afecta a todas.
escalado() {
    local version=$1
    for repeticion in $(seq 1 "$REPETICIONES"); do
        for distribucion in $DISTRIBUCIONES; do
            for p in $TRABAJADORES; do
                case $version in
                    openmp) medir_openmp "$distribucion" "$N" "$p" dinamico "$repeticion" ;;
                    mpi)    medir_mpi "$distribucion" "$N" "$p" costo "$repeticion" ;;
                    python) medir_python "$distribucion" "$N_PYTHON" "$p" compartida "$repeticion" ;;
                esac
            done
        done
    done
}

comparaciones() {
    for repeticion in $(seq 1 "$REPETICIONES"); do
        for distribucion in $DISTRIBUCIONES_COMPARACION; do
            for p in $TRABAJADORES_COMPARACION; do
                for reparto in estatico dinamico costo; do
                    medir_openmp "$distribucion" "$N" "$p" "$reparto" "$repeticion"
                done
                for particion in volumen cantidad costo; do
                    medir_mpi "$distribucion" "$N" "$p" "$particion" "$repeticion"
                done
                for estrategia in compartida local copia; do
                    medir_python "$distribucion" "$N_PYTHON" "$p" "$estrategia" "$repeticion"
                done
            done
        done
    done
}

# ---------- Principal ----------

mkdir -p "$SALIDAS" "$(dirname "$CSV")"
revisar_datos
make -s -C c_openmp
make -s -C mpi
guardar_entorno

echo "Equipo: $NUCLEOS_FISICOS núcleos físicos, $NUCLEOS_LOGICOS hilos de hardware"
echo "Filas en: $CSV (se agregan a las que ya tenga). Salida de cada corrida en: $SALIDAS/"

case $QUE in
    escalado)      escalado openmp; escalado mpi; escalado python ;;
    openmp|mpi|python) escalado "$QUE" ;;
    comparaciones) comparaciones ;;
    *) echo "Uso: bash scripts/medir.sh [escalado|openmp|mpi|python|comparaciones]"; exit 1 ;;
esac

echo "Listo: $CORRIDAS corridas en $(( (SECONDS - INICIO) / 60 )) min."
echo "Gráficas y tablas: $PYTHON comun/graficas.py $CSV"
