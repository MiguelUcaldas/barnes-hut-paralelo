# Guía de la demostración (sin internet)

Todos los comandos se ejecutan en WSL, desde la raíz del repositorio:

```bash
cd ~/barnes-hut-paralelo
PY=.venv/bin/python        # el Python del proyecto (numpy y matplotlib)
```

Para encontrar cualquier punto modificable sin recordar el archivo:

```bash
grep -rn "CRITERIO DE APERTURA\|REPARTO DE TRABAJO\|PARTICIONADO" c_openmp mpi python_mp
```

## 0. La distribución que entregan en la demostración

Copiarla a `datos/` (por ejemplo `datos/demo.txt`) y revisarla:

```bash
wc -l datos/demo.txt                     # N = número de filas
head -3 datos/demo.txt                   # deben ser 7 columnas: x y z vx vy vz masa
```

Para verificar contra la suma directa hace falta un N pequeño. Se puede tomar una muestra de 2000 filas: verificar.py compara la versión con la suma directa **sobre el mismo archivo**, así que no importa que la masa total de la muestra no sea 1.

```bash
shuf -n 2000 --random-source=<(yes) datos/demo.txt > datos/demo_2000.txt
```

Para que el CSV lo registre como `demo`, todos los programas aceptan `--distribucion demo` (si no, el nombre sale del archivo).

Opciones comunes a C, MPI y Python: `--entrada`, `--pasos` (100), `--dt` (0.001), `--theta` (0.5), `--epsilon` (0.01), `--cada-energia K`, `--guardar-aceleraciones f`, `--guardar-final f`, `--distribucion nombre`, `--csv f` y `--ayuda`.

## 1. C con OpenMP (`c_openmp/`)

### Compilar

```bash
make -C c_openmp                  # c_openmp/bin/barnes_hut
make -C c_openmp sanitizado       # c_openmp/bin/barnes_hut_sanitizado (AddressSanitizer + UBSan; lento)
```

### Ejecutar

```bash
c_openmp/bin/barnes_hut --entrada datos/demo.txt --pasos 10 --hilos 6 --reparto dinamico
c_openmp/bin/barnes_hut --entrada datos/demo.txt --pasos 10 --hilos 12 --reparto estatico   # para ver el desbalance
```

- `--hilos N`: hilos de OpenMP (por defecto, todos). `--hilos 1` es la referencia secuencial.
- `--reparto estatico|dinamico|costo` (por defecto `dinamico`).
- Cada paso imprime el tiempo de cada fase y el **desbalance**: hilo más lento / promedio en las fuerzas (1,00 = perfecto).

### Verificar

```bash
c_openmp/bin/barnes_hut --entrada datos/demo_2000.txt --pasos 100 --hilos 6 \
    --guardar-aceleraciones /tmp/acel.txt --guardar-final /tmp/final.txt
$PY comun/verificar.py fuerzas --particulas datos/demo_2000.txt --aceleraciones /tmp/acel.txt --epsilon 0.01
$PY comun/verificar.py energia --inicial datos/demo_2000.txt --final /tmp/final.txt --epsilon 0.01
```

Con `--theta 0` el error de fuerzas debe ser ~1e-10 (la suma directa).

### Modificar en vivo

| Pedido | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** | `c_openmp/fuerzas.c` | `celda_suficientemente_lejana` |
| Distancia usada en el criterio (centro de masa) | `c_openmp/fuerzas.c` | `recorrer_arbol` (calcula `distancia2`) |
| **Reparto entre hilos** (estático y costo) | `c_openmp/fuerzas.c` | `calcular_limites`, `limites_por_costo` |
| Reparto dinámico: tamaño de bloque | `c_openmp/fuerzas.c` | `#define BLOQUE_DINAMICO 64` |
| Reparto dinámico: la región paralela | `c_openmp/fuerzas.c` | `calcular_aceleraciones` (`schedule(dynamic, BLOQUE_DINAMICO)`) |
| Reparto por defecto | `c_openmp/configuracion.c` | `.reparto = REPARTO_DINAMICO` en `leer_configuracion` |
| Tamaño mínimo de subárbol para crear una tarea | `c_openmp/arbol.c` | `#define UMBRAL_TAREA 1024` |
| Paso leapfrog | `c_openmp/barnes_hut.c` | `avanzar_un_paso` |

Ejemplo de reparto intercalado (el hilo h toma h, h+H, h+2H…): en `calcular_aceleraciones`, agregar una rama con `#pragma omp for schedule(static, 1) nowait`. Después: `make -C c_openmp` y volver a ejecutar.

## 2. MPI (`mpi/`)

### Compilar

```bash
make -C mpi                       # mpi/bin/barnes_hut
make -C mpi sanitizado            # mpi/bin/barnes_hut_sanitizado (solo UBSan: AddressSanitizer choca con OpenMPI)
```

### Ejecutar

```bash
mpirun -np 6 mpi/bin/barnes_hut --entrada datos/demo.txt --pasos 10 --particion costo
mpirun --use-hwthread-cpus -np 12 mpi/bin/barnes_hut --entrada datos/demo.txt --pasos 10 --particion volumen
mpirun --oversubscribe -np 16 mpi/bin/barnes_hut --entrada datos/demo.txt --pasos 10
```

- Hasta 6 procesos: sin opciones (un núcleo físico por proceso). De 7 a 12: `--use-hwthread-cpus`. Más de 12: `--oversubscribe`.
- Si sale `prte-rmaps-base:alloc-error`, faltan slots: agregar la opción de la línea anterior.
- `--particion volumen|cantidad|costo` (por defecto `costo`). Con `volumen`, el resumen final muestra las partículas por proceso (mínimo y máximo) y el desbalance se dispara con distribuciones concentradas.
- Al final: "Reparto en el último paso" (partículas por proceso, nodos del árbol local y del árbol esencial recibido).

### Verificar

```bash
mpirun -np 4 mpi/bin/barnes_hut --entrada datos/demo_2000.txt --pasos 100 \
    --guardar-aceleraciones /tmp/acel.txt --guardar-final /tmp/final.txt
$PY comun/verificar.py fuerzas --particulas datos/demo_2000.txt --aceleraciones /tmp/acel.txt --epsilon 0.01
$PY comun/verificar.py energia --inicial datos/demo_2000.txt --final /tmp/final.txt --epsilon 0.01
```

Revisión de memoria (lenta; usar N pequeño y pocos pasos):

```bash
mpirun -np 4 valgrind --leak-check=full --suppressions=/usr/share/openmpi/openmpi-valgrind.supp \
    --log-file=/tmp/vg_%p.log mpi/bin/barnes_hut --entrada datos/demo_2000.txt --pasos 2 --csv /tmp/m.csv
grep "ERROR SUMMARY" /tmp/vg_*.log      # 41-42 avisos por proceso son de OpenMPI (un programa MPI vacío da lo mismo)
```

### Modificar en vivo

| Pedido | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** (vale para las fuerzas y para el árbol esencial) | `mpi/criterio.h` | `celda_suficientemente_lejana` |
| **Estrategia de particionado** | `mpi/particion.c` | `calcular_cortes` |
| Peso de cada partícula al particionar | `mpi/particion.c` | `peso` (1 por partícula o sus interacciones) |
| Precisión de los cortes | `mpi/particion.c` | `#define MUESTRAS_POR_PROCESO 256` |
| Particionado por defecto | `mpi/configuracion.c` | `.particion = PARTICION_COSTO` en `leer_configuracion` |
| Qué parte del árbol se envía a cada proceso | `mpi/esencial.c` | `extraer_arbol_podado` |
| Barrera después de las fuerzas | `mpi/barnes_hut.c` | `recalcular_aceleraciones` (`MPI_Barrier`) |

Para bisección recursiva en lugar de Morton: hay que cambiar `calcular_cortes` y también el destino de cada partícula en `intercambiar_particulas` (hoy supone tramos de la curva con cortes crecientes). El árbol esencial no cambia, porque solo usa las cajas de los dominios. Después: `make -C mpi`.

## 3. Python con multiprocessing (`python_mp/`)

No se compila.

### Ejecutar

```bash
$PY python_mp/barnes_hut.py --entrada datos/demo.txt --pasos 5 --trabajadores 6
$PY python_mp/barnes_hut.py --entrada datos/demo.txt --pasos 5 --trabajadores 6 --estrategia local --reparto estatico
```

- `--trabajadores N` (por defecto, todos los núcleos).
- `--estrategia compartida|local|copia` (por defecto `compartida`): cómo llega el árbol a los procesos. `copia` no admite `--reparto dinamico`.
- `--reparto estatico|dinamico|costo` (por defecto `dinamico`).
- `--tamano-grupo G` (por defecto 16).
- Es unas 6 veces más lento que C: con N = 200.000 usar pocos pasos (`--pasos 2`).
- Si el programa se interrumpe con Ctrl+C, revisar que no queden bloques de memoria compartida: `ls /dev/shm` (borrar los `psm_*` que queden).

### Verificar

```bash
$PY python_mp/barnes_hut.py --entrada datos/demo_2000.txt --pasos 100 --trabajadores 6 \
    --guardar-aceleraciones /tmp/acel.txt --guardar-final /tmp/final.txt
$PY comun/verificar.py fuerzas --particulas datos/demo_2000.txt --aceleraciones /tmp/acel.txt --epsilon 0.01
$PY comun/verificar.py energia --inicial datos/demo_2000.txt --final /tmp/final.txt --epsilon 0.01
```

Con θ = 0,5 su error es menor que el de C: el criterio se evalúa contra la caja de cada grupo de 16 partículas, que es más estricto.

### Modificar en vivo

| Pedido | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** | `python_mp/fuerzas.py` | `celdas_suficientemente_lejanas` |
| **Reparto de grupos entre procesos** | `python_mp/trabajadores.py` | `repartir_grupos` |
| Tamaño de las tareas del reparto dinámico | `python_mp/trabajadores.py` | `GRUPOS_POR_TAREA = 4` |
| Cómo llega el árbol a cada proceso | `python_mp/trabajadores.py` | `obtener_arbol`, `EquipoDeTrabajadores.publicar_arbol` |
| Valores por defecto de las opciones | `python_mp/barnes_hut.py` | `leer_configuracion` |

## 4. CUDA (Colab, `cuda/barnes_hut_colab.ipynb`)

Necesita internet (Colab). Si no hay conexión el día de la demostración, el comportamiento se explica con el desglose ya medido (`cuda/mediciones_cuda.csv` y las gráficas guardadas en el notebook).

1. Subir el notebook a Colab. *Entorno de ejecución → Cambiar tipo de entorno de ejecución → T4 GPU*. *Ejecutar todas*.
2. **Celda 2**, parámetros: `N`, `PASOS`, `THETA`, `EPSILON`, `DT`, `DISTRIBUCION`, `SEMILLA`, `HILOS_POR_BLOQUE`.
3. **Celda 4** (`ajustes.cuh`), lo que se modifica en vivo:
   - `celda_suficientemente_lejana`: **criterio de apertura θ**;
   - `particula_del_hilo`: **asignación de partículas a warps** (la alternativa intercalada está en el comentario);
   - `#define VOTAR_EN_WARP`: 0 = cada hilo decide; 1 = el warp vota con `__all_sync`.
4. Después de editar la celda 4: ejecutar la celda 4, la **celda 6** (compilar) y la que se quiera probar (la 8 verifica, la 7 corre con los parámetros).
5. Para usar la distribución de la demostración: subirla con el panel de archivos y llamar a `ejecutar("demo.txt", PASOS)` en una celda nueva, después de la celda 7.

## 5. htop durante la ejecución

Abrir otra terminal de WSL y ejecutar `htop`.

| Tecla | Para qué |
|---|---|
| `F4` | filtrar: escribir `barnes` (C y MPI) o `python` |
| `H` | mostrar u ocultar los hilos: necesario para ver los hilos de OpenMP dentro de un solo proceso |
| `t` (o `F5`) | vista de árbol: el `mpirun` con sus procesos, o el Python principal con sus trabajadores |
| `P` | ordenar por uso de CPU |
| `F10` o `q` | salir |

Qué mirar:

- **Barras de CPU de arriba**: 12 barras, una por hilo de hardware. Con `--hilos 6` deben verse unas 6 llenas durante las fuerzas.
- **Desbalance**: con un reparto malo (`--reparto estatico` o `--particion volumen` con una distribución concentrada), algunas barras bajan antes que otras al final de cada paso. El programa lo cuantifica en la columna `desbalance`.
- **MPI**: los procesos que esperan en una colectiva también aparecen al 100 %, porque OpenMPI espera revisando activamente. htop no distingue espera de trabajo: hay que mirar el desbalance que imprime el programa.
- **Python**: un proceso por trabajador. La columna SHR muestra la memoria compartida; con `--estrategia local` sube la RES de cada trabajador (cada uno guarda su propio árbol).
- **Más trabajadores que hilos** (16): las barras están todas llenas, pero el tiempo por paso no mejora y el desbalance sube.

## 6. Mediciones y gráficas

```bash
bash scripts/medir.sh                   # todo (tarda; imprime cuánto falta)
N=20000 PASOS=2 REPETICIONES=1 CSV=/tmp/prueba.csv bash scripts/medir.sh   # prueba rápida
$PY comun/graficas.py                   # resultados/graficas/*.png y resultados/resumen_mediciones.md
```

## 7. Si algo falla

| Síntoma | Causa probable | Qué hacer |
|---|---|---|
| `Error: falta --entrada` | falta la opción | agregar `--entrada archivo` |
| `la fila N no tiene 7 números` | archivo con otro formato | revisar con `head` y `awk '{print NF}' archivo \| sort \| uniq -c` |
| `prte-rmaps-base:alloc-error` | más procesos que slots de MPI | `--use-hwthread-cpus` (hasta 12) o `--oversubscribe` |
| El programa no vuelve a compilar tras un cambio | — | `make -C c_openmp clean && make -C c_openmp` (igual con `mpi`) |
| verificar.py dice INCORRECTO con θ > 0,5 | la tolerancia (1 %) está pensada para θ ≤ 0,5 | usar `--tolerancia 0.05` o comparar con θ = 0,5 |
| Python deja memoria compartida | se interrumpió con Ctrl+C | `ls /dev/shm` y borrar los `psm_*` |
