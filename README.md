# Barnes-Hut paralelo

Simulación gravitacional de N cuerpos en 3D (20.000 a 200.000 partículas) con el algoritmo de Barnes-Hut, paralelizada en cuatro versiones independientes:

| Carpeta | Versión | Cómo se paraleliza |
|---|---|---|
| `python_mp/` | Python con `multiprocessing` | Árbol en arreglos planos de numpy, compartido o reconstruido entre procesos |
| `mpi/` | C con MPI (OpenMPI) | Particionado del espacio y envío solo de las partes remotas del árbol que cada proceso necesita |
| `c_openmp/` | C con OpenMP | Construcción paralela del árbol y balanceo de carga entre hilos |
| `cuda/` | CUDA en Google Colab | Árbol aplanado, partículas ordenadas y recorrido sin recursión |

Cada versión es un programa completo: construye el árbol, calcula las fuerzas e integra. Lo compartido son las herramientas de `comun/` (generar partículas, suma directa de referencia, verificación y gráficas).

Proyecto final de Programación Concurrente y Distribuida, Universidad de Caldas. El enunciado está en [docs/enunciado-proyecto-final.pdf](docs/enunciado-proyecto-final.pdf).

## Física y convenciones

- G = 1 y suavizado ε: la aceleración usa (r² + ε²)^(3/2) en el denominador y la energía potencial usa √(r² + ε²).
- Integrador leapfrog patada-deriva-patada: medio paso de velocidad, paso completo de posición, recálculo de aceleraciones con Barnes-Hut y otro medio paso de velocidad.
- Criterio de apertura: una celda se trata como una sola partícula si `tamaño_celda / distancia < θ`; si no, se abre. Con θ = 0 el resultado es igual a la suma directa.
- El árbol se reconstruye en cada paso a partir del cubo más pequeño que contiene todas las partículas.

## Formato de las partículas

Texto plano, una partícula por fila, siete columnas separadas por espacios:

```
x y z vx vy vz masa
```

## Estructura

```
comun/        herramientas compartidas en Python
c_openmp/     versión C + OpenMP
mpi/          versión MPI
python_mp/    versión Python + multiprocessing
cuda/         notebook para Google Colab
scripts/      medición automática
datos/        archivos de partículas de prueba
resultados/   mediciones (CSV) y gráficas
docs/         enunciado, mapa del código y explicaciones por fase
```

## Preparar el entorno

Se ejecuta en Ubuntu (WSL2). Los detalles y las versiones exactas están en [ENTORNO.md](ENTORNO.md).

```bash
sudo apt install build-essential openmpi-bin libopenmpi-dev htop python3-venv
git clone https://github.com/MiguelUcaldas/barnes-hut-paralelo.git
cd barnes-hut-paralelo
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Generar las partículas

```bash
python comun/generar_particulas.py --distribucion uniforme --n 2000      # uniforme, dos_cumulos o concentrada
bash scripts/generar_datos.sh .venv/bin/python                           # todos: 2.000 en datos/, 20.000 a 200.000 en datos/grandes/
```

Los archivos de 2.000 partículas vienen en `datos/`. Los grandes no se suben a git; se regeneran idénticos con la semilla fija.

## Verificar una versión

Cada versión acepta `--guardar-aceleraciones archivo` (aceleraciones del estado inicial, `ax ay az` por fila) y `--guardar-final archivo` (estado final, 7 columnas). Con esos archivos:

```bash
python comun/verificar.py fuerzas --particulas datos/uniforme_2000.txt --aceleraciones acel.txt --epsilon 0.01
python comun/verificar.py energia --inicial datos/uniforme_2000.txt --final final.txt --epsilon 0.01
```

La primera compara contra la suma directa O(N²) y reporta el error relativo promedio, mediano y máximo. La segunda recalcula E = K + U de forma exacta al inicio y al final. Para conocer el error de energía que pone el integrador solo, sin Barnes-Hut:

```bash
python comun/referencia_directa.py simular --particulas datos/uniforme_2000.txt --epsilon 0.01 --dt 0.001 --pasos 100
```

## Compilar y ejecutar

Todos los programas se ejecutan desde la raíz del repositorio.

### C con OpenMP (`c_openmp/`)

```bash
make -C c_openmp                 # bin/barnes_hut
make -C c_openmp sanitizado      # bin/barnes_hut_sanitizado: detecta errores de memoria (lento)
c_openmp/bin/barnes_hut --entrada datos/uniforme_2000.txt --pasos 100 --hilos 6 --reparto dinamico
c_openmp/bin/barnes_hut --ayuda
```

Opciones: `--entrada`, `--pasos`, `--dt`, `--theta`, `--epsilon`, `--hilos N`, `--reparto estatico|dinamico|costo`, `--cada-energia K`, `--guardar-aceleraciones f`, `--guardar-final f`, `--guardar-trayectoria f`, `--cada-cuadro K`, `--distribucion nombre`, `--csv f`. Con `--hilos 1` es la versión secuencial de referencia. En el CSV la versión aparece como `c_openmp_<reparto>`.

### MPI (`mpi/`)

```bash
make -C mpi                      # bin/barnes_hut
make -C mpi sanitizado           # bin/barnes_hut_sanitizado: detecta comportamiento indefinido (lento)
mpirun -np 6 mpi/bin/barnes_hut --entrada datos/uniforme_2000.txt --pasos 100 --particion costo
mpirun --use-hwthread-cpus -np 12 mpi/bin/barnes_hut --entrada ...    # de 7 a 12 procesos
mpirun --oversubscribe -np 16 mpi/bin/barnes_hut --entrada ...        # más de 12 procesos
```

Opciones: `--entrada`, `--pasos`, `--dt`, `--theta`, `--epsilon`, `--particion volumen|cantidad|costo`, `--cada-energia K`, `--guardar-aceleraciones f`, `--guardar-final f`, `--guardar-trayectoria f`, `--cada-cuadro K`, `--distribucion nombre`, `--csv f`. El número de procesos lo da `mpirun -np`. En el CSV la versión aparece como `mpi_<particion>`; `t_construccion` incluye el árbol esencial y `t_ordenamiento` incluye el reparto de partículas entre procesos.

### CUDA (`cuda/`, en Google Colab)

El notebook `cuda/barnes_hut_colab.ipynb` es autocontenido: no clona el repositorio. Se sube a Colab, se elige *Entorno de ejecución → Cambiar tipo de entorno de ejecución → T4 GPU* y *Ejecutar todas*. Genera las partículas (misma lógica y semilla que `comun/generar_particulas.py`), escribe el código CUDA con `%%writefile`, compila con `nvcc -O3 -arch=sm_75`, verifica contra la suma directa, corre `compute-sanitizer`, mide N = 20.000 a 200.000 y grafica.

Los parámetros están en la celda 2. El criterio de apertura, la asignación de partículas a warps y la votación en el warp están en la celda 4 (`ajustes.cuh`), separados para modificarlos en vivo. En el CSV la versión aparece como `cuda` y `trabajadores` es el número de multiprocesadores de la GPU.

### Python con multiprocessing (`python_mp/`)

```bash
.venv/bin/python python_mp/barnes_hut.py --entrada datos/uniforme_2000.txt --pasos 100 --trabajadores 6
.venv/bin/python python_mp/barnes_hut.py --ayuda
```

Opciones: `--entrada`, `--pasos`, `--dt`, `--theta`, `--epsilon`, `--trabajadores N`, `--estrategia compartida|local|copia` (cómo llega el árbol a los procesos), `--reparto estatico|dinamico|costo`, `--tamano-grupo G`, `--cada-energia K`, `--guardar-aceleraciones f`, `--guardar-final f`, `--guardar-trayectoria f`, `--cada-cuadro K`, `--distribucion nombre`, `--csv f`. En el CSV la versión aparece como `python_<estrategia>_<reparto>`.

## Simulación (animación)

Las versiones C/OpenMP, MPI y Python pueden guardar el movimiento de las partículas y `comun/visualizar.py` lo anima. Son dos pasos: **simular** (guarda un archivo `.bht`) y **visualizar** (lo dibuja).

- `--guardar-trayectoria archivo.bht` guarda las posiciones del estado inicial y de los pasos siguientes.
- `--cada-cuadro K` guarda un cuadro cada K pasos.

Escribir los cuadros no entra en los tiempos medidos. El formato del archivo está en `c_openmp/trayectoria.h` y es el mismo en las tres versiones.

### 0. Preparar (una sola vez)

En WSL, desde la raíz del repositorio:

```bash
sudo apt install build-essential openmpi-bin libopenmpi-dev python3-venv
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
mkdir -p resultados/salidas
```

### 1. Simular

Se ejecuta **una** de estas tres, según la versión que se quiera mostrar. Hay que esperar a que termine antes de visualizar.

**C con OpenMP:**

```bash
make -C c_openmp
c_openmp/bin/barnes_hut --entrada datos/dos_cumulos_2000.txt --pasos 400 --dt 0.005 \
    --guardar-trayectoria resultados/salidas/openmp.bht --cada-cuadro 5
```

**MPI:**

```bash
make -C mpi
mpirun -np 6 mpi/bin/barnes_hut --entrada datos/dos_cumulos_2000.txt --pasos 400 --dt 0.005 \
    --guardar-trayectoria resultados/salidas/mpi.bht --cada-cuadro 5
```

**Python con multiprocessing:**

```bash
.venv/bin/python python_mp/barnes_hut.py --entrada datos/dos_cumulos_2000.txt --pasos 400 --dt 0.005 \
    --trabajadores 6 --guardar-trayectoria resultados/salidas/python.bht --cada-cuadro 5
```

### 2. Visualizar

El mismo comando sirve para las tres; solo cambia el archivo (`openmp.bht`, `mpi.bht` o `python.bht`).

En WSL:

```bash
.venv/bin/python comun/visualizar.py resultados/salidas/openmp.bht
```

En PowerShell (con `numpy` y `matplotlib` instalados en Windows):

```powershell
python comun\visualizar.py resultados\salidas\openmp.bht
```

Opciones del visualizador:

| Opción | Para qué |
|---|---|
| `--proyeccion xy` | vista plana en 2D (también `xz`, `yz`; por defecto `3d`) |
| `--salida choque.gif` | guarda un GIF (o `.mp4` con ffmpeg) en vez de abrir una ventana |
| `--max-particulas 5000` | dibuja solo una muestra; útil con archivos grandes |
| `--fps 30` | cuadros por segundo |

La ventana en WSL requiere WSLg; un GIF funciona siempre.

### Otras distribuciones y tamaños

Se cambia `--entrada` por `datos/uniforme_2000.txt` o `datos/concentrada_2000.txt`. Para archivos grandes (ver [Generar las partículas](#generar-las-partículas)) conviene simular menos pasos y dibujar una muestra:

```bash
c_openmp/bin/barnes_hut --entrada datos/grandes/dos_cumulos_200000.txt --pasos 200 --dt 0.005 \
    --guardar-trayectoria resultados/salidas/grande.bht --cada-cuadro 5
.venv/bin/python comun/visualizar.py resultados/salidas/grande.bht --max-particulas 5000
```

La versión en Python es mucho más lenta que las de C: para animarla se recomiendan los archivos de 2.000 partículas.

## Mediciones y gráficas

```bash
bash scripts/medir.sh            # c_openmp, mpi y python_mp con 1 a 16 trabajadores; imprime cuánto falta
.venv/bin/python comun/graficas.py   # resultados/graficas/*.png y resultados/resumen_mediciones.md
```

Los comandos de la demostración están en [docs/guia-demo.md](docs/guia-demo.md).

## Resultados

Cada versión imprime al terminar la verificación (error de fuerzas contra la suma directa y conservación de la energía) y los tiempos por fase. También agrega una fila a `resultados/mediciones.csv` con estas columnas:

```
version, distribucion, N, pasos, theta, epsilon, dt, trabajadores, t_construccion, t_ordenamiento, t_fuerzas, t_integracion, t_total, energia_inicial, energia_final, error_energia
```
