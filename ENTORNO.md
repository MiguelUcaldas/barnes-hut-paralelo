# Entorno

## Equipo de la demostración y de las mediciones

| | |
|---|---|
| Procesador | Intel Core i5-12500H: 12 núcleos físicos (4 de rendimiento con Hyper-Threading y 8 de eficiencia), 16 hilos |
| Memoria | 32 GB DDR4-3200 en dos módulos (WSL2 ve unos 15 GB) |
| Disco | SSD NVMe |
| Sistema anfitrión | Windows 11 |
| Sistema de ejecución | Ubuntu 24.04.1 LTS en WSL2 (kernel 5.15.167.4-microsoft-standard-WSL2) |

El código se edita en Windows y se compila y ejecuta dentro de WSL2.

## Versiones

| Herramienta | Versión |
|---|---|
| gcc (con OpenMP) | 13.3.0 |
| OpenMPI | 4.1.6 |
| Python | 3.12.3 |
| numpy | 2.5.5 |
| matplotlib | 3.11.2 |
| GPU (Colab) | NVIDIA T4 |

## Replicar el entorno

```bash
sudo apt update
sudo apt install build-essential openmpi-bin libopenmpi-dev htop python3-venv
git clone https://github.com/MiguelUcaldas/barnes-hut-paralelo.git ~/barnes-hut-paralelo
cd ~/barnes-hut-paralelo
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Notas sobre MPI en este equipo

- `mpirun` da un slot por cada núcleo que ve. WSL2 muestra este procesador como 8 núcleos con 2 hilos, así que por defecto permite hasta 8 procesos.
- Para 9 a 16 procesos hay que contar los hilos: `mpirun --use-hwthread-cpus -np 12 ...`
- Para más de 16 procesos: `mpirun --oversubscribe -np 24 ...`
- El error `not enough slots` significa que se pidieron más procesos que slots (se resuelve con las opciones de arriba).
