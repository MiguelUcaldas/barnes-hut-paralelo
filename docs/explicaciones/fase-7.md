# Fase 7: mediciones de escalado en CPU

## Qué se construyó

| Archivo | Qué hace |
|---|---|
| `scripts/medir.sh` | Corre OpenMP, MPI y Python con 1, 2, 4, 6, 8, 12 y 16 trabajadores, y las comparaciones de repartos, particiones y estrategias. Deja una fila por corrida en `resultados/mediciones_cpu.csv` |
| `comun/graficas.py` | Toma la mediana de cada configuración y produce las gráficas de escalado, el desglose por fase y las tablas para el informe |

El enunciado pide, para el informe:
- escalado con 1, 2, 4 y 8 procesos o hilos;
- el efecto de usar más procesos que núcleos;
- el análisis de por qué las curvas se aplanan donde lo hacen: núcleos físicos frente a hilos virtuales, ancho de banda de memoria y fracción secuencial.

El desglose por fase en la GPU está en la fase 6.

## Cómo se usa

Se corre en el equipo de la demostración (Ryzen 5 5500U), desde la raíz y con los datos grandes ya generados (`bash scripts/generar_datos.sh .venv/bin/python`):

```bash
bash scripts/medir.sh                     # escalado de las tres versiones (≈ 1 h)
bash scripts/medir.sh comparaciones       # repartos, particiones y estrategias con 6 y 12
.venv/bin/python comun/graficas.py        # gráficas y tablas en resultados/
```

Mientras mide, el equipo debe estar conectado a la corriente y sin otros programas abiertos. Con la batería, Windows baja la frecuencia del procesador y los tiempos cambian de una corrida a otra.

Prueba rápida, de un par de minutos, para revisar que todo funciona antes de la batería completa:

```bash
PASOS=2 REPETICIONES=1 N=20000 N_PYTHON=20000 TRABAJADORES="1 2" CSV=/tmp/prueba.csv bash scripts/medir.sh
.venv/bin/python comun/graficas.py /tmp/prueba.csv
```

| Variable | Por defecto | Qué controla |
|---|---|---|
| `PASOS` | 10 | pasos por corrida; se reporta el tiempo por paso |
| `REPETICIONES` | 3 | corridas de cada configuración; se usa la mediana |
| `N`, `N_PYTHON` | 200000 | partículas para C/MPI y para Python |
| `TRABAJADORES` | `1 2 4 6 8 12 16` | hilos o procesos |
| `DISTRIBUCIONES` | `uniforme dos_cumulos` | distribuciones del escalado |
| `CSV` | `resultados/mediciones_cpu.csv` | a dónde van las filas |

## Cómo se mide

- **Qué versión entra en el escalado.** La configuración por defecto de cada programa: OpenMP con reparto dinámico, MPI con partición por costo y Python con árbol compartido y reparto dinámico.
- **Por qué esos valores de P.** 1, 2, 4 y 8 los pide el enunciado. 6 es el número de núcleos físicos y 12 el de hilos de hardware (SMT); 16 supera los hilos de hardware y muestra qué pasa con más procesos que núcleos.
- **10 pasos y no 100.** El tiempo por paso no cambia con el número de pasos: cada paso hace el mismo trabajo. Con 100 pasos, cada corrida con 1 hilo y 200.000 partículas tardaría hasta 8 minutos (25 en Python), y la batería no cabría en una tarde. El cálculo inicial de fuerzas se cuenta aparte, así que no entra en el promedio.
- **Mediana de 3 repeticiones, intercaladas.** El ciclo de repeticiones va por fuera: primero se mide todo una vez, luego otra y luego otra. Si el equipo se calienta o algo lo interrumpe por un rato, afecta una de las tres corridas de cada configuración y no las tres. La mediana descarta esa corrida. `graficas.py` informa la mayor diferencia entre repeticiones.
- **Sin fijar hilos a núcleos** (`--bind-to none` en MPI y sin `OMP_PROC_BIND` en OpenMP). Linux reparte los hilos y procesos de las tres versiones de la misma forma, y es como se ejecutan en la demostración. El planificador de Linux tiende a ocupar primero los núcleos físicos libres y después el segundo hilo SMT de cada uno. Las mediciones confirman si en WSL2 también pasa: si así fuera, la curva cambia de pendiente justo en P = 6.
- **El CSV guarda todas las corridas.** Las gráficas se pueden rehacer sin volver a medir, y en `resultados/mediciones_cpu_entorno.txt` queda el equipo y las versiones con que se midió.

## Cómo leer las curvas

**Aceleración** S(P) = T(1) / T(P) y **eficiencia** E(P) = S(P) / P. Lo ideal sería S = P y E = 1.

**Fracción secuencial (Karp-Flatt).** Si la aceleración siguiera la ley de Amdahl, S = 1 / (f + (1 − f) / P), donde f es la parte que no se paraleliza. Al despejar f de cada medición sale e(P) = (1/S − 1/P) / (1 − 1/P):

- si **e se mantiene** al subir P, el límite es una parte secuencial fija, como el ordenamiento y la construcción del árbol que hace el proceso principal en Python;
- si **e crece** con P, el límite son costos que aumentan con P: el árbol esencial en MPI (P·(P−1) árboles podados por paso), la sincronización de los hilos o los procesos que se turnan un núcleo.

Las gráficas tienen tres zonas:

| Zona | P | Qué se espera |
|---|---|---|
| núcleos físicos | 1 a 6 | la aceleración sube, aunque menos que P |
| hilos SMT (fondo gris claro) | 7 a 12 | sube mucho menos: los dos hilos de un núcleo comparten las unidades de cálculo y las cachés |
| más que hilos (fondo gris oscuro) | más de 12 | no sube o baja: el sistema operativo turna los hilos y el que pierde su turno retrasa a todos en la barrera |

**Por qué cada versión se aplana donde se aplana** (lo que se espera según las fases 3 a 5; se confirma con las mediciones):

| Versión | Dónde se aplana | Por qué |
|---|---|---|
| OpenMP | sigue subiendo un poco hasta 12 | las fuerzas se calculan en registros y dependen del cálculo, así que el segundo hilo SMT aprovecha los ratos en que el primero espera a la memoria |
| MPI | en 8 a 12 | el árbol esencial crece con P y cada partícula recorre P árboles; no hay memoria compartida |
| Python | en 6 | numpy lee y escribe arreglos temporales enteros y queda limitado por el **ancho de banda de memoria**, que comparten todos los núcleos |

## Resultados (Ryzen 5 5500U)

*Se completa con la salida de `comun/graficas.py`.*

## Preguntas tipo sustentación

1. **¿Qué pasa al pasar de 4 a 8 hilos en OpenMP?**
   De 4 a 6 la aceleración sigue subiendo, porque hay 6 núcleos físicos. De 6 a 8 sube poco: los hilos 7 y 8 son segundos hilos SMT de núcleos ya ocupados y solo aprovechan los ratos en que el primero espera a la memoria. Con 8 se gana bastante menos que el doble de 4.

2. **¿Y de 12 a 16?**
   No mejora o empeora. Hay más hilos que hilos de hardware, así que el sistema operativo los turna. Como todos esperan al más lento en la barrera del final de las fuerzas, un hilo que pierde su turno retrasa a todos.

3. **¿Por qué Python se aplana antes que C?**
   Porque está limitado por el ancho de banda de memoria y no por el cálculo. Cada operación de numpy lee y escribe arreglos temporales completos. Esa memoria la comparten todos los núcleos, así que agregar procesos no da más ancho de banda.

4. **¿Por qué MPI escala menos que OpenMP en la misma máquina?**
   Por el árbol esencial, que crece con P y no existe en OpenMP, porque cada partícula recorre P árboles en vez de uno y porque los procesos no comparten memoria. En OpenMP todos los hilos leen el mismo árbol.

5. **¿Qué es la métrica de Karp-Flatt y qué dice si crece con P?**
   Es la fracción secuencial que explicaría la aceleración medida según Amdahl. Si crece con P, el problema no es una parte secuencial fija sino costos que aumentan con P, como comunicación, sincronización o desbalance.

6. **Si el 4 % del paso no se paraleliza, ¿cuál es la aceleración máxima posible?**
   1 / 0,04 = 25, aunque hubiera infinitos núcleos (ley de Amdahl).

7. **¿Por qué se usa la mediana y no el promedio?**
   Porque una corrida interrumpida (el sistema haciendo otra cosa, el procesador bajando la frecuencia) sube mucho el promedio, pero no mueve la mediana de tres.

8. **¿Por qué de 1 a 2 hilos no se gana el doble?**
   Con un solo núcleo activo el procesador sube más su frecuencia (turbo). Con más núcleos activos la baja, por temperatura y consumo. Además, desde 2 hilos aparece el costo de sincronizar.

9. **¿Por qué con N pequeño más hilos ayudan menos?**
   Porque el trabajo de cada región paralela es poco comparado con el costo fijo de despertar y sincronizar a los hilos. Con 2.000 partículas, el ordenamiento y la construcción se vuelven más lentos con 12 hilos que con 1 (fase 3).
