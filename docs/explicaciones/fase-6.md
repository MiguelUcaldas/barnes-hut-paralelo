# Fase 6: CUDA

## Qué se construyó

Una versión completa en `cuda/` que corre en la GPU de Google Colab (normalmente una T4). Todo el estado de la simulación vive en la GPU: la CPU solo lee el archivo, lanza kernels y escribe resultados.

| Archivo | Contenido |
|---|---|
| `barnes_hut.cu` | `main`, paso leapfrog, kernels de integración, medición de cada fase |
| `morton.cu` | cubo raíz (reducción con thrust), códigos Morton, **ordenamiento** (`thrust::sort_by_key`) y reacomodo |
| `arbol.cu` / `arbol.cuh` | **árbol aplanado** construido en la GPU nivel por nivel; masas de abajo hacia arriba |
| `fuerzas.cu` | **recorrido sin recursión**, criterio θ, asignación de partículas a warps, energía |
| `medicion.cu` | cronómetro con `cudaEvent`, tablas y CSV |
| `particulas.cu`, `configuracion.cu`, `comun.cuh` | archivos, copias host ↔ GPU, opciones, revisión de errores |
| `barnes_hut.ipynb` | notebook de Colab: clona, compila, verifica, mide y corre `compute-sanitizer` |

## Cómo se usa

Se abre `cuda/barnes_hut.ipynb` en Colab con una GPU T4 y se ejecutan las celdas en orden. A mano:

```bash
make -C cuda
cuda/bin/barnes_hut --entrada datos/grandes/dos_cumulos_200000.txt --pasos 10 --recorrido warp
cuda/bin/barnes_hut --entrada datos/grandes/dos_cumulos_200000.txt --pasos 10 --recorrido hilo
```

## Cómo funciona

### El paso completo

```
media patada + deriva          kernels media_patada y deriva (un hilo por partícula)
→ cubo raíz                    thrust::transform_reduce (mínimos y máximos)
→ códigos Morton               kernel calcular_codigos
→ ordenar                      thrust::sort_by_key (radix sort) + kernel reordenar
→ árbol, de arriba hacia abajo un kernel dividir_nivel por nivel
→ masas, de abajo hacia arriba un kernel calcular_masas_del_nivel por nivel
→ recorrido                    kernel recorrer_arbol (un hilo por partícula)
→ media patada                 kernel media_patada
```

Los kernels lanzados en la misma cola se ejecutan **en orden**: el árbol no se empieza a construir hasta que el ordenamiento terminó. Es la misma "foto congelada" de las otras versiones, sin barreras explícitas.

### 1. Ordenamiento

Igual que en OpenMP: cubo raíz, 21 bits por eje y bits intercalados. La diferencia es que todo corre en la GPU:

- **Cubo raíz**: `thrust::transform_reduce` convierte cada partícula en una caja de tamaño cero (`CajaDeUnPunto`) y las une de a dos (`UnirCajas`). La reducción es en árbol, sin atómicos.
- **Códigos**: un hilo por partícula.
- **Ordenar**: `thrust::sort_by_key` ordena los códigos y lleva consigo los índices. Es un *radix sort*, estable: dos partículas con el mismo código conservan su orden, así que el resultado es reproducible.
- **Reacomodar**: el kernel `reordenar` lee de forma dispersa (`origen[nuevo_orden[i]]`) y escribe de forma contigua (`destino[i]`). Luego se intercambian los punteros.

**Por qué ordenar es indispensable en la GPU.** Los 32 hilos de un warp tienen partículas consecutivas. Si están ordenadas por Morton, son vecinas en el espacio: recorren casi los mismos nodos, así que hay poca divergencia y las lecturas del árbol se comparten.

### 2. Construcción del árbol aplanado

El árbol es un **arreglo de nodos**, y los enlaces son índices, no punteros. Así se construye y se recorre desde miles de hilos sin reservar memoria dentro de los kernels.

**De arriba hacia abajo** (`dividir_nivel`): un kernel por nivel, con un hilo por nodo del nivel.

- Si el nodo tiene 0 o 1 partícula (o está en el nivel 21), es hoja.
- Si no, reserva 8 hijos con `atomicAdd(contador, 8)` y busca dónde termina cada hijo dentro de su rango de partículas con **búsqueda binaria** (`fin_del_octante`). Funciona porque las partículas del nodo están ordenadas: primero las del octante 0, luego las del 1, etc.
- Los hijos que crea un nivel quedan seguidos en el arreglo, así que el nivel siguiente es el tramo `[fin, contador)`.

**De abajo hacia arriba** (`calcular_masas_del_nivel`): del nivel más profundo a la raíz. La hoja suma sus partículas y el nodo interno suma sus 8 hijos.

**Por qué un kernel por nivel.** Un nodo necesita que su padre ya lo haya creado (de arriba hacia abajo) o que sus hijos ya tengan masa (de abajo hacia arriba). Dentro de un kernel, los bloques no se pueden esperar entre sí. **El fin de un kernel es una barrera para toda la GPU.** Con a lo sumo 22 niveles son unos 44 lanzamientos pequeños por paso.

**Por qué el `atomicAdd`.** Si dos hilos hicieran `primer_hijo = *contador; *contador += 8;`, podrían leer el mismo valor y escribir sus hijos en los mismos 8 lugares. Es una **condición de carrera**. `atomicAdd` lee y suma en una sola operación indivisible.

**Si faltan nodos.** Se empieza con capacidad para 4N + 8 nodos. Si el contador la supera, el kernel no escribe los hijos, la CPU lo ve al leer el contador, duplica la capacidad y construye de nuevo. Como la capacidad nueva se conserva, pasa muy pocas veces.

### 3. Recorrido sin recursión

En la GPU la recursión es lenta y una pila por hilo ocupa memoria local. Aquí no se usa ninguna de las dos: cada nodo guarda **`siguiente`**, el nodo que toca visitar después de terminar con él. Es su hermano siguiente o, si es el último hijo, el `siguiente` de su padre. El de la raíz es `FIN_DEL_RECORRIDO`.

Desde un nodo solo hay dos movimientos:

```
si hay que abrirlo:            indice = primer_hijo
si se aproxima o es hoja:      sumar su atracción; indice = siguiente
hasta que indice == FIN_DEL_RECORRIDO
```

El orden de visita es exactamente el de la recursión de OpenMP (un recorrido en preorden), pero con un ciclo `while`.

### 4. Divergencia dentro del warp

Los 32 hilos de un warp ejecutan la misma instrucción. Si uno quiere abrir un nodo y otro quiere aproximarlo, el warp ejecuta los dos caminos uno tras otro con parte de los hilos apagados. Además, desde ahí los hilos quedan en nodos distintos, y la divergencia crece.

**`--recorrido warp` (por defecto)**: el warp **vota** con `__any_sync`. Si algún hilo necesita abrir el nodo, lo abren todos. Así los 32 hilos están siempre en el mismo nodo:

- no hay divergencia en el recorrido;
- cada nodo se lee una vez para todo el warp, porque todos piden la misma dirección;
- a cambio, algunos hilos abren celdas que habrían podido aproximar. Hacen más interacciones, más precisas, pero el warp termina antes. El programa imprime las **interacciones por partícula** para ver ese costo.

**`--recorrido hilo`**: cada hilo decide solo. Hace menos interacciones, pero con divergencia. Sirve para medir cuánto se gana con la votación.

**Asignación de partículas a warps** (`particula_de_hilo`): el hilo `h` calcula la partícula `h`. Como están en orden de Morton, un warp tiene 32 partículas vecinas. Si se cambia por una asignación que mezcla partículas lejanas en el mismo warp, la votación abre muchas más celdas y el tiempo sube. El comentario de esa función trae un ejemplo.

Los hilos que sobran en el último warp (`hilo >= n`) **no pueden salirse antes**, porque `__any_sync` con la máscara completa necesita a los 32. Recorren con la última partícula y no escriben nada.

### 5. Integración y energía

`media_patada` y `deriva`: un hilo por partícula, y cada uno escribe solo la suya. La energía es `thrust::transform_reduce` de ½ m v² + ½ m φ por partícula, con los potenciales que dejó el recorrido.

### 6. Medición con `cudaEvent`

Los kernels se lanzan **sin esperar** a que terminen. Por eso un reloj de la CPU mediría solo el lanzamiento. `Cronometro` pone un evento en la cola antes y otro después de la fase, espera al segundo (`cudaEventSynchronize`) y pide a la GPU el tiempo entre los dos (`cudaEventElapsedTime`). Las cuatro fases que pide el enunciado son construcción (cubo raíz y árbol), ordenamiento, recorrido e integración.

El cálculo inicial de fuerzas no se cuenta en los pasos: es también el "calentamiento", porque la primera llamada carga los kernels y thrust reserva su memoria temporal.

### 7. compute-sanitizer

| Herramienta | Qué busca |
|---|---|
| `memcheck` | accesos fuera de los arreglos y errores de las llamadas a CUDA |
| `racecheck` | carreras en memoria compartida (`__shared__`; esta versión no la usa) |
| `synccheck` | barreras y primitivas de warp mal usadas, como un `__any_sync` al que no llegan todos los hilos de la máscara |
| `initcheck` | lecturas de memoria de la GPU que nunca se escribió |

## Dónde se hacen las modificaciones en vivo

| Qué piden | Dónde |
|---|---|
| Cambiar el criterio θ | `celda_suficientemente_lejana` en `cuda/fuerzas.cu` |
| Cambiar cómo se asignan partículas a warps | `particula_de_hilo` en `cuda/fuerzas.cu` |
| Quitar o poner la votación del warp | `--recorrido hilo` o `--recorrido warp`; el código está en `recorrer_arbol` |
| Cambiar los hilos por bloque | `HILOS_POR_BLOQUE` en `cuda/comun.cuh` (múltiplo de 32) |

## Resultados (Colab, NVIDIA T4)

Todas las salidas están en el notebook [cuda/barnes_hut.ipynb](../../cuda/barnes_hut.ipynb) y las mediciones en `resultados/mediciones_cuda.csv`. GPU Tesla T4 (40 SM, capacidad 7.5), CUDA 13.0, θ = 0,5, ε = 0,01, Δt = 0,001.

### Corrección (N = 2.000, 100 pasos)

| Distribución | Recorrido | Error de fuerzas (promedio) | Error de energía | Interacciones por partícula |
|---|---|---|---|---|
| dos cúmulos | warp | 1,6e-3 | 9,9e-7 | 656 |
| dos cúmulos | hilo | 4,1e-3 | 2,4e-4 | 400 |
| concentrada | warp | 1,3e-3 | 1,9e-5 | 872 |
| concentrada | hilo | 3,6e-3 | 1,2e-4 | 538 |
| uniforme | warp | 2,4e-3 | 6,3e-6 | 524 |
| uniforme | hilo | 4,8e-3 | 6,3e-6 | 244 |

Todas pasan los dos criterios: fuerzas por debajo de 1e-2 y energía por debajo de 1e-3. Con θ = 0 el error contra la suma directa es 1,4e-10; no llega a 1e-15 solo porque las aceleraciones se escriben con 10 cifras (`%.10g`).

`compute-sanitizer` (dos cúmulos, N = 2.000, 2 pasos, con los dos recorridos): **0 errores** en `memcheck`, `synccheck` e `initcheck`, y **0 hazards** en `racecheck`.

### Tiempo por paso (ms, 100 pasos)

| N | uniforme warp | uniforme hilo | dos cúmulos warp | dos cúmulos hilo | concentrada warp | concentrada hilo |
|---|---|---|---|---|---|---|
| 20.000 | 7,6 | 7,9 | 12,0 | 17,9 | 12,7 | 17,8 |
| 50.000 | 19,3 | 22,5 | 32,9 | 47,5 | 35,0 | 45,6 |
| 100.000 | 37,2 | 42,7 | 64,5 | 87,9 | 65,3 | 81,4 |
| 200.000 | 75,8 | 88,4 | 134,3 | 170,8 | 132,0 | 161,7 |

Desglose con N = 200.000, dos cúmulos, recorrido warp: construcción 3,05 ms (2,3 %), ordenamiento 0,77 ms (0,6 %), **recorrido 130,2 ms (97,0 %)** e integración 0,20 ms (0,2 %). La gráfica está en `resultados/cuda_desglose_por_fase.png`.

El error de energía en estas corridas de 100 pasos, calculado con el árbol, va de 1,1e-6 (uniforme, warp) a 4,4e-4 (dos cúmulos con 200.000, hilo). Todas quedan por debajo de 1e-3, y en cada caso `warp` conserva mejor la energía que `hilo` porque sus fuerzas son más precisas.

### Visualización (sección 9 del notebook)

- `resultados/cuda_warps_morton.png`: 8 warps de 32 partículas en el orden del archivo y en orden de Morton. En orden de Morton cada warp ocupa una región 2,8 veces más pequeña (distancia promedio al centro del warp de 0,168 contra 0,470). Por eso la votación cuesta poco.
- `resultados/cuda_choque.gif`: el choque de los dos cúmulos con 20.000 partículas, calculado por el programa CUDA hasta t = 2,4 (2.400 pasos en tramos de 40). Se acercan, chocan cerca de t = 0,6 y quedan como un solo cúmulo.
- Vista 3D interactiva del momento de máximo acercamiento (solo dentro de Colab).
- `resultados/cuda_warp_contra_hilo.png`: el tiempo del recorrido con y sin votación, y cuántas veces más lento es sin ella.

### Qué muestran

- **El recorrido domina**: es entre el 86 % (uniforme, N = 20.000) y el 98 % del tiempo de cada paso. Construir el árbol y ordenar suman menos de 4 ms incluso con 200.000 partículas. Si hubiera que acelerar algo, es el recorrido: por ejemplo, pasarlo a precisión simple, en la que la T4 es unas 32 veces más rápida.
- **La votación por warp siempre gana**: el recorrido `hilo` tarda entre 1,05 y 1,55 veces lo que tarda `warp`. Y eso a pesar de que `warp` hace entre 1,6 y 2,2 veces más interacciones por partícula: lo que se ahorra en divergencia vale más que el trabajo de más. Además, las fuerzas salen unas 2,5 veces más precisas.
- **La votación gana más donde hay más divergencia**: en las distribuciones con cúmulos la ventaja es de 1,23 a 1,55 veces y en la uniforme de 1,05 a 1,18. Con cúmulos, partículas vecinas en el orden de Morton pueden estar en zonas de densidad muy distinta, y sin votar sus caminos por el árbol se separan más.
- **Las distribuciones con cúmulos cuestan cerca del doble** que la uniforme con el mismo N: las partículas están más juntas, hay que abrir más celdas cercanas y cada partícula hace más interacciones (unas 2.400 contra 1.360 con N = 200.000).
- **Escala casi lineal con N**: de 20.000 a 200.000 partículas (10 veces más) el tiempo crece entre 10 y 11 veces, lo que se espera de un algoritmo O(N log N) con la GPU ya ocupada desde N = 20.000.
- **El ordenamiento no crece de forma regular** (0,32 ms con 20.000 y 0,18 ms con 50.000): por debajo de 1 ms pesan más los costos fijos, como los lanzamientos y la memoria temporal de thrust, que el número de partículas.

## Decisiones de diseño

- **Construcción nivel por nivel y no un kernel recursivo.** Es simple de leer y de cambiar, no necesita paralelismo dinámico y cada nivel es completamente paralelo. El costo son unos 44 lanzamientos pequeños por paso.
- **Siempre 8 hijos por nodo dividido**, aunque algunos queden vacíos, como en OpenMP. Así los hijos se ubican con `primer_hijo + k` y el árbol tiene la misma forma que en las otras versiones, y por lo tanto el mismo error.
- **Enlace `siguiente` en vez de una pila.** El recorrido no usa memoria local, y el orden de visita es el mismo que el de la recursión.
- **Votación por warp.** Elimina la divergencia a cambio de algunas interacciones de más; se puede apagar con `--recorrido hilo` para comparar.
- **Doble precisión**, igual que las otras versiones, para que los errores se puedan comparar. La T4 hace las operaciones en doble precisión unas 32 veces más lento que en simple; es la primera mejora si se necesitara más velocidad.
- **thrust para ordenar y reducir**: viene con CUDA, y un radix sort en la GPU hecho a mano sería mucho código.

## Preguntas tipo sustentación

1. **¿Por qué hay que ordenar las partículas antes de recorrer el árbol en la GPU?**
   Para que los 32 hilos de un warp tengan partículas vecinas en el espacio. Así recorren casi los mismos nodos: hay poca divergencia y las lecturas de cada nodo se comparten.

2. **¿Qué es la divergencia y cómo se reduce aquí?**
   Ocurre cuando los hilos de un warp toman caminos distintos en un `if`: el warp ejecuta los dos caminos uno tras otro con parte de los hilos apagados. Aquí el warp vota con `__any_sync` y todos abren el nodo si alguno lo necesita, así que los 32 hilos están siempre en el mismo nodo.

3. **¿Qué se pierde con la votación?**
   Algunos hilos abren celdas que podrían haber aproximado y hacen más interacciones. El resultado es un poco más preciso, no menos. Se gana porque el warp avanza junto.

4. **¿Cómo se recorre el árbol sin recursión ni pila?**
   Cada nodo guarda `siguiente`, el nodo que toca después de terminar con él. Para abrir un nodo se va a `primer_hijo`; para terminarlo, a `siguiente`. El recorrido acaba en `FIN_DEL_RECORRIDO`.

5. **¿Por qué la construcción usa un kernel por nivel?**
   Porque un nivel necesita al anterior terminado, y dentro de un kernel los bloques no se pueden sincronizar entre sí. El fin de un kernel es una barrera para toda la GPU.

6. **¿Qué pasa si en `dividir_nivel` se cambia el `atomicAdd` por `primer_hijo = *contador; *contador += 8;`?**
   Es una condición de carrera: dos hilos pueden leer el mismo valor y escribir sus hijos en los mismos 8 lugares. El árbol queda con nodos pisados, y las fuerzas salen mal o el programa accede fuera de rango.

7. **¿Por qué los hilos sobrantes del último warp no hacen `return` al principio del recorrido?**
   Porque `__any_sync(0xffffffff, ...)` espera a los 32 hilos del warp. Si algunos ya salieron, el comportamiento es indefinido: puede colgarse o dar resultados erróneos. `synccheck` lo detecta. Por eso recorren con una partícula válida y no escriben.

8. **¿Por qué no se mide con `clock()` o `omp_get_wtime()`?**
   Porque el lanzamiento de un kernel vuelve enseguida, antes de que la GPU termine. Los eventos se ponen en la cola de la GPU y miden el tiempo real entre ellos.

9. **¿Qué fase domina y por qué?**
   El recorrido: es O(N log N) con muchas operaciones de doble precisión por interacción, y la T4 es lenta en doble precisión. Ordenar y construir son casi lineales y mueven poca memoria.

10. **¿Por qué el primer cálculo de fuerzas es más lento y no se cuenta?**
    Porque la primera vez se cargan los kernels en la GPU y thrust reserva su memoria temporal. Contarlo mezclaría ese costo de una sola vez con el de cada paso.
