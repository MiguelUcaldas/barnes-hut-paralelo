# Fase 6: CUDA en Google Colab

> **Estado:** notebook escrito, todavía no ejecutado en una GPU (el equipo de desarrollo no tiene GPU NVIDIA). Las celdas de Python se probaron sin GPU: el generador produce partículas idénticas a las del repositorio (mismo md5), y la suma directa y la energía coinciden exactamente con `comun/referencia_directa.py`. Los resultados de la sección final se completan con la salida de Colab.

## Qué se construyó

Un solo archivo, `cuda/barnes_hut_colab.ipynb`, **autocontenido**: no clona el repositorio ni necesita subir nada. Se abre en Colab, se activa la GPU T4 y se ejecutan todas las celdas.

| Celda | Contenido |
|---|---|
| 1 | Comprueba la GPU (`nvidia-smi`) y la versión de `nvcc` |
| 2 | **Parámetros**: N, pasos, θ, ε, Δt, distribución, semilla, hilos por bloque, tamaños a medir |
| 3 | Generador de partículas: copia de `comun/generar_particulas.py`, misma semilla; escribe en `particulas/`. Comprobación opcional con md5: si están los archivos de 2000 partículas del repositorio (`datos/`) se comparan con ellos; si no (como en Colab), avisa y compara con la huella guardada en el notebook. Nunca detiene el notebook |
| 4 | `%%writefile ajustes.cuh`: **criterio de apertura**, **asignación de partículas a warps** y votación en el warp. Es la celda de las modificaciones en vivo |
| 5 | `%%writefile barnes_hut.cu`: el resto del programa CUDA |
| 6 | Compila con `nvcc -O3 -arch=sm_75 -lineinfo` |
| 7 | Una corrida con los parámetros de la celda 2 |
| 8 | Verificación: fuerzas contra la suma directa (N = 2000, θ = 0 y θ = 0,5, tres distribuciones) y energía en 100 pasos |
| 9 | `compute-sanitizer` con memcheck y racecheck (N = 2000, 2 pasos) |
| 10 | Mediciones: N = 20.000, 50.000, 100.000 y 200.000 en las tres distribuciones, 3 corridas de 10 pasos cada una, en `mediciones_cuda.csv` (mismas columnas que el CSV del proyecto) |
| 11 | Tabla (mediana) y dos gráficas: desglose por fase y tiempo contra N |
| 12 | Resumen de todo para revisar; descarga del CSV y de las gráficas |

**Por qué autocontenido.** El notebook se puede ejecutar sin acceso al repositorio. Además, el código CUDA y la celda de ajustes se ven y se editan directamente en Colab. El generador y la suma directa son copias de los de `comun/`; la celda 3 confirma con md5 que las partículas son las mismas que usan las otras versiones.

## Cómo funciona

Todo el paso ocurre en la GPU. El procesador solo lanza kernels y lee unos pocos números, como cuántos nodos nuevos hay en cada nivel. Las partículas no vuelven al procesador salvo para escribir archivos.

### Precisión: `float` en la GPU

La T4 hace 32 veces más operaciones por segundo en `float` (32 bits) que en `double` (64 bits). Posiciones, velocidades y fuerzas van en `float`. Se usa `double` solo donde importa:

- **Masa y centro de masa de los nodos.** Se calculan restando sumas acumuladas, y restar dos números grandes y parecidos pierde cifras.
- **Suma de la energía.** Son 200.000 términos.

Consecuencia: con θ = 0 el error contra la suma directa es del orden de 1e-6 (las cifras de un `float`), no 1e-10 como en C.

### `float4` y acceso coalescente

`posicion_masa` guarda `x, y, z, masa` en un `float4` (16 bytes). Cuando los 32 hilos de un warp leen 32 partículas consecutivas, la GPU junta esas lecturas en pocas transacciones de memoria (**acceso coalescente**). Por eso las partículas se reacomodan físicamente en orden Morton: hilos vecinos leen memoria vecina.

### 1. Ordenamiento (`ordenar_por_morton`)

1. **Cubo raíz:** `thrust::transform_reduce` convierte cada partícula en una caja de tamaño cero y une las cajas de a pares, en paralelo.
2. **Códigos Morton:** un kernel con un hilo por partícula. Es el mismo código de las otras versiones.
3. **`thrust::sort_by_key`:** un **radix sort** que ordena los códigos y mueve los índices con ellos. Es estable.
4. **Reacomodo:** un kernel copia cada partícula a su nueva posición en arreglos auxiliares; después se intercambian los punteros.

Thrust viene con CUDA. Se usa para las operaciones estándar (reducir, ordenar, sumas prefijas). Los kernels del árbol y del recorrido son propios.

### 2. Árbol aplanado, construido nivel por nivel (`construir_arbol`)

La idea es la misma de la versión Python, en paralelo en la GPU. En el nivel L, las partículas cuyos códigos comparten los primeros 3·L bits están en la misma celda, y como están ordenadas, cada celda es un tramo contiguo. Para cada nivel hay cinco pasos:

1. **`marcar_inicios`** (un hilo por partícula): `es_inicio[i] = 1` si su nodo actual se divide y su prefijo es distinto del de la partícula anterior.
2. **`thrust::exclusive_scan`** (suma prefija): `posicion[i]` es la cantidad de celdas nuevas que empiezan antes de i. Así cada celda recibe un número distinto **sin que los hilos se sincronicen**: el nodo nuevo es `base + posicion[i]`.
3. **`crear_nodos`:** el hilo de la partícula que empieza cada celda crea el nodo y lo engancha a su padre. El primer hijo lo escribe un solo hilo: el que empieza donde empieza el padre. `num_hijos` lo incrementan hasta 8 hilos a la vez, por eso usa `atomicAdd`.
4. **`asignar_particulas`:** cada partícula se entera de su nodo nuevo, y la última de cada celda escribe cuántas partículas tiene.
5. **`actualizar_division`:** una partícula sigue bajando si su nodo tiene 2 o más partículas.

Los pasos 3, 4 y 5 son kernels separados porque cada uno necesita los resultados completos del anterior. Entre dos kernels de la misma cola, la GPU espera a que el primero termine: **esa es la barrera entre fases**. Dentro de un kernel no se puede esperar a hilos de otros bloques.

Después, para todos los nodos:

- **`calcular_masas`:** con las sumas acumuladas de m, m·x, m·y y m·z (en `double`), la masa de cada nodo es una resta. Cada nodo se calcula solo, sin esperar a sus hijos.
- **`enlazar_siguientes`:** calcula los enlaces del recorrido (ver la sección siguiente).

### 3. Recorrido sin recursión y sin pila (`recorrer_arbol`)

En una GPU, la recursión y una pila por hilo son caras: cada hilo tiene pocos registros, y una pila terminaría en la memoria local, que es lenta. En cambio, cada nodo guarda dos enlaces:

- `primer_hijo[k]`: adónde ir para **abrir** k.
- `siguiente[k]`: adónde ir para **saltarse** el subárbol de k. Es su hermano siguiente o, si es el último hijo, el `siguiente` de su padre.

```
nodo = raíz
mientras nodo != SIN_NODO:
    si está lejos (criterio):   sumar su centro de masa;  nodo = siguiente[nodo]
    si no, si es hoja:          sumar sus partículas;     nodo = siguiente[nodo]
    si no:                                                nodo = primer_hijo[nodo]
```

El "volver hacia arriba" ya está precalculado en `siguiente`. Los enlaces se calculan nivel por nivel, de la raíz hacia abajo, porque cada nodo necesita el `siguiente` de su padre ya listo.

### 4. Divergencia en los warps

Los 32 hilos de un warp ejecutan **la misma instrucción al mismo tiempo**. Si un `if` los separa, el warp ejecuta los dos caminos, uno detrás del otro, y en cada uno los hilos del otro camino esperan. En Barnes-Hut, partículas lejanas entre sí abren celdas distintas. Hay dos defensas, en la celda 4 (`ajustes.cuh`):

- **`particula_del_hilo`** (asignación de partículas a warps). Por defecto, el hilo t calcula la partícula t del orden Morton: un warp tiene 32 partículas vecinas, que recorren casi el mismo árbol. En un comentario está la alternativa "intercalada", que reparte las 32 partículas de cada warp por todo el espacio para mostrar la divergencia.
- **`VOTAR_EN_WARP`**:
  - Con 0 (por defecto), cada hilo decide por su partícula, como en C.
  - Con 1, el warp vota con `__all_sync`: la celda se usa resumida solo si está lejos para los 32 hilos; si no, todos la abren. No hay divergencia en el recorrido, pero se calculan más interacciones, igual que con el criterio por grupo de la versión Python.

**Eficiencia de warps (estimada).** Al final del kernel, cada warp suma las interacciones de sus 32 hilos y busca la del hilo más cargado, con `__shfl_xor_sync`, que intercambia valores entre hilos del warp sin memoria compartida. Un warp tarda lo que tarda su hilo más cargado, así que:

```
eficiencia = Σ interacciones útiles / Σ (32 × máximo del warp)
```

1 significa que todos los hilos trabajaron igual. Es una estimación: mide el desbalance dentro del warp, no los caminos del `if` ejecutados por separado. Colab no trae `ncu` para medir la divergencia real.

### 5. Tiempos con `cudaEvent`

Los kernels se lanzan de forma asíncrona: el procesador sigue mientras la GPU trabaja, así que un reloj del procesador mediría cuándo se *lanzó* cada fase, no cuándo *terminó*. `cudaEventRecord` pone una marca en la cola de la GPU, y `cudaEventElapsedTime` mide el tiempo entre dos marcas con el reloj de la GPU.

Hay 6 marcas por paso: inicio, tras integrar, tras ordenar, tras construir, tras recorrer y fin. El cálculo inicial de fuerzas (antes del primer paso) incluye el arranque de la GPU y no se cuenta.

### 6. Errores de CUDA y `compute-sanitizer`

Cada llamada a CUDA pasa por `REVISAR`, que termina el programa con la línea si algo falla. Los kernels no devuelven errores directamente: se leen con `cudaGetLastError()` después de lanzarlos.

`compute-sanitizer --tool memcheck` detecta accesos fuera de los arreglos de la GPU. `--tool racecheck` detecta carreras en memoria compartida de bloque; este programa no la usa, así que debe dar 0.

### 7. CSV y mediciones

Cada corrida agrega una fila a `mediciones_cuda.csv` con las columnas del proyecto:

- `version` es `cuda`;
- `t_fuerzas` es el recorrido;
- `trabajadores` es el número de multiprocesadores de la GPU (40 en la T4);
- los tiempos van en segundos y son la suma de todos los pasos.

La celda 10 repite cada configuración 3 veces y la celda 11 toma la mediana.

## Dónde se hacen las modificaciones en vivo

Editar la **celda 4**, ejecutarla, ejecutar la **celda 6** (compilar) y la celda que se quiera probar, por ejemplo la 8 (verificación).

| Pedido | Qué cambiar en la celda 4 |
|---|---|
| Asignar partículas a warps de otra forma | `particula_del_hilo` (la alternativa intercalada está en el comentario) |
| Cambiar el criterio θ | `celda_suficientemente_lejana`; por ejemplo, usar la diagonal del cubo: `tamano * tamano * 3.0f < theta * theta * distancia2` |
| Que el warp decida en conjunto | `#define VOTAR_EN_WARP 1` |
| Votar "lejana para alguno" en vez de "para todos" | dentro de `recorrer_arbol` (celda 5), `__all_sync` por `__any_sync`: menos interacciones, más error |

N, θ, ε, Δt, la distribución y los hilos por bloque se cambian en la **celda 2**.

## Decisiones de diseño

- **Construcción nivel por nivel con sumas prefijas**, la misma idea de la versión Python. Cada paso es un kernel con un hilo por partícula y sin candados. Solo `num_hijos` usa `atomicAdd`, con a lo sumo 8 hilos compitiendo.
- **Solo nodos no vacíos** (de 1 a 8 hijos): menos memoria y menos nodos que visitar.
- **Enlaces `siguiente` en lugar de pila:** el recorrido no usa memoria local y el ciclo tiene solo tres casos.
- **`float`, con `double` donde importa,** por la diferencia de velocidad de la T4.
- **Ajustes en una celda aparte:** lo que se puede pedir cambiar en la demostración está en una celda corta, separado del resto del código.

## Preguntas tipo sustentación

1. **¿Cómo se recorre el árbol sin recursión y sin pila?**
   Cada nodo guarda `siguiente`, el nodo que se visita después de saltarse su subárbol. Desde un nodo se va a su primer hijo (abrirlo) o a su `siguiente` (saltarlo, o terminar con una hoja). El "volver hacia arriba" ya está resuelto en `siguiente`.

2. **¿Qué es la divergencia en un warp y por qué afecta a Barnes-Hut?**
   Los 32 hilos de un warp ejecutan la misma instrucción a la vez. Si un `if` los separa, el warp ejecuta los dos caminos uno tras otro, y en cada uno una parte de los hilos espera. En Barnes-Hut cada partícula decide qué celdas abrir. Si un warp tiene partículas lejanas entre sí, sus decisiones difieren todo el tiempo.

3. **¿Por qué ordenar por Morton reduce la divergencia?**
   Porque un warp recibe 32 partículas vecinas, que abren casi las mismas celdas y siguen casi el mismo camino. Con la asignación intercalada, las partículas del warp quedan repartidas por todo el espacio.

4. **¿Qué hace `VOTAR_EN_WARP 1` y cuánto cuesta?**
   El warp vota con `__all_sync`: una celda se usa resumida solo si está lejos para los 32 hilos; si no, todos la abren. No hay divergencia en el recorrido, pero se calculan más interacciones, que además son más precisas.

5. **¿Cómo se numeran los nodos nuevos de un nivel sin que dos hilos choquen?**
   Con una suma prefija exclusiva de `es_inicio`: cada partícula que empieza una celda sabe cuántas celdas empiezan antes que ella, y ese es el número de su nodo.

6. **¿Por qué `crear_nodos`, `asignar_particulas` y `actualizar_division` son kernels separados?**
   Cada uno necesita los resultados completos del anterior. Dentro de un kernel no se puede esperar a hilos de otros bloques. Entre dos kernels de la misma cola, la GPU termina el primero antes de empezar el segundo: esa es la barrera.

7. **¿Por qué el error con θ = 0 es 1e-6 y no 1e-10?**
   Porque la GPU calcula en `float`, que tiene unas 7 cifras significativas. Se eligió `float` porque la T4 es 32 veces más rápida en `float` que en `double`.

8. **¿Por qué se mide con `cudaEvent` y no con el reloj del procesador?**
   Porque los kernels se lanzan de forma asíncrona: el procesador sigue antes de que la GPU termine. Los eventos se registran en la cola de la GPU y miden cuándo terminó cada fase.

9. **Con `VOTAR_EN_WARP 1`, ¿por qué los hilos que sobran al final del último bloque también entran al ciclo?**
   Porque `__all_sync` y `__shfl_xor_sync` usan la máscara de los 32 hilos y esperan a todos. Si un hilo saliera antes, el warp quedaría esperando un voto que nunca llega. Los hilos sobrantes votan "lejana" para no forzar a abrir nada.

10. **¿Por qué el número de hilos por bloque debe ser múltiplo de 32?**
    Porque la GPU ejecuta warps de 32 hilos. Un bloque de 100 hilos tendría un warp incompleto, y las primitivas de warp con máscara completa esperarían a hilos que no existen.

## Resultados

Pendientes de la ejecución en Colab (GPU T4). Se completan con la salida de la celda 12: compilación, verificación de fuerzas y energía, `compute-sanitizer`, tabla de tiempos por fase y gráficas.
