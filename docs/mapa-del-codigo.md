# Mapa del código

Dónde está cada concepto, para encontrarlo rápido durante la demostración. Se actualiza al terminar cada fase.

## Repositorio

| Concepto | Archivo | Función |
|---|---|---|
| Enunciado oficial | `docs/enunciado-proyecto-final.pdf` | — |
| Configuración de git (saltos de línea LF) | `.gitattributes` | — |
| Dependencias de Python | `requirements.txt` | — |
| Versiones y equipo | `ENTORNO.md` | — |

## Herramientas comunes (`comun/`)

| Concepto | Archivo | Función |
|---|---|---|
| Leer / escribir partículas (7 columnas) | `comun/formato.py` | `leer_particulas`, `escribir_particulas` |
| Leer / escribir aceleraciones (3 columnas) | `comun/formato.py` | `leer_aceleraciones`, `escribir_aceleraciones` |
| Distribución uniforme del enunciado | `comun/generar_particulas.py` | `uniforme` |
| Dos cúmulos en colisión | `comun/generar_particulas.py` | `dos_cumulos` (constantes `RADIO_CUMULO`, `SEPARACION_CUMULOS`, `VELOCIDAD_CHOQUE`) |
| Partículas concentradas | `comun/generar_particulas.py` | `concentrada` (constantes `FRACCION_CONCENTRADA`, `RADIO_CONCENTRADO`, `CENTRO_CONCENTRADO`) |
| Cúmulo en equilibrio (Plummer) | `comun/generar_particulas.py` | `esfera_de_plummer`, `fracciones_de_escape` |
| Barajar filas y masas 1/N | `comun/generar_particulas.py` | `generar` |
| Aceleraciones exactas O(N²) | `comun/referencia_directa.py` | `aceleraciones_directas` |
| Energía cinética / potencial / total | `comun/referencia_directa.py` | `energia_cinetica`, `energia_potencial`, `energia_total` |
| Leapfrog con fuerzas exactas | `comun/referencia_directa.py` | `simular` |
| Tamaño de los bloques de la suma directa | `comun/referencia_directa.py` | `PARES_POR_BLOQUE` |
| Error relativo de fuerzas | `comun/verificar.py` | `errores_relativos`, `verificar_fuerzas` |
| Error relativo de energía | `comun/verificar.py` | `verificar_energia` |
| Tolerancias de aprobación | `comun/verificar.py` | `TOLERANCIA_FUERZAS`, `TOLERANCIA_ENERGIA` |
| Generar todos los archivos de datos | `scripts/generar_datos.sh` | — |

## C con OpenMP (`c_openmp/`)

### Lo que se puede pedir modificar en vivo

| Concepto | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** | `c_openmp/fuerzas.c` | `celda_suficientemente_lejana` |
| **Reparto de partículas entre hilos** (estático y por costo) | `c_openmp/fuerzas.c` | `calcular_limites`, `limites_por_costo` |
| Reparto dinámico (tamaño de bloque) | `c_openmp/fuerzas.c` | `BLOQUE_DINAMICO`, `calcular_aceleraciones` |
| Reparto por defecto | `c_openmp/configuracion.c` | `.reparto` en `leer_configuracion` |
| Tamaño mínimo de un subárbol para crear una tarea | `c_openmp/arbol.c` | `UMBRAL_TAREA` |
| Tamaño mínimo para ordenar en paralelo | `c_openmp/morton.c` | `UMBRAL_ORDENAMIENTO_SECUENCIAL` |

### Fases del paso

| Concepto | Archivo | Función |
|---|---|---|
| Paso leapfrog completo | `c_openmp/barnes_hut.c` | `avanzar_un_paso`, `media_patada`, `deriva` |
| Cubo raíz → orden → árbol → fuerzas (con tiempos) | `c_openmp/barnes_hut.c` | `recalcular_aceleraciones` |
| Cálculo inicial de fuerzas y ciclo de pasos | `c_openmp/barnes_hut.c` | `main` |
| Número de hilos fijo (`omp_set_dynamic(0)`) | `c_openmp/barnes_hut.c` | `main` |

### Ordenamiento por Morton

| Concepto | Archivo | Función |
|---|---|---|
| Cubo raíz (reducción paralela de mínimos y máximos) | `c_openmp/morton.c` | `calcular_cubo_raiz` |
| Coordenada → rebanada de 21 bits | `c_openmp/morton.c` | `rebanada` |
| Intercalar bits x, y, z (código Morton) | `c_openmp/morton.c` | `intercalar_bits`, `calcular_codigos` |
| Merge sort paralelo con tareas | `c_openmp/morton.c` | `ordenar_mezclando`, `mezclar`, `comparar_pares` |
| Ordenar y reacomodar las partículas | `c_openmp/morton.c` | `ordenar_por_morton` |
| Mover las partículas a su nuevo lugar | `c_openmp/particulas.c` | `reordenar_particulas` |
| Bits por eje | `c_openmp/morton.h` | `BITS_POR_EJE` |
| Código fino (cúmulos muy pequeños: niveles 21 a 41) | `c_openmp/morton.h`, `c_openmp/morton.c` | `NIVELES_MAXIMOS`, `octante_en_nivel`, `rebanadas` |

### Árbol

| Concepto | Archivo | Función |
|---|---|---|
| Estructura del nodo y del árbol | `c_openmp/arbol.h` | `Nodo`, `Arbol`, `BloqueDeNodos` |
| Construcción paralela (tareas) | `c_openmp/arbol.c` | `construir_arbol`, `construir_nodo` |
| Hijo en el que cae un código en cada nivel | `c_openmp/morton.h` | `octante_en_nivel` |
| Reserva de nodos por bloques de cada hilo (sección crítica) | `c_openmp/arbol.c` | `reservar_hijos`, `NODOS_POR_BLOQUE` |
| Masa y centro de masa | `c_openmp/arbol.c` | `calcular_masa_de_hoja`, `sumar_masas_de_hijos` |
| Ampliar el arreglo si faltan nodos | `c_openmp/arbol.c` | final de `construir_arbol` |

### Fuerzas y energía

| Concepto | Archivo | Función |
|---|---|---|
| Interacción gravitacional con suavizado ε | `c_openmp/fuerzas.c` | `sumar_atraccion` |
| Recorrido del árbol para una partícula | `c_openmp/fuerzas.c` | `recorrer_arbol`, `fuerza_sobre_particula` |
| Región paralela de fuerzas y tiempo por hilo | `c_openmp/fuerzas.c` | `calcular_aceleraciones` |
| Desbalance entre hilos | `c_openmp/fuerzas.c` | `desbalance` |
| Energía cinética / potencial / total | `c_openmp/fuerzas.c` | `energia_cinetica`, `energia_potencial`, `energia_total` |

### Entrada, salida y medición

| Concepto | Archivo | Función |
|---|---|---|
| Opciones de línea de comandos y valores por defecto | `c_openmp/configuracion.c` | `leer_configuracion` |
| Lectura / escritura (en el orden del archivo) | `c_openmp/particulas.c` | `leer_particulas`, `escribir_particulas`, `escribir_aceleraciones`, `posiciones_por_fila` |
| Cronómetro | `c_openmp/medicion.c` | `segundos_actuales` |
| Tiempos por fase, resumen y CSV | `c_openmp/medicion.c` | `imprimir_paso`, `imprimir_resumen`, `agregar_fila_csv` |
| Compilar normal / con sanitizadores | `c_openmp/Makefile` | `make`, `make sanitizado` |

## Python con multiprocessing (`python_mp/`)

### Lo que se puede pedir modificar en vivo

| Concepto | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** | `python_mp/fuerzas.py` | `celdas_suficientemente_lejanas` |
| **Reparto de grupos entre procesos** | `python_mp/trabajadores.py` | `repartir_grupos` |
| Grupos por tarea en el reparto dinámico | `python_mp/trabajadores.py` | `GRUPOS_POR_TAREA` |
| Cómo llega el árbol a los trabajadores | `python_mp/trabajadores.py` | `obtener_arbol` (y `--estrategia`) |
| Tamaño de grupo | línea de comandos | `--tamano-grupo` (16) |
| Valores por defecto de las opciones | `python_mp/barnes_hut.py` | `leer_configuracion` |

### Árbol (arreglos planos de numpy)

| Concepto | Archivo | Función |
|---|---|---|
| Campos del árbol (un arreglo por dato del nodo) | `python_mp/arbol.py` | `Arbol` |
| Cubo raíz | `python_mp/arbol.py` | `calcular_cubo_raiz` |
| Códigos Morton (grueso y fino) | `python_mp/arbol.py` | `codigos_morton`, `intercalar_bits`, `NIVELES_MAXIMOS` |
| Construcción nivel por nivel | `python_mp/arbol.py` | `construir_arbol` |
| Ordenar y reacomodar las partículas | `python_mp/barnes_hut.py` | `Simulacion.ordenar_por_morton` |

### Fuerzas

| Concepto | Archivo | Función |
|---|---|---|
| Rangos de índices a un solo arreglo | `python_mp/fuerzas.py` | `expandir_rangos` |
| Recorrido del árbol para un grupo (lista de interacción) | `python_mp/fuerzas.py` | `lista_de_interaccion` |
| Matriz grupo × fuentes, sin autointeracción | `python_mp/fuerzas.py` | `fuerzas_de_grupo` |

### Procesos y memoria compartida

| Concepto | Archivo | Función |
|---|---|---|
| Arreglos de numpy en memoria compartida | `python_mp/memoria_compartida.py` | `ArreglosCompartidos.crear`, `conectar`, `cerrar` |
| Crear el pool (forkserver) y la memoria compartida | `python_mp/trabajadores.py` | `EquipoDeTrabajadores.__init__` |
| Copiar el árbol a memoria compartida | `python_mp/trabajadores.py` | `EquipoDeTrabajadores.publicar_arbol` |
| Repartir, lanzar tareas y medir desbalance | `python_mp/trabajadores.py` | `EquipoDeTrabajadores.calcular_aceleraciones` |
| Inicio de cada trabajador | `python_mp/trabajadores.py` | `iniciar_trabajador` |
| Lo que hace un trabajador con una tarea | `python_mp/trabajadores.py` | `calcular_tarea` |
| Liberar procesos y memoria al final | `python_mp/trabajadores.py`, `barnes_hut.py` | `EquipoDeTrabajadores.cerrar`, `main` |

### Paso, medición y archivos

| Concepto | Archivo | Función |
|---|---|---|
| Hilos de numpy fijados en 1 | `python_mp/barnes_hut.py` | inicio del archivo |
| Paso leapfrog completo | `python_mp/barnes_hut.py` | `avanzar_un_paso`, `media_patada`, `deriva` |
| Orden → árbol → fuerzas (con tiempos) | `python_mp/barnes_hut.py` | `recalcular_aceleraciones` |
| Energía | `python_mp/barnes_hut.py` | `Simulacion.energia_total` |
| Resultados en el orden del archivo | `python_mp/barnes_hut.py` | `Simulacion.en_orden_del_archivo` |
| Tiempos, resumen y CSV | `python_mp/medicion.py` | `TiemposPorFase`, `imprimir_resumen`, `agregar_fila_csv` |

## MPI (`mpi/`)

### Lo que se puede pedir modificar en vivo

| Concepto | Archivo | Función / constante |
|---|---|---|
| **Criterio de apertura θ** (para fuerzas y para el árbol esencial) | `mpi/criterio.h` | `celda_suficientemente_lejana` |
| **Estrategia de particionado** | `mpi/particion.c` | `calcular_cortes` (y `--particion`) |
| Peso de cada partícula al particionar | `mpi/particion.c` | `peso` |
| Muestras por proceso para los cortes | `mpi/particion.c` | `MUESTRAS_POR_PROCESO` |
| Particionado por defecto | `mpi/configuracion.c` | `.particion` en `leer_configuracion` |

### Particionado y reparto de partículas

| Concepto | Archivo | Función |
|---|---|---|
| Cubo raíz global (`MPI_Allreduce` de mínimos y máximos) | `mpi/particion.c` | `calcular_cubo_raiz_global` |
| Códigos Morton (grueso y fino) | `mpi/morton.c` | `codigo_morton`, `rebanadas`, `octante_en_nivel` |
| Muestras locales a igual peso | `mpi/particion.c` | `tomar_muestras` |
| Cortes de la curva (`MPI_Allgather` de muestras) | `mpi/particion.c` | `calcular_cortes` |
| Envío de cada partícula a su dueño (`MPI_Alltoall` + `MPI_Alltoallv`) | `mpi/particion.c` | `intercambiar_particulas` |
| Todo lo anterior junto | `mpi/particion.c` | `repartir_particulas` |

### Árbol local y árbol esencial

| Concepto | Archivo | Función |
|---|---|---|
| Nodo (con hojas vacías, normales y resumidas) | `mpi/arbol.h` | `Nodo`, `Arbol` |
| Construcción del árbol local por Morton | `mpi/arbol.c` | `construir_arbol_local`, `construir_nodo` |
| Caja del dominio de cada proceso (`MPI_Allgather`) | `mpi/esencial.c` | `publicar_cajas` |
| Extraer lo que necesita otro proceso | `mpi/esencial.c` | `extraer_arbol_podado` |
| Enviar un bloque distinto a cada proceso | `mpi/esencial.c` | `enviar_a_todos` |
| Intercambio completo de árboles esenciales | `mpi/esencial.c` | `intercambiar_arboles_esenciales` |

### Fuerzas, paso y medición

| Concepto | Archivo | Función |
|---|---|---|
| Recorrido (sirve para el árbol local y los recibidos) | `mpi/fuerzas.c` | `recorrer_arbol` |
| Fuerzas sobre las partículas locales | `mpi/fuerzas.c` | `calcular_aceleraciones` |
| Energía (`MPI_Allreduce` de las sumas locales) | `mpi/barnes_hut.c` | `energia_total` |
| Paso leapfrog y barrera de la foto congelada | `mpi/barnes_hut.c` | `avanzar_un_paso`, `recalcular_aceleraciones` |
| Lectura y reparto inicial (`MPI_Bcast` + `MPI_Scatterv`) | `mpi/entrada_salida.c` | `leer_y_repartir` |
| Escritura en el orden del archivo (`MPI_Gatherv`) | `mpi/entrada_salida.c` | `reunir_en_raiz`, `escribir_*_globales` |
| Tiempos del proceso más lento y desbalance | `mpi/medicion.c` | `reunir_tiempos` |
| Partículas por proceso y tamaño del árbol esencial | `mpi/barnes_hut.c` | `imprimir_reparto` |

## CUDA (`cuda/barnes_hut_colab.ipynb`)

Todo está en el notebook. Las celdas `%%writefile` escriben `ajustes.cuh` y `barnes_hut.cu`, que se compilan dentro de Colab.

### Lo que se puede pedir modificar en vivo (celda 4: `ajustes.cuh`)

| Concepto | Dónde |
|---|---|
| **Criterio de apertura θ** | `celda_suficientemente_lejana` |
| **Asignación de partículas a warps** | `particula_del_hilo` |
| Votación en el warp (`__all_sync`) | `#define VOTAR_EN_WARP` |
| N, pasos, θ, ε, Δt, distribución, semilla, hilos por bloque | celda 2: parámetros |

### Código CUDA (celda 5: `barnes_hut.cu`)

| Concepto | Función |
|---|---|
| Partículas y árbol en la GPU | `Particulas`, `Arbol` |
| Revisar errores de CUDA | `REVISAR` |
| Cubo raíz (`thrust::transform_reduce`) | `ordenar_por_morton`, `CajaDeUnaParticula`, `UnirCajas` |
| Códigos Morton | `calcular_codigos`, `rebanada`, `intercalar_bits` |
| Radix sort (`thrust::sort_by_key`) y reacomodo | `ordenar_por_morton`, `reacomodar` |
| Construcción nivel por nivel | `construir_arbol`, `marcar_inicios`, `crear_nodos`, `asignar_particulas`, `actualizar_division` |
| Masas y centros de masa (sumas acumuladas en double) | `preparar_sumas`, `calcular_masas` |
| Enlaces para recorrer sin recursión | `enlazar_siguientes` |
| Ampliar el arreglo de nodos | `asegurar_capacidad` |
| Recorrido sin pila, un hilo por partícula | `recorrer_arbol` |
| Interacción con suavizado (`rsqrtf`) | `sumar_atraccion` |
| Eficiencia de warps (`__shfl_xor_sync`) | final de `recorrer_arbol` |
| Energía (suma en double) | `energia_total` |
| Patada y deriva | `media_patada`, `deriva` |
| Tiempos por fase con `cudaEvent` | `avanzar_un_paso`, `recalcular_aceleraciones` |
| Fila del CSV común | `agregar_fila_csv` |

### Celdas de Python del notebook

| Concepto | Celda |
|---|---|
| Generador de partículas (copia de `comun/generar_particulas.py`) y comprobación con md5 | 3 |
| Compilación (`nvcc -O3 -arch=sm_75 -lineinfo`) | 6 |
| Suma directa y energía exacta (copia de `comun/referencia_directa.py`) | 8 |
| `compute-sanitizer` memcheck y racecheck | 9 |
| Mediciones (mediana de 3 corridas) | 10 |
| Tabla y gráficas | 11 |
| Resumen para pegar | 12 |

## Mediciones, gráficas y demostración

| Concepto | Archivo | Función / variable |
|---|---|---|
| Medición completa (3 versiones, 1 a 16 trabajadores, 3 repeticiones) | `scripts/medir.sh` | variables `N`, `PASOS`, `REPETICIONES`, `TRABAJADORES`, `DISTRIBUCIONES`, `CSV` |
| Opciones de `mpirun` según el número de procesos | `scripts/medir.sh` | `opciones_mpirun` |
| Python con N reducido si un paso pasa de 30 s | `scripts/medir.sh` | `LIMITE_PYTHON_MS`, `N_PYTHON_REDUCIDO` |
| Error de fuerzas de cada versión (N = 2000) | `scripts/medir.sh` → `resultados/errores_fuerzas.csv` | — |
| Aceleración y eficiencia frente a trabajadores | `comun/graficas.py` | `graficar_escalado` |
| Desglose por fase | `comun/graficas.py` | `graficar_fases`, `graficar_cuda` |
| Tabla: mejor tiempo de cada versión junto a su error | `comun/graficas.py` → `resultados/resumen_mediciones.md` | `tabla_resumen` |
| Comandos para la demostración | `docs/guia-demo.md` | — |
