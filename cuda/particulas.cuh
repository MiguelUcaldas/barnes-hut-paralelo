#ifndef PARTICULAS_CUH
#define PARTICULAS_CUH

#include "comun.cuh"

/* Los mismos arreglos en la CPU (host) o en la GPU, según cómo se crearon.
 *
 * En cada paso las partículas se reacomodan en orden de Morton, así que la
 * posición i del arreglo no es la fila i del archivo: esa está en
 * identificadores[i]. */
struct Particulas {
    int cantidad;
    Vector3 *posiciones;
    Vector3 *velocidades;
    Vector3 *aceleraciones;
    double *potenciales;    /* φ_i = -Σ_j m_j / √(r² + ε²); la energía potencial es ½ Σ m_i φ_i */
    double *masas;
    int *identificadores;   /* fila del archivo de entrada */
};

Particulas crear_particulas_en_host(int cantidad);
Particulas crear_particulas_en_gpu(int cantidad);
void liberar_particulas_en_host(Particulas *particulas);
void liberar_particulas_en_gpu(Particulas *particulas);

/* Copia todos los arreglos; el sentido lo da `tipo` (cudaMemcpyHostToDevice o
 * cudaMemcpyDeviceToHost). */
void copiar_particulas(Particulas *destino, const Particulas *origen, cudaMemcpyKind tipo);

Particulas leer_particulas(const char *ruta);   /* en el host */
void escribir_particulas(const char *ruta, const Particulas *particulas_en_host);
void escribir_aceleraciones(const char *ruta, const Particulas *particulas_en_host);

#endif
