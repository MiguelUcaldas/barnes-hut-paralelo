#ifndef MORTON_CUH
#define MORTON_CUH

#include <cstdint>

#include "particulas.cuh"

/* 21 bits por eje: 63 bits en total, caben en un entero de 64. El cubo raíz
 * se divide en 2^21 rebanadas por eje, así que el árbol tiene a lo sumo 21
 * niveles por debajo de la raíz. */
#define BITS_POR_EJE 21

/* Memoria de trabajo del ordenamiento, en la GPU; se reserva una vez. */
struct OrdenMorton {
    uint64_t *codigos;      /* después de ordenar: codigos[i] es el de la partícula i */
    int *nuevo_orden;       /* la partícula que queda en i es la que estaba en nuevo_orden[i] */
    Particulas auxiliar;    /* destino del reacomodo */
};

OrdenMorton crear_orden_morton(int num_particulas);
void liberar_orden_morton(OrdenMorton *orden);

void calcular_cubo_raiz(const Particulas *particulas, Vector3 *centro, double *mitad_lado);
void ordenar_por_morton(Particulas *particulas, Vector3 centro, double mitad_lado, OrdenMorton *orden);

#endif
