#ifndef MORTON_H
#define MORTON_H

#include <stdint.h>

#include "particulas.h"

/* 21 bits por eje: 63 bits en total, caben en un entero de 64 bits. */
#define BITS_POR_EJE 21

/* Cada partícula tiene dos códigos: el grueso (en qué celda del cubo raíz cae)
 * y el fino (en qué parte de esa celda). Juntos permiten 42 niveles de árbol,
 * para separar cúmulos mucho más pequeños que el cubo raíz. */
#define NIVELES_MAXIMOS (2 * BITS_POR_EJE)

/* Códigos Morton de una posición dentro del cubo raíz (esquina inferior y
 * rebanadas por unidad de longitud). */
void codigo_morton(Vector3 posicion, Vector3 esquina, double escala, uint64_t *codigo, uint64_t *codigo_fino);

/* Los tres bits que dicen en qué hijo cae, en un nodo de este nivel: los
 * primeros 21 niveles salen del código grueso y los siguientes del fino. */
int octante_en_nivel(uint64_t codigo, uint64_t codigo_fino, int nivel);

#endif
