#ifndef MORTON_H
#define MORTON_H

#include <stdint.h>

#include "particulas.h"

/* 21 bits por eje: 63 bits en total, caben en un entero de 64. El cubo raíz
 * se divide en 2^21 rebanadas por eje.
 *
 * Con un solo código, dos partículas a menos de 2^-21 del lado del cubo raíz
 * quedarían empatadas y caerían en la misma hoja, que se calcula con suma
 * directa: un cúmulo diminuto (o un cubo raíz agrandado por unas pocas
 * partículas lejanas) convertiría casi todo el cálculo en O(k²). Por eso
 * cada partícula tiene un segundo código del mismo tamaño, el "fino": dice
 * en qué lugar cae dentro de su propia celda de 2^-21. Los dos juntos dan
 * 42 niveles de profundidad. La clave de orden es el par (grueso, fino). */
#define BITS_POR_EJE 21
#define NIVELES_MAXIMOS (2 * BITS_POR_EJE)

typedef struct {
    uint64_t codigo;         /* grueso: niveles 0 a 20 */
    uint64_t codigo_fino;    /* fino: niveles 21 a 41 */
    int indice;
} ParticulaConCodigo;

/* Memoria de trabajo del ordenamiento; se reserva una vez y se reutiliza. */
typedef struct {
    ParticulaConCodigo *pares;
    ParticulaConCodigo *auxiliar_pares;
    int *nuevo_orden;
    uint64_t *codigos;        /* códigos ya ordenados: codigos[i] es el de la partícula i */
    uint64_t *codigos_finos;  /* ídem para el código fino */
    Particulas auxiliar;      /* destino de reordenar_particulas */
} OrdenMorton;

/* Los tres bits que dicen en qué hijo de un nodo de este nivel cae la
 * partícula. La raíz (nivel 0) usa los tres bits más altos del código grueso;
 * del nivel 21 en adelante se sigue con el fino. */
static inline int octante_en_nivel(uint64_t codigo, uint64_t codigo_fino, int nivel)
{
    uint64_t usado = nivel < BITS_POR_EJE ? codigo : codigo_fino;
    int nivel_en_codigo = nivel < BITS_POR_EJE ? nivel : nivel - BITS_POR_EJE;
    return (int)((usado >> (3 * (BITS_POR_EJE - 1 - nivel_en_codigo))) & 7);
}

OrdenMorton crear_orden_morton(int num_particulas);
void liberar_orden_morton(OrdenMorton *orden);

void calcular_cubo_raiz(const Particulas *particulas, Vector3 *centro, double *mitad_lado);
void ordenar_por_morton(Particulas *particulas, Vector3 centro, double mitad_lado, OrdenMorton *orden);

#endif
