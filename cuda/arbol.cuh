#ifndef ARBOL_CUH
#define ARBOL_CUH

#include <cstdint>

#include "morton.cuh"
#include "particulas.cuh"

#define SIN_HIJOS (-1)
#define FIN_DEL_RECORRIDO (-1)

/* El árbol está APLANADO: es un arreglo de nodos en la GPU y los enlaces son
 * índices, no punteros. Así se puede copiar, recorrer sin recursión y leer
 * desde cualquier hilo.
 *
 * Las partículas están ordenadas por Morton, así que las de cualquier celda
 * ocupan un rango contiguo: primera_particula .. primera_particula +
 * num_particulas - 1. Una hoja tiene 0 o 1 partículas (más solo si tienen el
 * mismo código Morton).
 *
 * `siguiente` es lo que permite recorrer sin pila ni recursión: es el nodo
 * que toca visitar cuando este ya se terminó (porque se aproximó o porque es
 * una hoja). Es el hermano que sigue o, si es el último hijo, el `siguiente`
 * del padre. El de la raíz es FIN_DEL_RECORRIDO. */
struct Nodo {
    Vector3 centro;            /* centro geométrico del cubo */
    double mitad_lado;
    double masa;
    Vector3 centro_de_masa;
    int primer_hijo;           /* los 8 hijos están seguidos desde aquí; SIN_HIJOS si es hoja */
    int siguiente;             /* a dónde ir al terminar con este nodo */
    int primera_particula;
    int num_particulas;
};

struct Arbol {
    Nodo *nodos;                           /* en la GPU; el nodo 0 es la raíz */
    int capacidad;
    int num_nodos;
    int *contador;                         /* en la GPU: siguiente nodo libre */
    /* En el host: los nodos del nivel L son inicio_nivel[L] .. inicio_nivel[L+1] - 1. */
    int inicio_nivel[BITS_POR_EJE + 2];
    int num_niveles;
};

Arbol crear_arbol(int num_particulas);
void construir_arbol(Arbol *arbol, const Particulas *particulas, const uint64_t *codigos,
                     Vector3 centro, double mitad_lado);
void liberar_arbol(Arbol *arbol);

#endif
