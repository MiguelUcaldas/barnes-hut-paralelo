#ifndef FUERZAS_CUH
#define FUERZAS_CUH

#include "arbol.cuh"
#include "configuracion.cuh"
#include "particulas.cuh"

/* Calcula aceleraciones y potenciales de todas las partículas. Devuelve las
 * interacciones promedio por partícula (celdas aproximadas + partículas). */
double calcular_aceleraciones(const Arbol *arbol, Particulas *particulas, double theta, double epsilon,
                              Recorrido recorrido);

/* E = K + U, con los potenciales que dejó el último calcular_aceleraciones. */
double energia_total(const Particulas *particulas);

#endif
