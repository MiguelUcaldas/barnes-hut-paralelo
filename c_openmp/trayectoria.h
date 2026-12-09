#ifndef TRAYECTORIA_H
#define TRAYECTORIA_H

#include <stdio.h>

#include "particulas.h"

/* Guarda las posiciones cada cierto número de pasos para poder animarlas
 * después (comun/visualizar.py). Es un archivo binario, porque uno de texto
 * con miles de partículas por cuadro pesaría muchas veces más.
 *
 * Formato (little-endian, float32 e int32):
 *   cabecera:  "BHT1"  int32 N  float32 masa[N]
 *   cuadros:   int32 paso  float32 {x, y, z}[N]     (se repiten hasta el final)
 *
 * Las partículas van en el orden del archivo de entrada, no en el orden de
 * Morton del arreglo, para que la partícula k sea la misma en todos los
 * cuadros. */

typedef struct {
    FILE *archivo;
    float *cuadro;   /* 3N floats, reutilizado en cada escritura */
    int cantidad;
} Trayectoria;

Trayectoria abrir_trayectoria(const char *ruta, const Particulas *particulas);
void escribir_cuadro(Trayectoria *trayectoria, int paso, const Particulas *particulas);
void cerrar_trayectoria(Trayectoria *trayectoria);

#endif
