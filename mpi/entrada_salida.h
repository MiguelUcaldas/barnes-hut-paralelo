#ifndef ENTRADA_SALIDA_H
#define ENTRADA_SALIDA_H

#include <stdio.h>

#include "particulas.h"

/* El proceso 0 lee el archivo y reparte bloques iguales de filas. En el
 * primer cálculo de fuerzas se vuelven a repartir por la curva de Morton.
 * Devuelve las partículas de este proceso y, en `total`, el N global. */
ParticulasLocales leer_y_repartir(const char *ruta, int *total);

/* Reúnen las partículas en el proceso 0 y escriben en el orden del archivo
 * de entrada, que es el que espera verificar.py. */
void escribir_aceleraciones_globales(const char *ruta, const ParticulasLocales *particulas, int total);
void escribir_estado_global(const char *ruta, const ParticulasLocales *particulas, int total);

/* Trayectoria para animar con comun/visualizar.py. El formato es el mismo de
 * la versión OpenMP (ver c_openmp/trayectoria.h).
 *
 * Las dos funciones son colectivas: las llaman todos los procesos. Solo el 0
 * tiene el archivo abierto; en los demás, abrir_trayectoria devuelve NULL. */
FILE *abrir_trayectoria(const char *ruta, const ParticulasLocales *particulas, int total);
void escribir_cuadro(FILE *archivo, int paso, const ParticulasLocales *particulas, int total);

#endif
