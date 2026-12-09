#include "trayectoria.h"

#include <stdint.h>
#include <stdlib.h>

#include "memoria.h"

static void escribir_o_morir(const void *datos, size_t tamano, size_t cantidad, FILE *archivo)
{
    if (fwrite(datos, tamano, cantidad, archivo) != cantidad) {
        fprintf(stderr, "Error: no se pudo escribir la trayectoria (¿disco lleno?)\n");
        exit(1);
    }
}

Trayectoria abrir_trayectoria(const char *ruta, const Particulas *particulas)
{
    Trayectoria trayectoria;
    trayectoria.archivo = fopen(ruta, "wb");
    if (trayectoria.archivo == NULL) {
        fprintf(stderr, "Error: no se pudo abrir %s\n", ruta);
        exit(1);
    }
    trayectoria.cantidad = particulas->cantidad;
    trayectoria.cuadro = reservar_memoria(3 * (size_t)particulas->cantidad, sizeof(float));

    /* Las masas se guardan en el orden del archivo de entrada. */
    float *masas = reservar_memoria(particulas->cantidad, sizeof(float));
    for (int i = 0; i < particulas->cantidad; i++) {
        masas[particulas->identificadores[i]] = (float)particulas->masas[i];
    }
    int32_t cantidad = particulas->cantidad;
    escribir_o_morir("BHT1", 1, 4, trayectoria.archivo);
    escribir_o_morir(&cantidad, sizeof cantidad, 1, trayectoria.archivo);
    escribir_o_morir(masas, sizeof(float), particulas->cantidad, trayectoria.archivo);
    free(masas);
    return trayectoria;
}

void escribir_cuadro(Trayectoria *trayectoria, int paso, const Particulas *particulas)
{
    /* identificadores[i] es la fila del archivo de la partícula que hoy está
     * en la posición i: así cada una cae siempre en el mismo lugar del cuadro. */
    for (int i = 0; i < particulas->cantidad; i++) {
        float *destino = &trayectoria->cuadro[3 * (size_t)particulas->identificadores[i]];
        destino[0] = (float)particulas->posiciones[i].x;
        destino[1] = (float)particulas->posiciones[i].y;
        destino[2] = (float)particulas->posiciones[i].z;
    }
    int32_t numero_de_paso = paso;
    escribir_o_morir(&numero_de_paso, sizeof numero_de_paso, 1, trayectoria->archivo);
    escribir_o_morir(trayectoria->cuadro, sizeof(float), 3 * (size_t)trayectoria->cantidad, trayectoria->archivo);
}

void cerrar_trayectoria(Trayectoria *trayectoria)
{
    fclose(trayectoria->archivo);
    free(trayectoria->cuadro);
}
