#include "particulas.cuh"

#include <cstdio>
#include <cstdlib>

Particulas crear_particulas_en_host(int cantidad)
{
    Particulas particulas;
    particulas.cantidad = cantidad;
    particulas.posiciones = reservar_en_host<Vector3>(cantidad);
    particulas.velocidades = reservar_en_host<Vector3>(cantidad);
    particulas.aceleraciones = reservar_en_host<Vector3>(cantidad);
    particulas.potenciales = reservar_en_host<double>(cantidad);
    particulas.masas = reservar_en_host<double>(cantidad);
    particulas.identificadores = reservar_en_host<int>(cantidad);
    return particulas;
}

Particulas crear_particulas_en_gpu(int cantidad)
{
    Particulas particulas;
    particulas.cantidad = cantidad;
    particulas.posiciones = reservar_en_gpu<Vector3>(cantidad);
    particulas.velocidades = reservar_en_gpu<Vector3>(cantidad);
    particulas.aceleraciones = reservar_en_gpu<Vector3>(cantidad);
    particulas.potenciales = reservar_en_gpu<double>(cantidad);
    particulas.masas = reservar_en_gpu<double>(cantidad);
    particulas.identificadores = reservar_en_gpu<int>(cantidad);
    return particulas;
}

void liberar_particulas_en_host(Particulas *particulas)
{
    free(particulas->posiciones);
    free(particulas->velocidades);
    free(particulas->aceleraciones);
    free(particulas->potenciales);
    free(particulas->masas);
    free(particulas->identificadores);
}

void liberar_particulas_en_gpu(Particulas *particulas)
{
    REVISAR(cudaFree(particulas->posiciones));
    REVISAR(cudaFree(particulas->velocidades));
    REVISAR(cudaFree(particulas->aceleraciones));
    REVISAR(cudaFree(particulas->potenciales));
    REVISAR(cudaFree(particulas->masas));
    REVISAR(cudaFree(particulas->identificadores));
}

void copiar_particulas(Particulas *destino, const Particulas *origen, cudaMemcpyKind tipo)
{
    size_t n = origen->cantidad;
    REVISAR(cudaMemcpy(destino->posiciones, origen->posiciones, n * sizeof(Vector3), tipo));
    REVISAR(cudaMemcpy(destino->velocidades, origen->velocidades, n * sizeof(Vector3), tipo));
    REVISAR(cudaMemcpy(destino->aceleraciones, origen->aceleraciones, n * sizeof(Vector3), tipo));
    REVISAR(cudaMemcpy(destino->potenciales, origen->potenciales, n * sizeof(double), tipo));
    REVISAR(cudaMemcpy(destino->masas, origen->masas, n * sizeof(double), tipo));
    REVISAR(cudaMemcpy(destino->identificadores, origen->identificadores, n * sizeof(int), tipo));
}

static FILE *abrir_archivo(const char *ruta, const char *modo)
{
    FILE *archivo = fopen(ruta, modo);
    if (archivo == nullptr) {
        fprintf(stderr, "Error: no se pudo abrir %s\n", ruta);
        exit(1);
    }
    return archivo;
}

static bool leer_fila(FILE *archivo, double valores[7])
{
    return fscanf(archivo, "%lf %lf %lf %lf %lf %lf %lf",
                  &valores[0], &valores[1], &valores[2], &valores[3],
                  &valores[4], &valores[5], &valores[6]) == 7;
}

/* Primera pasada: contar filas para reservar la memoria exacta de una vez. */
static int contar_filas(FILE *archivo, const char *ruta)
{
    double valores[7];
    int filas = 0;
    while (leer_fila(archivo, valores)) {
        filas++;
    }
    if (!feof(archivo)) {
        fprintf(stderr, "Error: %s, la fila %d no tiene 7 números\n", ruta, filas + 1);
        exit(1);
    }
    rewind(archivo);
    return filas;
}

Particulas leer_particulas(const char *ruta)
{
    FILE *archivo = abrir_archivo(ruta, "r");
    int cantidad = contar_filas(archivo, ruta);
    if (cantidad == 0) {
        fprintf(stderr, "Error: %s no tiene partículas\n", ruta);
        exit(1);
    }

    Particulas particulas = crear_particulas_en_host(cantidad);
    double valores[7];
    for (int i = 0; i < cantidad; i++) {
        leer_fila(archivo, valores);
        particulas.posiciones[i] = Vector3{valores[0], valores[1], valores[2]};
        particulas.velocidades[i] = Vector3{valores[3], valores[4], valores[5]};
        particulas.masas[i] = valores[6];
        particulas.identificadores[i] = i;
    }
    fclose(archivo);
    return particulas;
}

/* posicion_en_arreglo[fila del archivo] = posición actual en los arreglos.
 * Permite escribir los resultados en el orden del archivo de entrada, que
 * es el que espera verificar.py. */
static int *posiciones_por_fila(const Particulas *particulas)
{
    int *posicion_en_arreglo = reservar_en_host<int>(particulas->cantidad);
    for (int i = 0; i < particulas->cantidad; i++) {
        posicion_en_arreglo[particulas->identificadores[i]] = i;
    }
    return posicion_en_arreglo;
}

/* Mismo formato y precisión que comun/formato.py, para que verificar.py los lea. */
void escribir_particulas(const char *ruta, const Particulas *particulas)
{
    FILE *archivo = abrir_archivo(ruta, "w");
    int *posicion_en_arreglo = posiciones_por_fila(particulas);
    for (int fila = 0; fila < particulas->cantidad; fila++) {
        int i = posicion_en_arreglo[fila];
        Vector3 posicion = particulas->posiciones[i];
        Vector3 velocidad = particulas->velocidades[i];
        fprintf(archivo, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g\n",
                posicion.x, posicion.y, posicion.z,
                velocidad.x, velocidad.y, velocidad.z, particulas->masas[i]);
    }
    free(posicion_en_arreglo);
    fclose(archivo);
}

void escribir_aceleraciones(const char *ruta, const Particulas *particulas)
{
    FILE *archivo = abrir_archivo(ruta, "w");
    int *posicion_en_arreglo = posiciones_por_fila(particulas);
    for (int fila = 0; fila < particulas->cantidad; fila++) {
        Vector3 aceleracion = particulas->aceleraciones[posicion_en_arreglo[fila]];
        fprintf(archivo, "%.10g %.10g %.10g\n", aceleracion.x, aceleracion.y, aceleracion.z);
    }
    free(posicion_en_arreglo);
    fclose(archivo);
}
