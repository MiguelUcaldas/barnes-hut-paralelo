#ifndef COMUN_CUH
#define COMUN_CUH

#include <cstdio>
#include <cstdlib>

#include <cuda_runtime.h>

/* Hilos por bloque en todos los kernels. Múltiplo de 32 (un warp): así cada
 * warp está completo y la votación del recorrido (__any_sync) siempre tiene
 * los 32 hilos. */
#define HILOS_POR_BLOQUE 256

struct Vector3 {
    double x, y, z;
};

/* Bloques necesarios para que haya un hilo por elemento. */
static inline int bloques_para(int cantidad)
{
    return (cantidad + HILOS_POR_BLOQUE - 1) / HILOS_POR_BLOQUE;
}

/* Toda llamada a CUDA devuelve un código de error. Si algo falla no hay forma
 * razonable de seguir: se dice qué llamada falló, dónde, y se termina. */
static inline void revisar_cuda(cudaError_t error, const char *llamada, const char *archivo, int linea)
{
    if (error != cudaSuccess) {
        fprintf(stderr, "Error de CUDA en %s:%d\n  %s\n  %s\n", archivo, linea, llamada, cudaGetErrorString(error));
        exit(1);
    }
}
#define REVISAR(llamada) revisar_cuda((llamada), #llamada, __FILE__, __LINE__)

/* Un kernel no devuelve error al lanzarse: hay que preguntarlo después. */
#define REVISAR_KERNEL() REVISAR(cudaGetLastError())

template <typename T>
static inline T *reservar_en_gpu(size_t cantidad)
{
    T *memoria = nullptr;
    REVISAR(cudaMalloc(&memoria, cantidad * sizeof(T)));
    return memoria;
}

template <typename T>
static inline T *reservar_en_host(size_t cantidad)
{
    T *memoria = static_cast<T *>(calloc(cantidad, sizeof(T)));
    if (memoria == nullptr) {
        fprintf(stderr, "Error: no hay memoria para %zu elementos de %zu bytes\n", cantidad, sizeof(T));
        exit(1);
    }
    return memoria;
}

#endif
