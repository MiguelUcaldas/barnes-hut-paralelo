#include "morton.cuh"

#include <cmath>

#include <thrust/execution_policy.h>
#include <thrust/sequence.h>
#include <thrust/sort.h>
#include <thrust/transform_reduce.h>

OrdenMorton crear_orden_morton(int num_particulas)
{
    OrdenMorton orden;
    orden.codigos = reservar_en_gpu<uint64_t>(num_particulas);
    orden.nuevo_orden = reservar_en_gpu<int>(num_particulas);
    orden.auxiliar = crear_particulas_en_gpu(num_particulas);
    return orden;
}

void liberar_orden_morton(OrdenMorton *orden)
{
    REVISAR(cudaFree(orden->codigos));
    REVISAR(cudaFree(orden->nuevo_orden));
    liberar_particulas_en_gpu(&orden->auxiliar);
}

/* ---------- Cubo raíz: reducción de mínimos y máximos en la GPU ---------- */

struct Caja {
    double min_x, min_y, min_z;
    double max_x, max_y, max_z;
};

/* Cada partícula es una caja de tamaño cero... */
struct CajaDeUnPunto {
    __host__ __device__ Caja operator()(const Vector3 &p) const
    {
        return Caja{p.x, p.y, p.z, p.x, p.y, p.z};
    }
};

/* ...y dos cajas se unen tomando el mínimo de los mínimos y el máximo de los
 * máximos. Thrust hace la reducción en árbol: cada bloque reduce su parte y
 * luego se combinan los resultados, sin variables compartidas ni atómicos. */
struct UnirCajas {
    __host__ __device__ Caja operator()(const Caja &a, const Caja &b) const
    {
        return Caja{fmin(a.min_x, b.min_x), fmin(a.min_y, b.min_y), fmin(a.min_z, b.min_z),
                    fmax(a.max_x, b.max_x), fmax(a.max_y, b.max_y), fmax(a.max_z, b.max_z)};
    }
};

/* El cubo más pequeño que contiene todas las partículas. */
void calcular_cubo_raiz(const Particulas *particulas, Vector3 *centro, double *mitad_lado)
{
    const Caja vacia = {INFINITY, INFINITY, INFINITY, -INFINITY, -INFINITY, -INFINITY};
    Caja caja = thrust::transform_reduce(thrust::device, particulas->posiciones,
                                         particulas->posiciones + particulas->cantidad,
                                         CajaDeUnPunto(), vacia, UnirCajas());

    *centro = Vector3{(caja.min_x + caja.max_x) / 2, (caja.min_y + caja.max_y) / 2, (caja.min_z + caja.max_z) / 2};
    *mitad_lado = fmax(caja.max_x - caja.min_x, fmax(caja.max_y - caja.min_y, caja.max_z - caja.min_z)) / 2;
}

/* ---------- Códigos Morton ---------- */

/* Rebanada (de 0 a 2^21 - 1) en la que cae la coordenada dentro del cubo. */
static __device__ uint32_t rebanada(double coordenada, double esquina, double escala)
{
    double posicion = (coordenada - esquina) * escala;
    uint32_t ultima = (1u << BITS_POR_EJE) - 1;
    /* La partícula que está justo en el borde superior daría 2^21. */
    return posicion >= ultima ? ultima : (uint32_t)posicion;
}

/* Intercala los bits: ... z1 y1 x1 z0 y0 x0. Cada grupo de tres bits es un
 * octante, empezando por la raíz en los bits más altos. El orden x, y, z
 * coincide con el número de hijo: bit 0 = x, bit 1 = y, bit 2 = z. */
static __device__ uint64_t intercalar_bits(uint32_t x, uint32_t y, uint32_t z)
{
    uint64_t codigo = 0;
    for (int b = 0; b < BITS_POR_EJE; b++) {
        codigo |= (uint64_t)((x >> b) & 1) << (3 * b);
        codigo |= (uint64_t)((y >> b) & 1) << (3 * b + 1);
        codigo |= (uint64_t)((z >> b) & 1) << (3 * b + 2);
    }
    return codigo;
}

/* Un hilo por partícula: cada uno escribe solo su posición i. */
static __global__ void calcular_codigos(const Vector3 *posiciones, int n, Vector3 esquina, double escala,
                                        uint64_t *codigos)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    Vector3 p = posiciones[i];
    codigos[i] = intercalar_bits(rebanada(p.x, esquina.x, escala),
                                 rebanada(p.y, esquina.y, escala),
                                 rebanada(p.z, esquina.z, escala));
}

/* ---------- Reacomodar las partículas ---------- */

/* La partícula que queda en la posición i es la que estaba en nuevo_orden[i].
 * Es una lectura dispersa (gather) y una escritura contigua: cada hilo
 * escribe solo su i, así que no hay carreras.
 * Las aceleraciones y los potenciales no se copian: el cálculo de fuerzas que
 * viene después los sobrescribe todos. */
static __global__ void reordenar(const int *nuevo_orden, int n, Particulas origen, Particulas destino)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) {
        return;
    }
    int desde = nuevo_orden[i];
    destino.posiciones[i] = origen.posiciones[desde];
    destino.velocidades[i] = origen.velocidades[desde];
    destino.masas[i] = origen.masas[desde];
    destino.identificadores[i] = origen.identificadores[desde];
}

void ordenar_por_morton(Particulas *particulas, Vector3 centro, double mitad_lado, OrdenMorton *orden)
{
    int n = particulas->cantidad;
    Vector3 esquina = {centro.x - mitad_lado, centro.y - mitad_lado, centro.z - mitad_lado};
    /* Si todas las partículas están en el mismo punto, el cubo mide 0. */
    double escala = mitad_lado > 0.0 ? (1u << BITS_POR_EJE) / (2.0 * mitad_lado) : 0.0;

    calcular_codigos<<<bloques_para(n), HILOS_POR_BLOQUE>>>(particulas->posiciones, n, esquina, escala,
                                                             orden->codigos);
    REVISAR_KERNEL();

    /* nuevo_orden = 0, 1, ..., n-1 y se ordena junto con los códigos. Thrust
     * usa radix sort, que es estable: dos partículas con el mismo código
     * conservan su orden anterior, así que el resultado es reproducible. */
    thrust::sequence(thrust::device, orden->nuevo_orden, orden->nuevo_orden + n);
    thrust::sort_by_key(thrust::device, orden->codigos, orden->codigos + n, orden->nuevo_orden);

    reordenar<<<bloques_para(n), HILOS_POR_BLOQUE>>>(orden->nuevo_orden, n, *particulas, orden->auxiliar);
    REVISAR_KERNEL();

    /* Se intercambian los punteros en vez de copiar de vuelta. */
    Particulas intercambio = *particulas;
    *particulas = orden->auxiliar;
    orden->auxiliar = intercambio;
}
