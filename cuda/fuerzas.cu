#include "fuerzas.cuh"

#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform_reduce.h>

/* Todos los hilos de un warp; la máscara de __any_sync. */
#define WARP_COMPLETO 0xffffffffu

/* Total de interacciones del último cálculo, sumado por todos los hilos. */
__device__ unsigned long long interacciones_totales;

struct Acumulado {
    Vector3 aceleracion;
    double potencial;
    int interacciones;
};

/* CRITERIO DE APERTURA: aquí se decide si una celda se abre o se trata como
 * una sola partícula en su centro de masa.
 * Enunciado: tamaño / distancia < θ. Se compara con cuadrados para no sacar
 * una raíz por cada celda visitada. Con θ = 0 nunca se cumple y el cálculo
 * baja hasta las hojas: es la suma directa. */
static __device__ bool celda_suficientemente_lejana(const Nodo &nodo, double distancia2, double theta)
{
    double tamano = 2.0 * nodo.mitad_lado;
    return tamano * tamano < theta * theta * distancia2;
}

/* ASIGNACIÓN DE PARTÍCULAS A HILOS (y por lo tanto a warps): el hilo h
 * calcula la partícula que devuelve esta función.
 * Las partículas están en orden de Morton, así que con h → h los 32 hilos de
 * un warp tienen 32 partículas vecinas en el espacio: recorren casi los
 * mismos nodos y la votación del warp abre pocas celdas de más.
 * Tiene que ser una permutación de 0 .. n-1 (cada partícula, un solo hilo).
 * Ejemplo de una asignación mala, para comparar: intercalar los warps,
 *     return (h % 32) * (n / 32) + h / 32;   (solo si n es múltiplo de 32) */
static __device__ int particula_de_hilo(int hilo, int n)
{
    (void)n;
    return hilo;
}

/* Atracción de una masa puntual (partícula o celda) sobre la posición dada,
 * con suavizado: a = m d / (|d|² + ε²)^(3/2) y φ = -m / √(|d|² + ε²). */
static __device__ void sumar_atraccion(Vector3 posicion, Vector3 fuente, double masa, double epsilon2,
                                       Acumulado &acumulado)
{
    double dx = fuente.x - posicion.x;
    double dy = fuente.y - posicion.y;
    double dz = fuente.z - posicion.z;
    double distancia2 = dx * dx + dy * dy + dz * dz + epsilon2;
    double inversa = rsqrt(distancia2);
    double inversa3 = inversa * inversa * inversa;

    acumulado.aceleracion.x += masa * inversa3 * dx;
    acumulado.aceleracion.y += masa * inversa3 * dy;
    acumulado.aceleracion.z += masa * inversa3 * dz;
    acumulado.potencial -= masa * inversa;
    acumulado.interacciones++;
}

/* RECORRIDO SIN RECURSIÓN. Un hilo por partícula.
 *
 * En lugar de recursión o de una pila, cada nodo sabe cuál es el siguiente
 * (ver Nodo::siguiente). Desde un nodo solo hay dos movimientos:
 *   - abrirlo: bajar a su primer hijo;
 *   - terminarlo (se aproxima o es hoja): saltar a `siguiente`.
 * El recorrido acaba al llegar a FIN_DEL_RECORRIDO.
 *
 * DIVERGENCIA. Los 32 hilos de un warp ejecutan la misma instrucción. Si un
 * hilo quiere abrir un nodo y otro no, los dos caminos se ejecutan uno tras
 * otro (divergencia) y los hilos se separan cada vez más.
 * Con votar_por_warp, el warp abre el nodo si ALGUNO de sus hilos lo
 * necesita (__any_sync). Así los 32 hilos están siempre en el mismo nodo:
 * no hay divergencia y cada nodo se lee una sola vez para todo el warp. A
 * cambio, algunos hilos abren celdas que podrían haber aproximado: hacen más
 * interacciones (más precisas), pero el warp termina antes.
 *
 * Los hilos que sobran en el último warp (hilo >= n) no pueden salirse: la
 * votación necesita a los 32. Recorren con la última partícula y no
 * escriben nada. */
static __global__ void recorrer_arbol(const Nodo *__restrict__ nodos, const Vector3 *__restrict__ posiciones,
                                      const double *__restrict__ masas, int n, double theta, double epsilon2,
                                      bool votar_por_warp, Vector3 *aceleraciones, double *potenciales)
{
    int hilo = blockIdx.x * blockDim.x + threadIdx.x;
    bool activo = hilo < n;
    int i = activo ? particula_de_hilo(hilo, n) : n - 1;
    Vector3 posicion = posiciones[i];
    Acumulado acumulado = {{0.0, 0.0, 0.0}, 0.0, 0};

    int indice = 0;
    while (indice != FIN_DEL_RECORRIDO) {
        const Nodo &nodo = nodos[indice];
        bool es_hoja = nodo.primer_hijo == SIN_HIJOS;

        bool abrir = false;
        if (!es_hoja) {
            double dx = nodo.centro_de_masa.x - posicion.x;
            double dy = nodo.centro_de_masa.y - posicion.y;
            double dz = nodo.centro_de_masa.z - posicion.z;
            abrir = !celda_suficientemente_lejana(nodo, dx * dx + dy * dy + dz * dz, theta);
        }
        if (votar_por_warp) {
            abrir = __any_sync(WARP_COMPLETO, abrir);
        }

        if (abrir) {
            indice = nodo.primer_hijo;
            continue;
        }
        if (es_hoja) {
            /* Interacción exacta con su partícula (o sus partículas, si
             * tienen el mismo código Morton), saltándose a sí misma. */
            int ultima = nodo.primera_particula + nodo.num_particulas;
            for (int j = nodo.primera_particula; j < ultima; j++) {
                if (j != i) {
                    sumar_atraccion(posicion, posiciones[j], masas[j], epsilon2, acumulado);
                }
            }
        } else {
            sumar_atraccion(posicion, nodo.centro_de_masa, nodo.masa, epsilon2, acumulado);
        }
        indice = nodo.siguiente;
    }

    /* Cada hilo escribe solo en su partícula i: no hay carreras. El total de
     * interacciones sí es compartido, por eso el atomicAdd. */
    if (activo) {
        aceleraciones[i] = acumulado.aceleracion;
        potenciales[i] = acumulado.potencial;
        atomicAdd(&interacciones_totales, (unsigned long long)acumulado.interacciones);
    }
}

double calcular_aceleraciones(const Arbol *arbol, Particulas *particulas, double theta, double epsilon,
                              Recorrido recorrido)
{
    int n = particulas->cantidad;
    unsigned long long cero = 0, total = 0;
    REVISAR(cudaMemcpyToSymbol(interacciones_totales, &cero, sizeof cero));

    recorrer_arbol<<<bloques_para(n), HILOS_POR_BLOQUE>>>(
        arbol->nodos, particulas->posiciones, particulas->masas, n, theta, epsilon * epsilon,
        recorrido == RECORRIDO_WARP, particulas->aceleraciones, particulas->potenciales);
    REVISAR_KERNEL();

    REVISAR(cudaMemcpyFromSymbol(&total, interacciones_totales, sizeof total));
    return (double)total / n;
}

/* Energía de la partícula i: ½ m v² + ½ m φ. El ½ de la potencial es porque
 * cada par (i, j) aparece en φ_i y en φ_j. */
struct EnergiaDeParticula {
    const Vector3 *velocidades;
    const double *masas;
    const double *potenciales;

    __host__ __device__ double operator()(int i) const
    {
        Vector3 v = velocidades[i];
        return 0.5 * masas[i] * (v.x * v.x + v.y * v.y + v.z * v.z) + 0.5 * masas[i] * potenciales[i];
    }
};

double energia_total(const Particulas *particulas)
{
    EnergiaDeParticula energia = {particulas->velocidades, particulas->masas, particulas->potenciales};
    return thrust::transform_reduce(thrust::device, thrust::counting_iterator<int>(0),
                                    thrust::counting_iterator<int>(particulas->cantidad), energia, 0.0,
                                    thrust::plus<double>());
}
