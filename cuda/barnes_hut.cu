/* Simulación de N cuerpos con Barnes-Hut en CUDA.
 *
 * Todo el estado vive en la GPU; la CPU solo lanza kernels, lee y escribe
 * archivos. Cada paso es un leapfrog patada-deriva-patada:
 *   1. v ← v + a·Δt/2
 *   2. x ← x + v·Δt
 *   3. ordenar por Morton, reconstruir el árbol y recalcular a
 *   4. v ← v + a·Δt/2
 *
 * Uso: bin/barnes_hut --entrada datos/uniforme_2000.txt --recorrido warp
 */

#include <cstdio>

#include "arbol.cuh"
#include "configuracion.cuh"
#include "fuerzas.cuh"
#include "medicion.cuh"
#include "morton.cuh"
#include "particulas.cuh"

/* Todo lo que se reutiliza de un paso al siguiente. */
struct Simulacion {
    Particulas particulas;   /* en la GPU */
    Arbol arbol;
    OrdenMorton orden;
    Cronometro fase;
    Cronometro paso;
};

/* Un hilo por partícula; cada uno escribe solo la suya. */
static __global__ void media_patada(Particulas particulas, double dt)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= particulas.cantidad) {
        return;
    }
    particulas.velocidades[i].x += particulas.aceleraciones[i].x * dt / 2;
    particulas.velocidades[i].y += particulas.aceleraciones[i].y * dt / 2;
    particulas.velocidades[i].z += particulas.aceleraciones[i].z * dt / 2;
}

static __global__ void deriva(Particulas particulas, double dt)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= particulas.cantidad) {
        return;
    }
    particulas.posiciones[i].x += particulas.velocidades[i].x * dt;
    particulas.posiciones[i].y += particulas.velocidades[i].y * dt;
    particulas.posiciones[i].z += particulas.velocidades[i].z * dt;
}

/* Paso 3 del leapfrog: "foto congelada" de las posiciones actuales. Los
 * kernels de una misma cola se ejecutan en orden: el árbol no se arma hasta
 * que el orden esté listo, y las fuerzas no se calculan hasta que el árbol
 * esté completo. */
static void recalcular_aceleraciones(Simulacion *sim, const Configuracion *config, TiemposPorFase *tiempos)
{
    Vector3 centro;
    double mitad_lado;

    iniciar(&sim->fase);
    calcular_cubo_raiz(&sim->particulas, &centro, &mitad_lado);
    tiempos->construccion += detener(&sim->fase);

    iniciar(&sim->fase);
    ordenar_por_morton(&sim->particulas, centro, mitad_lado, &sim->orden);
    tiempos->ordenamiento += detener(&sim->fase);

    iniciar(&sim->fase);
    construir_arbol(&sim->arbol, &sim->particulas, sim->orden.codigos, centro, mitad_lado);
    tiempos->construccion += detener(&sim->fase);

    iniciar(&sim->fase);
    tiempos->interacciones = calcular_aceleraciones(&sim->arbol, &sim->particulas, config->theta, config->epsilon,
                                                    config->recorrido);
    tiempos->fuerzas += detener(&sim->fase);
}

static void integrar(Simulacion *sim, double dt, bool con_deriva)
{
    int bloques = bloques_para(sim->particulas.cantidad);
    media_patada<<<bloques, HILOS_POR_BLOQUE>>>(sim->particulas, dt);
    REVISAR_KERNEL();
    if (con_deriva) {
        deriva<<<bloques, HILOS_POR_BLOQUE>>>(sim->particulas, dt);
        REVISAR_KERNEL();
    }
}

static TiemposPorFase avanzar_un_paso(Simulacion *sim, const Configuracion *config)
{
    TiemposPorFase tiempos = {};
    iniciar(&sim->paso);

    iniciar(&sim->fase);
    integrar(sim, config->dt, true);
    tiempos.integracion = detener(&sim->fase);

    recalcular_aceleraciones(sim, config, &tiempos);

    iniciar(&sim->fase);
    integrar(sim, config->dt, false);
    tiempos.integracion += detener(&sim->fase);

    tiempos.total = detener(&sim->paso);
    return tiempos;
}

/* Copia el estado de la GPU al host y lo escribe en el orden del archivo. */
static void guardar(const Simulacion *sim, const char *ruta, bool solo_aceleraciones)
{
    Particulas en_host = crear_particulas_en_host(sim->particulas.cantidad);
    copiar_particulas(&en_host, &sim->particulas, cudaMemcpyDeviceToHost);
    if (solo_aceleraciones) {
        escribir_aceleraciones(ruta, &en_host);
    } else {
        escribir_particulas(ruta, &en_host);
    }
    liberar_particulas_en_host(&en_host);
}

int main(int argc, char **argv)
{
    Configuracion config = leer_configuracion(argc, argv);

    Particulas leidas = leer_particulas(config.entrada);
    int n = leidas.cantidad;

    Simulacion sim;
    sim.particulas = crear_particulas_en_gpu(n);
    copiar_particulas(&sim.particulas, &leidas, cudaMemcpyHostToDevice);
    liberar_particulas_en_host(&leidas);
    sim.arbol = crear_arbol(n);
    sim.orden = crear_orden_morton(n);
    sim.fase = crear_cronometro();
    sim.paso = crear_cronometro();

    char version[64];
    snprintf(version, sizeof version, "cuda_%s", nombre_del_recorrido(config.recorrido));
    imprimir_entorno(version, &config, n);

    /* La primera media patada necesita las aceleraciones del estado inicial.
     * Este primer cálculo también "calienta" la GPU (carga de los kernels,
     * memoria temporal de thrust) y por eso no se cuenta en los pasos. */
    TiemposPorFase tiempos_iniciales = {};
    recalcular_aceleraciones(&sim, &config, &tiempos_iniciales);
    printf("Cálculo inicial de fuerzas: %.3f s (%d nodos, %d niveles)\n\n",
           tiempos_iniciales.construccion + tiempos_iniciales.ordenamiento + tiempos_iniciales.fuerzas,
           sim.arbol.num_nodos, sim.arbol.num_niveles);
    if (config.guardar_aceleraciones != nullptr) {
        guardar(&sim, config.guardar_aceleraciones, true);
    }
    double energia_inicial = energia_total(&sim.particulas);

    TiemposPorFase acumulado = {};
    imprimir_encabezado_pasos();
    for (int paso = 1; paso <= config.pasos; paso++) {
        TiemposPorFase tiempos = avanzar_un_paso(&sim, &config);
        sumar_tiempos(&acumulado, tiempos);
        imprimir_paso(paso, tiempos, sim.arbol.num_nodos);
        if (config.cada_energia > 0 && paso % config.cada_energia == 0) {
            imprimir_energia(paso, energia_total(&sim.particulas), energia_inicial);
        }
    }

    double energia_final = energia_total(&sim.particulas);
    imprimir_resumen(acumulado, config.pasos, energia_inicial, energia_final);
    printf("  árbol del último paso: %d nodos en %d niveles\n", sim.arbol.num_nodos, sim.arbol.num_niveles);
    agregar_fila_csv(&config, version, n, acumulado, energia_inicial, energia_final);

    if (config.guardar_final != nullptr) {
        guardar(&sim, config.guardar_final, false);
    }
    liberar_cronometro(&sim.fase);
    liberar_cronometro(&sim.paso);
    liberar_orden_morton(&sim.orden);
    liberar_arbol(&sim.arbol);
    liberar_particulas_en_gpu(&sim.particulas);
    return 0;
}
