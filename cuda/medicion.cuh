#ifndef MEDICION_CUH
#define MEDICION_CUH

#include "comun.cuh"
#include "configuracion.cuh"

/* Segundos por fase, medidos con cudaEvent. En un paso son los de ese paso;
 * en el resumen, la suma de todos los pasos. */
struct TiemposPorFase {
    double construccion;    /* cubo raíz + árbol (de arriba abajo y masas) */
    double ordenamiento;    /* códigos Morton + sort + reacomodo */
    double fuerzas;         /* recorrido del árbol */
    double integracion;     /* patadas y deriva del leapfrog */
    double total;
    double interacciones;   /* promedio por partícula en el recorrido */
};

/* Dos eventos en la cola de la GPU. El tiempo entre ellos es el que tardó la
 * GPU en llegar del primero al segundo; nsys y ncu no están en Colab. */
struct Cronometro {
    cudaEvent_t inicio;
    cudaEvent_t fin;
};

Cronometro crear_cronometro(void);
void liberar_cronometro(Cronometro *cronometro);
void iniciar(Cronometro *cronometro);
double detener(Cronometro *cronometro);   /* segundos desde iniciar */

double error_relativo(double valor, double referencia);
void sumar_tiempos(TiemposPorFase *acumulado, TiemposPorFase paso);

void imprimir_entorno(const char *version, const Configuracion *config, int num_particulas);
void imprimir_encabezado_pasos(void);
void imprimir_paso(int paso, TiemposPorFase tiempos, int nodos);
void imprimir_energia(int paso, double energia, double energia_inicial);
void imprimir_resumen(TiemposPorFase acumulado, int pasos, double energia_inicial, double energia_final);
void agregar_fila_csv(const Configuracion *config, const char *version, int num_particulas,
                      TiemposPorFase acumulado, double energia_inicial, double energia_final);

#endif
