#include "medicion.h"

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <unistd.h>

double error_relativo(double valor, double referencia)
{
    return fabs(valor - referencia) / fabs(referencia);
}

void sumar_tiempos(TiemposPorFase *acumulado, TiemposPorFase paso)
{
    acumulado->ordenamiento += paso.ordenamiento;
    acumulado->construccion += paso.construccion;
    acumulado->esencial += paso.esencial;
    acumulado->fuerzas += paso.fuerzas;
    acumulado->integracion += paso.integracion;
    acumulado->total += paso.total;
    acumulado->desbalance += paso.desbalance;
}

TiemposPorFase reunir_tiempos(TiemposPorFase propios, double calculo_de_fuerzas)
{
    double fases[6] = {propios.ordenamiento, propios.construccion, propios.esencial,
                       propios.fuerzas, propios.integracion, propios.total};
    /* MPI_Reduce escribe el resultado solo en el proceso 0; en los demás estas
     * variables quedan como estaban. Se inician en 0 para que ningún proceso
     * calcule con memoria sin inicializar (valgrind lo detectó). */
    double maximos[6] = {0.0};
    MPI_Reduce(fases, maximos, 6, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    double calculo_maximo = 0.0, calculo_sumado = 0.0;
    MPI_Reduce(&calculo_de_fuerzas, &calculo_maximo, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&calculo_de_fuerzas, &calculo_sumado, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    int num_procesos;
    MPI_Comm_size(MPI_COMM_WORLD, &num_procesos);
    double promedio = calculo_sumado / num_procesos;
    return (TiemposPorFase){
        .ordenamiento = maximos[0],
        .construccion = maximos[1],
        .esencial = maximos[2],
        .fuerzas = maximos[3],
        .integracion = maximos[4],
        .total = maximos[5],
        .desbalance = promedio > 0.0 ? calculo_maximo / promedio : 1.0,
    };
}

/* printf cuenta bytes y no letras: en UTF-8 "ó" ocupa 2 bytes. Para alinear
 * columnas con tildes se suma al ancho un byte por cada byte de
 * continuación (los que empiezan con los bits 10). */
static int bytes_de_mas(const char *texto)
{
    int extra = 0;
    for (const unsigned char *c = (const unsigned char *)texto; *c != '\0'; c++) {
        if ((*c & 0xC0) == 0x80) {
            extra++;
        }
    }
    return extra;
}

void imprimir_entorno(const char *version, const Configuracion *config, int num_particulas, int num_procesos)
{
    printf("Barnes-Hut, versión %s\n", version);
    printf("  entrada:             %s (distribución %s)\n", config->entrada, config->distribucion);
    printf("  N:                   %d\n", num_particulas);
    printf("  pasos:               %d\n", config->pasos);
    printf("  θ:                   %g\n", config->theta);
    printf("  ε:                   %g\n", config->epsilon);
    printf("  Δt:                  %g\n", config->dt);
    printf("  procesos:            %d\n", num_procesos);
    printf("  partición:           %s\n", nombre_de_particion(config->particion));
    printf("  núcleos disponibles: %ld\n", sysconf(_SC_NPROCESSORS_ONLN));
    printf("\n");
}

void imprimir_encabezado_pasos(void)
{
    const char *columnas[] = {"paso", "orden+reparto", "construcción", "esencial", "fuerzas", "integración",
                              "total", "desbalance"};
    const int anchos[] = {6, 14, 13, 9, 10, 12, 10, 11};
    printf("Tiempos por paso (ms, el proceso más lento); desbalance = más lento / promedio en fuerzas\n");
    for (int k = 0; k < 8; k++) {
        printf("%s%*s", k > 0 ? " " : "", anchos[k] + bytes_de_mas(columnas[k]), columnas[k]);
    }
    printf("\n");
}

void imprimir_paso(int paso, TiemposPorFase tiempos)
{
    printf("%6d %14.2f %13.2f %9.2f %10.2f %12.2f %10.2f %11.2f\n", paso,
           1e3 * tiempos.ordenamiento, 1e3 * tiempos.construccion, 1e3 * tiempos.esencial,
           1e3 * tiempos.fuerzas, 1e3 * tiempos.integracion, 1e3 * tiempos.total, tiempos.desbalance);
}

void imprimir_energia(int paso, double energia, double energia_inicial)
{
    printf("       energía en el paso %d: %.10f (error relativo %.3e)\n",
           paso, energia, error_relativo(energia, energia_inicial));
}

static void imprimir_fase(const char *nombre, double segundos, int pasos, double total)
{
    double por_paso = pasos > 0 ? 1e3 * segundos / pasos : 0.0;
    double porcentaje = total > 0.0 ? 100.0 * segundos / total : 0.0;
    printf("  %-*s %10.3f %14.2f %11.1f %%\n", 28 + bytes_de_mas(nombre), nombre, segundos, por_paso, porcentaje);
}

void imprimir_resumen(TiemposPorFase acumulado, int pasos, double energia_inicial, double energia_final)
{
    printf("\nTiempos acumulados de %d pasos (suma del máximo de cada paso)\n", pasos);
    printf("  %-28s %10s %14s %13s\n", "fase", "total (s)", "por paso (ms)", "porcentaje");
    imprimir_fase("orden y reparto", acumulado.ordenamiento, pasos, acumulado.total);
    imprimir_fase("construcción del árbol local", acumulado.construccion, pasos, acumulado.total);
    imprimir_fase("árbol esencial", acumulado.esencial, pasos, acumulado.total);
    imprimir_fase("fuerzas", acumulado.fuerzas, pasos, acumulado.total);
    imprimir_fase("integración", acumulado.integracion, pasos, acumulado.total);
    imprimir_fase("total", acumulado.total, pasos, acumulado.total);
    if (pasos > 0) {
        printf("  desbalance promedio en fuerzas: %.2f\n", acumulado.desbalance / pasos);
    }

    printf("\nEnergía (calculada con el árbol)\n");
    printf("  inicial:        %.10f\n", energia_inicial);
    printf("  final:          %.10f\n", energia_final);
    printf("  error relativo: %.3e\n", error_relativo(energia_final, energia_inicial));
}

/* En el CSV común, t_construccion incluye el árbol esencial (en las otras
 * versiones no existe esa fase) y t_ordenamiento incluye el reparto. */
void agregar_fila_csv(const Configuracion *config, const char *version, int num_particulas, int num_procesos,
                      TiemposPorFase acumulado, double energia_inicial, double energia_final)
{
    FILE *archivo = fopen(config->csv, "a");
    if (archivo == NULL) {
        fprintf(stderr, "Aviso: no se pudo abrir %s; la medición no se guardó\n", config->csv);
        return;
    }
    fseek(archivo, 0, SEEK_END);
    if (ftell(archivo) == 0) {
        fprintf(archivo, "version,distribucion,N,pasos,theta,epsilon,dt,trabajadores,"
                         "t_construccion,t_ordenamiento,t_fuerzas,t_integracion,t_total,"
                         "energia_inicial,energia_final,error_energia\n");
    }
    fprintf(archivo, "%s,%s,%d,%d,%g,%g,%g,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.10g,%.10g,%.6e\n",
            version, config->distribucion, num_particulas, config->pasos,
            config->theta, config->epsilon, config->dt, num_procesos,
            acumulado.construccion + acumulado.esencial, acumulado.ordenamiento, acumulado.fuerzas,
            acumulado.integracion, acumulado.total,
            energia_inicial, energia_final, error_relativo(energia_final, energia_inicial));
    fclose(archivo);
    printf("\nMedición agregada a %s\n", config->csv);
}
