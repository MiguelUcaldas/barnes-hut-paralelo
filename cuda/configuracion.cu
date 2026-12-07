#include "configuracion.cuh"

#include <getopt.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static const char *NOMBRES_DE_RECORRIDO[] = {"warp", "hilo"};

const char *nombre_del_recorrido(Recorrido recorrido)
{
    return NOMBRES_DE_RECORRIDO[recorrido];
}

static void mostrar_ayuda(const char *programa)
{
    printf("Uso: %s --entrada archivo [opciones]\n\n"
           "  --entrada archivo           partículas: x y z vx vy vz masa (obligatorio)\n"
           "  --pasos N                   pasos de tiempo (100)\n"
           "  --dt valor                  paso de tiempo Δt (0.001)\n"
           "  --theta valor               criterio de apertura θ (0.5)\n"
           "  --epsilon valor             suavizado ε (0.01)\n"
           "  --recorrido tipo            warp (el warp vota qué nodos abrir) o hilo (cada hilo decide) (warp)\n"
           "  --cada-energia K            imprimir la energía cada K pasos (0 = solo inicio y final)\n"
           "  --guardar-aceleraciones f   aceleraciones del estado inicial, para verificar.py\n"
           "  --guardar-final f           estado final, para verificar.py\n"
           "  --distribucion nombre       nombre para el CSV (por defecto, sale del archivo)\n"
           "  --csv archivo               dónde agregar la medición (resultados/mediciones.csv)\n",
           programa);
}

/* "datos/grandes/dos_cumulos_20000.txt" -> "dos_cumulos": se quita la
 * carpeta, la extensión y el _N final. */
static void distribucion_desde_ruta(const char *ruta, char *destino, size_t tamano)
{
    const char *barra = strrchr(ruta, '/');
    snprintf(destino, tamano, "%s", barra ? barra + 1 : ruta);

    char *punto = strrchr(destino, '.');
    if (punto != nullptr) {
        *punto = '\0';
    }
    char *guion = strrchr(destino, '_');
    if (guion != nullptr && guion[1] != '\0' && strspn(guion + 1, "0123456789") == strlen(guion + 1)) {
        *guion = '\0';
    }
}

static void error_de_opcion(const char *mensaje)
{
    fprintf(stderr, "Error: %s (use --ayuda)\n", mensaje);
    exit(1);
}

static Recorrido recorrido_desde_texto(const char *texto)
{
    if (strcmp(texto, "warp") == 0) return RECORRIDO_WARP;
    if (strcmp(texto, "hilo") == 0) return RECORRIDO_HILO;
    error_de_opcion("--recorrido debe ser warp o hilo");
    return RECORRIDO_WARP;
}

Configuracion leer_configuracion(int argc, char **argv)
{
    Configuracion config;
    config.entrada = nullptr;
    config.distribucion[0] = '\0';
    config.pasos = 100;
    config.dt = 0.001;
    config.theta = 0.5;
    config.epsilon = 0.01;
    config.recorrido = RECORRIDO_WARP;
    config.cada_energia = 0;
    config.guardar_aceleraciones = nullptr;
    config.guardar_final = nullptr;
    config.csv = "resultados/mediciones.csv";

    static const struct option opciones[] = {
        {"entrada", required_argument, nullptr, 'e'},
        {"pasos", required_argument, nullptr, 'p'},
        {"dt", required_argument, nullptr, 'd'},
        {"theta", required_argument, nullptr, 't'},
        {"epsilon", required_argument, nullptr, 's'},
        {"recorrido", required_argument, nullptr, 'r'},
        {"cada-energia", required_argument, nullptr, 'k'},
        {"guardar-aceleraciones", required_argument, nullptr, 'a'},
        {"guardar-final", required_argument, nullptr, 'f'},
        {"distribucion", required_argument, nullptr, 'n'},
        {"csv", required_argument, nullptr, 'c'},
        {"ayuda", no_argument, nullptr, 'h'},
        {nullptr, 0, nullptr, 0},
    };

    int opcion;
    while ((opcion = getopt_long(argc, argv, "", opciones, nullptr)) != -1) {
        switch (opcion) {
        case 'e': config.entrada = optarg; break;
        case 'p': config.pasos = atoi(optarg); break;
        case 'd': config.dt = atof(optarg); break;
        case 't': config.theta = atof(optarg); break;
        case 's': config.epsilon = atof(optarg); break;
        case 'r': config.recorrido = recorrido_desde_texto(optarg); break;
        case 'k': config.cada_energia = atoi(optarg); break;
        case 'a': config.guardar_aceleraciones = optarg; break;
        case 'f': config.guardar_final = optarg; break;
        case 'n': snprintf(config.distribucion, sizeof config.distribucion, "%s", optarg); break;
        case 'c': config.csv = optarg; break;
        case 'h': mostrar_ayuda(argv[0]); exit(0);
        default: error_de_opcion("opción no reconocida");
        }
    }

    if (config.entrada == nullptr) error_de_opcion("falta --entrada");
    if (config.pasos < 0) error_de_opcion("--pasos debe ser 0 o más");
    if (config.dt <= 0.0) error_de_opcion("--dt debe ser positivo");
    if (config.theta < 0.0) error_de_opcion("--theta no puede ser negativo");
    if (config.epsilon < 0.0) error_de_opcion("--epsilon no puede ser negativo");

    if (config.distribucion[0] == '\0') {
        distribucion_desde_ruta(config.entrada, config.distribucion, sizeof config.distribucion);
    }
    return config;
}
