#ifndef CONFIGURACION_CUH
#define CONFIGURACION_CUH

/* Cómo recorren el árbol los 32 hilos de un warp (ver fuerzas.cu). */
enum Recorrido {
    RECORRIDO_WARP,   /* el warp vota y todos sus hilos visitan los mismos nodos: sin divergencia */
    RECORRIDO_HILO,   /* cada hilo decide solo: los hilos del warp se separan (divergencia) */
};

struct Configuracion {
    const char *entrada;
    char distribucion[64];             /* para el CSV; se deduce del nombre del archivo */
    int pasos;
    double dt;
    double theta;
    double epsilon;
    Recorrido recorrido;
    int cada_energia;                  /* 0 = solo al inicio y al final */
    const char *guardar_aceleraciones; /* NULL = no guardar */
    const char *guardar_final;         /* NULL = no guardar */
    const char *csv;
};

Configuracion leer_configuracion(int argc, char **argv);
const char *nombre_del_recorrido(Recorrido recorrido);

#endif
