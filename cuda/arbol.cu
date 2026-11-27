#include "arbol.cuh"

/* Construcción del árbol en la GPU, nivel por nivel, a partir del orden de
 * Morton.
 *
 * Un kernel por nivel, con un hilo por nodo del nivel. Cada nodo con 2 o más
 * partículas reserva 8 hijos con un atomicAdd y busca dónde empieza cada hijo
 * dentro de su rango de partículas (búsqueda binaria: como están ordenadas
 * por código, las del hijo 0 van primero, luego las del hijo 1, etc.).
 *
 * El fin de un kernel es una barrera para toda la GPU: el nivel L+1 no se
 * empieza hasta que todos los nodos del nivel L terminaron. Por eso un kernel
 * por nivel y no uno solo para todo el árbol. */

Arbol crear_arbol(int num_particulas)
{
    Arbol arbol;
    /* Con partículas repartidas hay unos 4N nodos (cada nodo que se divide
     * reserva 8 hijos, aunque algunos queden vacíos). Si no alcanza,
     * construir_arbol duplica la capacidad y vuelve a empezar. */
    arbol.capacidad = 4 * num_particulas + 8;
    arbol.nodos = reservar_en_gpu<Nodo>(arbol.capacidad);
    arbol.contador = reservar_en_gpu<int>(1);
    arbol.num_nodos = 0;
    arbol.num_niveles = 0;
    return arbol;
}

void liberar_arbol(Arbol *arbol)
{
    REVISAR(cudaFree(arbol->nodos));
    REVISAR(cudaFree(arbol->contador));
}

/* Los tres bits del código que dicen en qué hijo de un nodo de este nivel
 * cae la partícula. La raíz (nivel 0) usa los tres bits más altos. */
static __device__ int octante_en_nivel(uint64_t codigo, int nivel)
{
    return (int)((codigo >> (3 * (BITS_POR_EJE - 1 - nivel))) & 7);
}

/* Primera partícula de [desde, hasta) cuyo octante en este nivel es mayor que
 * k, es decir, donde termina el hijo k. Dentro del rango de un nodo los
 * octantes van de menor a mayor, así que sirve la búsqueda binaria. */
static __device__ int fin_del_octante(const uint64_t *codigos, int desde, int hasta, int nivel, int k)
{
    while (desde < hasta) {
        int medio = desde + (hasta - desde) / 2;
        if (octante_en_nivel(codigos[medio], nivel) <= k) {
            desde = medio + 1;
        } else {
            hasta = medio;
        }
    }
    return desde;
}

/* Un hilo por nodo del nivel. Cada hilo escribe solo en su nodo y en los 8
 * hijos que reservó: el atomicAdd garantiza que dos hilos nunca reciben los
 * mismos 8 lugares. Sin el atómico (contador += 8) dos hilos podrían leer el
 * mismo valor y pisarse los hijos: una condición de carrera. */
static __global__ void dividir_nivel(Nodo *nodos, int inicio, int fin, int nivel, const uint64_t *codigos,
                                     int *contador, int capacidad)
{
    int indice = inicio + blockIdx.x * blockDim.x + threadIdx.x;
    if (indice >= fin) {
        return;
    }
    Nodo nodo = nodos[indice];
    if (nodo.num_particulas <= 1 || nivel == BITS_POR_EJE) {
        return;   /* hoja: primer_hijo ya es SIN_HIJOS */
    }
    int primer_hijo = atomicAdd(contador, 8);
    if (primer_hijo + 8 > capacidad) {
        return;   /* sin espacio: el contador queda por encima y construir_arbol repite */
    }
    nodos[indice].primer_hijo = primer_hijo;

    double cuarto = nodo.mitad_lado / 2;
    int fin_particulas = nodo.primera_particula + nodo.num_particulas;
    int desde = nodo.primera_particula;
    for (int k = 0; k < 8; k++) {
        int hasta = fin_del_octante(codigos, desde, fin_particulas, nivel, k);
        Nodo hijo;
        hijo.centro = Vector3{nodo.centro.x + ((k & 1) ? cuarto : -cuarto),
                              nodo.centro.y + ((k & 2) ? cuarto : -cuarto),
                              nodo.centro.z + ((k & 4) ? cuarto : -cuarto)};
        hijo.mitad_lado = cuarto;
        hijo.masa = 0.0;
        hijo.centro_de_masa = hijo.centro;
        hijo.primer_hijo = SIN_HIJOS;
        hijo.siguiente = k < 7 ? primer_hijo + k + 1 : nodo.siguiente;
        hijo.primera_particula = desde;
        hijo.num_particulas = hasta - desde;
        nodos[primer_hijo + k] = hijo;
        desde = hasta;
    }
}

/* Masa y centro de masa de los nodos de un nivel. Se llama del nivel más
 * profundo hacia la raíz: cuando se calcula un nodo, sus hijos (del nivel de
 * abajo) ya los calculó el kernel anterior. */
static __global__ void calcular_masas_del_nivel(Nodo *nodos, int inicio, int fin, const Vector3 *posiciones,
                                                const double *masas)
{
    int indice = inicio + blockIdx.x * blockDim.x + threadIdx.x;
    if (indice >= fin) {
        return;
    }
    Nodo *nodo = &nodos[indice];
    double masa = 0.0;
    Vector3 momento = {0.0, 0.0, 0.0};   /* Σ m·x, para dividir al final */

    if (nodo->primer_hijo == SIN_HIJOS) {
        int ultima = nodo->primera_particula + nodo->num_particulas;
        for (int j = nodo->primera_particula; j < ultima; j++) {
            double m = masas[j];
            masa += m;
            momento.x += m * posiciones[j].x;
            momento.y += m * posiciones[j].y;
            momento.z += m * posiciones[j].z;
        }
    } else {
        for (int k = 0; k < 8; k++) {
            const Nodo &hijo = nodos[nodo->primer_hijo + k];
            masa += hijo.masa;
            momento.x += hijo.masa * hijo.centro_de_masa.x;
            momento.y += hijo.masa * hijo.centro_de_masa.y;
            momento.z += hijo.masa * hijo.centro_de_masa.z;
        }
    }
    nodo->masa = masa;
    if (masa > 0.0) {
        nodo->centro_de_masa = Vector3{momento.x / masa, momento.y / masa, momento.z / masa};
    }
}

void construir_arbol(Arbol *arbol, const Particulas *particulas, const uint64_t *codigos,
                     Vector3 centro, double mitad_lado)
{
    while (true) {
        Nodo raiz;
        raiz.centro = centro;
        raiz.mitad_lado = mitad_lado;
        raiz.masa = 0.0;
        raiz.centro_de_masa = centro;
        raiz.primer_hijo = SIN_HIJOS;
        raiz.siguiente = FIN_DEL_RECORRIDO;
        raiz.primera_particula = 0;
        raiz.num_particulas = particulas->cantidad;
        int uno = 1;
        REVISAR(cudaMemcpy(arbol->nodos, &raiz, sizeof(Nodo), cudaMemcpyHostToDevice));
        REVISAR(cudaMemcpy(arbol->contador, &uno, sizeof(int), cudaMemcpyHostToDevice));

        /* De arriba hacia abajo: [inicio, fin) son los nodos del nivel actual.
         * Los hijos que crea un nivel quedan seguidos justo después, así que
         * el nivel siguiente es [fin, total). */
        int inicio = 0, fin = 1, nivel = 0, total = 1;
        bool falto_espacio = false;
        arbol->inicio_nivel[0] = 0;
        while (inicio < fin) {
            dividir_nivel<<<bloques_para(fin - inicio), HILOS_POR_BLOQUE>>>(
                arbol->nodos, inicio, fin, nivel, codigos, arbol->contador, arbol->capacidad);
            REVISAR_KERNEL();
            /* La copia espera a que el kernel termine. */
            REVISAR(cudaMemcpy(&total, arbol->contador, sizeof(int), cudaMemcpyDeviceToHost));
            if (total > arbol->capacidad) {
                falto_espacio = true;
                break;
            }
            nivel++;
            arbol->inicio_nivel[nivel] = fin;
            inicio = fin;
            fin = total;
        }

        if (falto_espacio) {
            /* Se amplía y se construye de nuevo. La capacidad queda para los
             * pasos siguientes, así que esto pasa muy pocas veces. */
            while (arbol->capacidad < total) {
                arbol->capacidad *= 2;
            }
            REVISAR(cudaFree(arbol->nodos));
            arbol->nodos = reservar_en_gpu<Nodo>(arbol->capacidad);
            continue;
        }
        arbol->num_niveles = nivel;
        arbol->num_nodos = total;

        /* De abajo hacia arriba: masas y centros de masa. */
        for (int l = arbol->num_niveles - 1; l >= 0; l--) {
            int desde = arbol->inicio_nivel[l];
            int hasta = arbol->inicio_nivel[l + 1];
            calcular_masas_del_nivel<<<bloques_para(hasta - desde), HILOS_POR_BLOQUE>>>(
                arbol->nodos, desde, hasta, particulas->posiciones, particulas->masas);
            REVISAR_KERNEL();
        }
        return;
    }
}
