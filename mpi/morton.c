#include "morton.h"

/* Las dos rebanadas (cada una de 0 a 2^21 - 1) en que cae la coordenada:
 * `gruesa` dentro del cubo, y `fina` dentro de la celda de esa rebanada. */
static void rebanadas(double coordenada, double esquina, double escala, uint32_t *gruesa, uint32_t *fina)
{
    double posicion = (coordenada - esquina) * escala;
    uint32_t ultima = (1u << BITS_POR_EJE) - 1;

    /* Por redondeo, la esquina puede quedar apenas por encima de la
     * coordenada mínima. */
    if (posicion < 0.0) {
        posicion = 0.0;
    }
    /* La partícula que está justo en el borde superior daría 2^21. */
    *gruesa = posicion >= ultima ? ultima : (uint32_t)posicion;

    /* Lo que la rebanada gruesa descarta, ampliado a otras 2^21 rebanadas. */
    double resto = (posicion - *gruesa) * (1u << BITS_POR_EJE);
    *fina = resto >= ultima ? ultima : (uint32_t)resto;
}

/* Intercala los bits: ... z1 y1 x1 z0 y0 x0. Cada grupo de tres bits es un
 * octante, empezando por la raíz en los bits más altos; bit 0 = x, bit 1 = y,
 * bit 2 = z, igual que la numeración de los hijos. */
static uint64_t intercalar_bits(uint32_t x, uint32_t y, uint32_t z)
{
    uint64_t codigo = 0;
    for (int b = 0; b < BITS_POR_EJE; b++) {
        codigo |= (uint64_t)((x >> b) & 1) << (3 * b);
        codigo |= (uint64_t)((y >> b) & 1) << (3 * b + 1);
        codigo |= (uint64_t)((z >> b) & 1) << (3 * b + 2);
    }
    return codigo;
}

void codigo_morton(Vector3 posicion, Vector3 esquina, double escala, uint64_t *codigo, uint64_t *codigo_fino)
{
    uint32_t gruesa_x, gruesa_y, gruesa_z, fina_x, fina_y, fina_z;
    rebanadas(posicion.x, esquina.x, escala, &gruesa_x, &fina_x);
    rebanadas(posicion.y, esquina.y, escala, &gruesa_y, &fina_y);
    rebanadas(posicion.z, esquina.z, escala, &gruesa_z, &fina_z);
    *codigo = intercalar_bits(gruesa_x, gruesa_y, gruesa_z);
    *codigo_fino = intercalar_bits(fina_x, fina_y, fina_z);
}

int octante_en_nivel(uint64_t codigo, uint64_t codigo_fino, int nivel)
{
    uint64_t usado = nivel < BITS_POR_EJE ? codigo : codigo_fino;
    int nivel_en_codigo = nivel < BITS_POR_EJE ? nivel : nivel - BITS_POR_EJE;
    return (int)((usado >> (3 * (BITS_POR_EJE - 1 - nivel_en_codigo))) & 7);
}
