"""Anima la trayectoria que guarda la versión C/OpenMP con --guardar-trayectoria.

El formato del archivo está descrito en c_openmp/trayectoria.h.

Ejemplos (desde la raíz del proyecto):
    # 1. generar la trayectoria (un cuadro cada 5 pasos)
    c_openmp/bin/barnes_hut --entrada datos/dos_cumulos_2000.txt --pasos 400 --dt 0.005 \\
        --guardar-trayectoria resultados/salidas/choque.bht --cada-cuadro 5

    # 2. verla en una ventana, o guardarla como GIF o MP4
    python comun/visualizar.py resultados/salidas/choque.bht
    python comun/visualizar.py resultados/salidas/choque.bht --salida resultados/salidas/choque.gif
    python comun/visualizar.py resultados/salidas/choque.bht --proyeccion xy --salida choque.mp4

Cada partícula se colorea según su coordenada x en el primer cuadro, así se
ve cómo se mezclan los grupos con el tiempo.
"""

import argparse
import struct
import sys

import numpy as np

MAGIA = b"BHT1"


def leer_trayectoria(ruta):
    """Devuelve (pasos, posiciones, masas).

    pasos:       arreglo (C,) con el número de paso de cada cuadro
    posiciones:  arreglo (C, N, 3), partícula k en la misma posición en todos los cuadros
    masas:       arreglo (N,)
    """
    with open(ruta, "rb") as archivo:
        if archivo.read(4) != MAGIA:
            raise ValueError(f"{ruta}: no es una trayectoria (falta la marca BHT1)")
        (cantidad,) = struct.unpack("<i", archivo.read(4))
        masas = np.fromfile(archivo, dtype="<f4", count=cantidad)
        resto = archivo.read()

    bytes_por_cuadro = 4 + 12 * cantidad
    if len(resto) % bytes_por_cuadro != 0:
        raise ValueError(f"{ruta}: el archivo está truncado (cuadros incompletos)")
    cuadros = len(resto) // bytes_por_cuadro
    if cuadros == 0:
        raise ValueError(f"{ruta}: no tiene ningún cuadro")

    # Cada cuadro: un int32 (el paso) seguido de 3N float32. Se leen como
    # bytes crudos y se reinterpretan, porque los dos tipos se alternan.
    crudo = np.frombuffer(resto, dtype=np.uint8).reshape(cuadros, bytes_por_cuadro)
    pasos = crudo[:, :4].copy().view("<i4").reshape(cuadros)
    posiciones = crudo[:, 4:].copy().view("<f4").reshape(cuadros, cantidad, 3)
    return pasos, posiciones, masas


def limites_de_los_ejes(posiciones, ejes):
    """Una caja cúbica fija que contiene casi todo, para que la cámara no salte.

    Se usan percentiles y no el mínimo y el máximo: una sola partícula
    expulsada a gran distancia aplastaría al resto contra el centro."""
    puntos = posiciones[:, :, ejes].reshape(-1, len(ejes))
    bajo = np.percentile(puntos, 0.5, axis=0)
    alto = np.percentile(puntos, 99.5, axis=0)
    centro = (bajo + alto) / 2
    mitad = float(np.max(alto - bajo)) / 2 * 1.1
    mitad = mitad if mitad > 0 else 1.0
    return [(c - mitad, c + mitad) for c in centro]


def construir_animacion(pasos, posiciones, masas, proyeccion, tamano_punto, fps_intervalo):
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation

    ejes = {"3d": [0, 1, 2], "xy": [0, 1], "xz": [0, 2], "yz": [1, 2]}[proyeccion]
    nombres = "xyz"
    limites = limites_de_los_ejes(posiciones, ejes)

    plt.style.use("dark_background")
    figura = plt.figure(figsize=(7, 7))
    if proyeccion == "3d":
        eje = figura.add_subplot(projection="3d")
        eje.set_xlim(limites[0]); eje.set_ylim(limites[1]); eje.set_zlim(limites[2])
        eje.set_xlabel("x"); eje.set_ylabel("y"); eje.set_zlabel("z")
        eje.set_box_aspect((1, 1, 1))
    else:
        eje = figura.add_subplot()
        eje.set_xlim(limites[0]); eje.set_ylim(limites[1])
        eje.set_xlabel(nombres[ejes[0]]); eje.set_ylabel(nombres[ejes[1]])
        eje.set_aspect("equal")

    # Color por la coordenada x inicial; tamaño por la masa (raíz cúbica, que
    # es proporcional al radio si la densidad fuera la misma).
    colores = posiciones[0, :, 0]
    tamanos = tamano_punto * (masas / masas.mean()) ** (1 / 3)

    def coordenadas(cuadro):
        return [posiciones[cuadro, :, e] for e in ejes]

    inicial = coordenadas(0)
    puntos = eje.scatter(*inicial, c=colores, s=tamanos, cmap="cool", linewidths=0, alpha=0.85)
    titulo = eje.set_title(f"paso {pasos[0]}")

    def actualizar(cuadro):
        datos = coordenadas(cuadro)
        if proyeccion == "3d":
            puntos._offsets3d = tuple(datos)
        else:
            puntos.set_offsets(np.column_stack(datos))
        titulo.set_text(f"paso {pasos[cuadro]}")
        return puntos, titulo

    animacion = FuncAnimation(figura, actualizar, frames=len(pasos), interval=fps_intervalo, blit=False)
    return animacion


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("trayectoria", help="archivo .bht escrito con --guardar-trayectoria")
    parser.add_argument("--salida", help="archivo .gif o .mp4 (sin esto se abre una ventana)")
    parser.add_argument("--proyeccion", choices=["3d", "xy", "xz", "yz"], default="3d")
    parser.add_argument("--fps", type=int, default=20, help="cuadros por segundo (20)")
    parser.add_argument("--max-particulas", type=int, default=0,
                        help="dibujar solo una muestra de este tamaño (0 = todas)")
    parser.add_argument("--tamano-punto", type=float, default=6.0)
    argumentos = parser.parse_args()

    pasos, posiciones, masas = leer_trayectoria(argumentos.trayectoria)
    cantidad = posiciones.shape[1]
    print(f"{len(pasos)} cuadros, {cantidad} partículas, pasos {pasos[0]} a {pasos[-1]}")

    if 0 < argumentos.max_particulas < cantidad:
        elegidas = np.random.default_rng(0).choice(cantidad, argumentos.max_particulas, replace=False)
        elegidas.sort()
        posiciones, masas = posiciones[:, elegidas], masas[elegidas]

    animacion = construir_animacion(
        pasos, posiciones, masas, argumentos.proyeccion, argumentos.tamano_punto, 1000 / argumentos.fps)

    import matplotlib.pyplot as plt
    if argumentos.salida is None:
        plt.show()
        return

    extension = argumentos.salida.lower().rsplit(".", 1)[-1]
    if extension == "gif":
        from matplotlib.animation import PillowWriter
        escritor = PillowWriter(fps=argumentos.fps)
    elif extension == "mp4":
        from matplotlib.animation import FFMpegWriter
        escritor = FFMpegWriter(fps=argumentos.fps)
    else:
        sys.exit("--salida debe terminar en .gif o .mp4")
    animacion.save(argumentos.salida, writer=escritor,
                   progress_callback=lambda i, n: print(f"\rguardando cuadro {i + 1}/{n}", end=""))
    print(f"\nGuardado en {argumentos.salida}")


if __name__ == "__main__":
    main()
