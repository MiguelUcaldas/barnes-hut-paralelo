"""Guarda las posiciones cada cierto número de pasos para animarlas después
con comun/visualizar.py. El formato es el mismo de la versión C/OpenMP:

    cabecera:  "BHT1"  int32 N  float32 masa[N]
    cuadros:   int32 paso  float32 {x, y, z}[N]     (se repiten hasta el final)

Las partículas van en el orden del archivo de entrada, para que la partícula k
sea la misma en todos los cuadros.
"""

import numpy as np


class Trayectoria:
    def __init__(self, ruta, masas):
        self.archivo = open(ruta, "wb")
        self.archivo.write(b"BHT1")
        self.archivo.write(np.array(len(masas), dtype="<i4").tobytes())
        self.archivo.write(masas.astype("<f4").tobytes())

    def escribir_cuadro(self, paso, posiciones):
        self.archivo.write(np.array(paso, dtype="<i4").tobytes())
        self.archivo.write(posiciones.astype("<f4").tobytes())

    def cerrar(self):
        self.archivo.close()
