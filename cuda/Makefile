# Compilar: make -C cuda (desde la raíz) o make (desde esta carpeta). Se usa en Colab.
# -arch=sm_75 es la arquitectura de la T4. En otra GPU más nueva también corre
# (el driver traduce el código), o se puede compilar con make ARQUITECTURA=sm_89.
# -lineinfo deja los números de línea para que compute-sanitizer diga dónde falló.
NVCC = nvcc
ARQUITECTURA = sm_75
NVCCFLAGS = -O3 -std=c++17 -arch=$(ARQUITECTURA) -lineinfo

FUENTES = barnes_hut.cu configuracion.cu particulas.cu morton.cu arbol.cu fuerzas.cu medicion.cu
CABECERAS = comun.cuh configuracion.cuh particulas.cuh morton.cuh arbol.cuh fuerzas.cuh medicion.cuh

bin/barnes_hut: $(FUENTES) $(CABECERAS) Makefile
	mkdir -p bin
	$(NVCC) $(NVCCFLAGS) -o $@ $(FUENTES)

clean:
	rm -rf bin

.PHONY: clean
