"""Figuras del informe a partir de los CSV de resultados/.

Uso, desde la raíz del repositorio:  python docs/informe/figuras.py
"""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parents[2]
SALIDA = Path(__file__).resolve().parent
FASES = [("t_ordenamiento", "ordenamiento", "#eda100"), ("t_construccion", "construcción", "#1baf7a"),
         ("t_fuerzas", "recorrido (fuerzas)", "#2a78d6"), ("t_integracion", "integración", "#4a3aa7")]
VERSIONES = [("c_openmp_dinamico", "OpenMP", "#2a78d6", "o"), ("mpi_costo", "MPI", "#eb6834", "s"),
             ("python_compartida_dinamico", "Python", "#1baf7a", "^")]
NOMBRES = {"uniforme": "Uniforme", "concentrada": "Concentrada", "dos_cumulos": "Dos cúmulos"}

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlesize": 10, "svg.fonttype": "path"})


def leer(nombre):
    """Agrupa por (versión, distribución, N, trabajadores) los ms por paso de cada fase."""
    grupos = defaultdict(lambda: defaultdict(list))
    with open(RAIZ / "resultados" / nombre, encoding="utf-8") as archivo:
        for fila in csv.DictReader(archivo):
            clave = (fila["version"], fila["distribucion"], int(fila["N"]), int(fila["trabajadores"]))
            for columna in [f[0] for f in FASES] + ["t_total"]:
                grupos[clave][columna].append(1000 * float(fila[columna]) / int(fila["pasos"]))
    return {c: {k: median(v) for k, v in g.items()} for c, g in grupos.items()}


def escalado(cpu):
    figura, ejes = plt.subplots(1, 2, figsize=(7.2, 2.75), sharey=True)
    trabajadores = [1, 2, 4, 6, 8, 12, 16, 24]
    for eje, distribucion in zip(ejes, ["uniforme", "concentrada"]):
        eje.axvspan(12, 16, color="#f0efec", zorder=0, lw=0)
        eje.axvspan(16, 24.6, color="#e1e0d9", zorder=0, lw=0)
        eje.plot([1, 7.5], [1, 7.5], "--", color="#898781", lw=1)
        eje.text(5.4, 6.4, "ideal", color="#52514e", ha="right", fontsize=8)
        for version, nombre, color, marca in VERSIONES:
            t = [cpu[version, distribucion, 200000, p]["t_total"] for p in trabajadores]
            s = [t[0] / x for x in t]
            eje.plot(trabajadores, s, color=color, marker=marca, ms=4.5, lw=1.8, label=nombre)
        for x, texto in [(6.5, "12 núcleos"), (14, "HT"), (20.3, "sobrecarga")]:
            eje.text(x, 7.55, texto, ha="center", va="bottom", fontsize=7.5, color="#52514e")
        eje.set(xticks=trabajadores, xlim=(0.4, 24.6), ylim=(0, 7.5), xlabel="hilos o procesos")
        eje.tick_params(axis="x", labelsize=7.5)
        eje.set_title(NOMBRES[distribucion], pad=16)
        eje.grid(axis="y", color="#e1e0d9", lw=0.6)
        eje.set_axisbelow(True)
    ejes[0].set_ylabel("aceleración T(1) / T(P)")
    ejes[1].legend(frameon=False, fontsize=8, loc="lower right", ncol=3, handlelength=1.6, columnspacing=1)
    figura.tight_layout()
    figura.savefig(SALIDA / "escalado.svg")


def fases_gpu(gpu):
    figura, ejes = plt.subplots(1, 3, figsize=(7.2, 2.5), sharey=True)
    for eje, distribucion in zip(ejes, ["uniforme", "dos_cumulos", "concentrada"]):
        for x, n in enumerate([20000, 50000, 100000, 200000]):
            base, datos = 0, gpu["cuda", distribucion, n, 40]
            for columna, nombre, color in FASES:
                eje.bar(x, datos[columna], bottom=base, color=color, width=0.66, edgecolor="white", linewidth=0.5,
                        label=nombre if x == 0 else None)
                base += datos[columna]
            eje.text(x, base + 0.3, f"{datos['t_total']:.1f}".replace(".", ","), ha="center", fontsize=8)
        eje.set(xticks=range(4), xticklabels=["20k", "50k", "100k", "200k"], xlabel="N", ylim=(0, 20))
        eje.set_title(NOMBRES[distribucion])
        eje.grid(axis="y", color="#e1e0d9", lw=0.6)
        eje.set_axisbelow(True)
    ejes[0].set_ylabel("ms por paso")
    figura.legend(*ejes[0].get_legend_handles_labels(), frameon=False, ncol=4, fontsize=8, loc="lower center")
    figura.tight_layout(rect=(0, 0.08, 1, 1))
    figura.savefig(SALIDA / "fases_gpu.svg")


escalado(leer("mediciones_dylber_completas.csv"))
fases_gpu(leer("mediciones_cuda.csv"))
