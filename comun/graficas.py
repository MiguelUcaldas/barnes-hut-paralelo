"""Gráficas y tabla resumen de las mediciones.

Lee resultados/mediciones_dylber_completas.csv (C con OpenMP, MPI y Python,
escrito por scripts/medir.sh) y, si existe, el CSV de CUDA del notebook de Colab. De cada
configuración (versión, distribución, N, trabajadores) toma la mediana de las
repeticiones.

Genera en resultados/graficas/:
    escalado_<distribucion>.png   aceleración y eficiencia frente a trabajadores
    fases_<distribucion>.png      desglose por fase frente a trabajadores
    cuda_fases.png                desglose por fase de CUDA frente a N
y resultados/resumen_mediciones.md: el mejor tiempo por paso de cada versión
junto a su error de fuerzas (el criterio θ de Python es más estricto que el de
C y MPI, así que comparar solo tiempos sería injusto).

Uso:
    python comun/graficas.py
"""

import argparse
import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")   # sin ventana: solo archivos PNG
import matplotlib.pyplot as plt
import numpy as np

FASES = [("t_ordenamiento", "ordenamiento"), ("t_construccion", "construcción"),
         ("t_fuerzas", "fuerzas"), ("t_integracion", "integración")]
# Intel Core i5-12500H, el equipo de las mediciones.
NUCLEOS_FISICOS = 12
HILOS_DE_HARDWARE = 16


def leer_mediciones(ruta):
    """Mediana por (versión, distribución, N, trabajadores) en ms por paso."""
    grupos = defaultdict(list)
    with open(ruta, encoding="utf-8") as archivo:
        for fila in csv.DictReader(archivo):
            pasos = int(fila["pasos"])
            if pasos == 0:
                continue
            clave = (fila["version"], fila["distribucion"], int(fila["N"]), int(fila["trabajadores"]))
            grupos[clave].append({columna: 1000 * float(fila[columna]) / pasos
                                  for columna in ["t_total"] + [c for c, _ in FASES]})
    return {clave: {columna: float(np.median([f[columna] for f in filas])) for columna in filas[0]}
            for clave, filas in grupos.items()}


def leer_errores(ruta):
    errores = {}
    if os.path.exists(ruta):
        with open(ruta, encoding="utf-8") as archivo:
            for fila in csv.DictReader(archivo):
                errores[(fila["version"], fila["distribucion"])] = (float(fila["error_promedio"]),
                                                                    float(fila["error_maximo"]))
    return errores


def series_de_escalado(mediciones, distribucion):
    """Por versión: N, trabajadores, tiempos por paso. Solo versiones con medición de 1 trabajador."""
    series = defaultdict(dict)
    for (version, dist, n, trabajadores), tiempos in mediciones.items():
        if dist == distribucion and not version.startswith("cuda"):
            series[(version, n)][trabajadores] = tiempos
    return {clave: dict(sorted(valores.items())) for clave, valores in series.items() if 1 in valores}


def marcar_hardware(eje):
    for x, texto in [(NUCLEOS_FISICOS, "núcleos físicos"), (HILOS_DE_HARDWARE, "hilos")]:
        eje.axvline(x, color="gray", linestyle=":", linewidth=1)
        eje.text(x, eje.get_ylim()[1], f" {texto}", color="gray", fontsize=8, va="top")


def graficar_escalado(series, distribucion, carpeta):
    figura, (eje_aceleracion, eje_eficiencia) = plt.subplots(1, 2, figsize=(11, 4.2))
    maximo = 1
    for (version, n), por_trabajadores in sorted(series.items()):
        trabajadores = np.array(list(por_trabajadores))
        tiempos = np.array([t["t_total"] for t in por_trabajadores.values()])
        aceleracion = por_trabajadores[1]["t_total"] / tiempos
        etiqueta = f"{version} (N = {n:,})".replace(",", ".")
        eje_aceleracion.plot(trabajadores, aceleracion, "o-", label=etiqueta)
        eje_eficiencia.plot(trabajadores, aceleracion / trabajadores, "o-", label=etiqueta)
        maximo = max(maximo, trabajadores.max())
    eje_aceleracion.plot([1, maximo], [1, maximo], "k--", linewidth=1, label="ideal")
    eje_eficiencia.axhline(1, color="k", linestyle="--", linewidth=1)
    eje_aceleracion.set(xlabel="trabajadores (hilos o procesos)", ylabel="aceleración T(1) / T(p)",
                        title=f"Aceleración: {distribucion}")
    eje_eficiencia.set(xlabel="trabajadores (hilos o procesos)", ylabel="eficiencia = aceleración / p",
                       title=f"Eficiencia: {distribucion}", ylim=(0, 1.15))
    for eje in (eje_aceleracion, eje_eficiencia):
        marcar_hardware(eje)
        eje.grid(alpha=0.3)
    eje_aceleracion.legend(fontsize=8)
    figura.tight_layout()
    ruta = os.path.join(carpeta, f"escalado_{distribucion}.png")
    figura.savefig(ruta, dpi=150)
    plt.close(figura)
    return ruta


def barras_por_fase(eje, etiquetas, tiempos):
    abajo = np.zeros(len(etiquetas))
    for columna, nombre in FASES:
        valores = np.array([t[columna] for t in tiempos])
        eje.bar(etiquetas, valores, bottom=abajo, label=nombre)
        abajo += valores


def graficar_fases(series, distribucion, carpeta):
    claves = sorted(series)
    figura, ejes = plt.subplots(1, len(claves), figsize=(4.5 * len(claves), 4), squeeze=False)
    for eje, (version, n) in zip(ejes[0], claves):
        por_trabajadores = series[(version, n)]
        barras_por_fase(eje, [str(t) for t in por_trabajadores], list(por_trabajadores.values()))
        eje.set(title=f"{version}\nN = {n:,}".replace(",", "."), xlabel="trabajadores", ylabel="ms por paso")
        eje.grid(axis="y", alpha=0.3)
    ejes[0][0].legend(fontsize=8)
    figura.suptitle(f"Desglose por fase: {distribucion}")
    figura.tight_layout()
    ruta = os.path.join(carpeta, f"fases_{distribucion}.png")
    figura.savefig(ruta, dpi=150)
    plt.close(figura)
    return ruta


def graficar_cuda(mediciones, carpeta):
    distribuciones = sorted({d for (v, d, _, _) in mediciones if v.startswith("cuda")})
    if not distribuciones:
        return None
    figura, ejes = plt.subplots(1, len(distribuciones), figsize=(4.5 * len(distribuciones), 4), squeeze=False,
                                sharey=True)
    for eje, distribucion in zip(ejes[0], distribuciones):
        filas = sorted((n, t) for (v, d, n, _), t in mediciones.items() if v.startswith("cuda") and d == distribucion)
        barras_por_fase(eje, [f"{n // 1000}k" for n, _ in filas], [t for _, t in filas])
        eje.set(title=distribucion, xlabel="N", ylabel="ms por paso")
        eje.grid(axis="y", alpha=0.3)
    ejes[0][0].legend(fontsize=8)
    figura.suptitle("CUDA (GPU T4): desglose por fase, medido con cudaEvent")
    figura.tight_layout()
    ruta = os.path.join(carpeta, "cuda_fases.png")
    figura.savefig(ruta, dpi=150)
    plt.close(figura)
    return ruta


def tabla_resumen(mediciones, errores, distribuciones):
    """Mejor tiempo por paso de cada versión, con su aceleración y su error de fuerzas."""
    lineas = ["# Resumen de mediciones", "",
              "Mediana de las repeticiones. El error de fuerzas es el promedio y el máximo de "
              "|a_BH − a_directa| / |a_directa| con N = 2000 y θ = 0,5 (`scripts/medir.sh`). "
              "Con el mismo θ, Python calcula más interacciones y comete menos error que C y MPI, "
              "porque su criterio se evalúa contra la caja de cada grupo de partículas.", ""]
    for distribucion in distribuciones:
        lineas += [f"## {distribucion}", "",
                   "| versión | N | mejor ms por paso | con trabajadores | aceleración máxima | "
                   "ms por paso con 1 | error promedio | error máximo |",
                   "|---|---|---|---|---|---|---|---|"]
        versiones = sorted({(v, n) for (v, d, n, _) in mediciones if d == distribucion})
        for version, n in versiones:
            por_trabajadores = {t: m for (v, d, nn, t), m in mediciones.items()
                                if v == version and d == distribucion and nn == n}
            mejor = min(por_trabajadores, key=lambda t: por_trabajadores[t]["t_total"])
            uno = por_trabajadores.get(1)
            aceleracion = f"{uno['t_total'] / por_trabajadores[mejor]['t_total']:.2f}" if uno else "—"
            con_uno = f"{uno['t_total']:.1f}" if uno else "—"
            promedio, maximo = errores.get((version, distribucion), (None, None))
            texto_error = (f"{100 * promedio:.2f} % | {100 * maximo:.1f} %" if promedio is not None
                           else ("ver el notebook | —" if version.startswith("cuda") else "— | —"))
            lineas.append(f"| {version} | {n:,} | {por_trabajadores[mejor]['t_total']:.1f} | {mejor} | "
                          f"{aceleracion} | {con_uno} | {texto_error} |".replace(",", "."))
        lineas.append("")
    return "\n".join(lineas)


def main():
    parser = argparse.ArgumentParser(description="Gráficas y resumen de las mediciones.")
    parser.add_argument("--csv", default="resultados/mediciones_dylber_completas.csv")
    parser.add_argument("--csv-cuda", help="por defecto, resultados/mediciones_cuda.csv o cuda/mediciones_cuda.csv")
    parser.add_argument("--errores", default="resultados/errores_dylber.csv")
    parser.add_argument("--carpeta", default="resultados/graficas")
    args = parser.parse_args()

    mediciones = {}
    if os.path.exists(args.csv):
        mediciones = leer_mediciones(args.csv)
    else:
        print(f"Aviso: no existe {args.csv}; solo se grafica CUDA (si está)")
    rutas_cuda = [args.csv_cuda] if args.csv_cuda else ["resultados/mediciones_cuda.csv", "cuda/mediciones_cuda.csv"]
    ruta_cuda = next((r for r in rutas_cuda if r and os.path.exists(r)), None)
    if ruta_cuda:
        mediciones.update(leer_mediciones(ruta_cuda))
        print(f"CUDA: {ruta_cuda}")
    if not mediciones:
        raise SystemExit(f"No hay mediciones en {args.csv}")

    os.makedirs(args.carpeta, exist_ok=True)
    distribuciones = sorted({d for (_, d, _, _) in mediciones})
    for distribucion in distribuciones:
        series = series_de_escalado(mediciones, distribucion)
        if series:
            print(graficar_escalado(series, distribucion, args.carpeta))
            print(graficar_fases(series, distribucion, args.carpeta))
    ruta = graficar_cuda(mediciones, args.carpeta)
    if ruta:
        print(ruta)

    resumen = tabla_resumen(mediciones, leer_errores(args.errores), distribuciones)
    ruta_resumen = os.path.join(os.path.dirname(args.carpeta) or ".", "resumen_mediciones.md")
    with open(ruta_resumen, "w", encoding="utf-8", newline="\n") as archivo:
        archivo.write(resumen)
    print(ruta_resumen)
    print()
    print(resumen)


if __name__ == "__main__":
    main()
