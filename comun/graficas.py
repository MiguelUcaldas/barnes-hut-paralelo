"""Gráficas y tablas de las mediciones de CPU que deja scripts/medir.sh.

Uso:
    python comun/graficas.py [resultados/mediciones_cpu.csv] [--nucleos 6] [--hilos-hardware 12]

Para cada configuración (versión, distribución, N, trabajadores) toma la
mediana de las repeticiones y escribe, en la carpeta del CSV:

    escalado_<distribucion>.png       tiempo por paso, aceleración y eficiencia
    desglose_cpu_<distribucion>.png   ms por paso de cada fase con 1 trabajador,
                                      con los núcleos físicos y con los hilos SMT
    tablas_mediciones.md              tablas para el informe (también se imprimen)

Medidas que se calculan:
    aceleración S(P) = T(1) / T(P)
    eficiencia  E(P) = S(P) / P
    Karp-Flatt  e(P) = (1/S - 1/P) / (1 - 1/P), la fracción secuencial que
                explicaría la aceleración medida según la ley de Amdahl. Si e
                se mantiene, el límite es una parte secuencial fija; si crece
                con P, el límite son costos que crecen con P (comunicación,
                sincronización, hilos que se turnan un núcleo).
"""

import argparse
import csv
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402  (después de elegir el backend)

# Versión por defecto de cada programa, que es la que se usa para el escalado.
VERSIONES = {
    'c_openmp_dinamico': ('OpenMP', '#257de0'),
    'mpi_costo': ('MPI', '#f47230'),
    'python_compartida_dinamico': ('Python', '#00b894'),
}
FASES = [
    ('t_ordenamiento', 'ordenamiento'),
    ('t_construccion', 'construcción'),
    ('t_fuerzas', 'fuerzas'),
    ('t_integracion', 'integración'),
]
COLORES_FASES = ['#257de0', '#f47230', '#00b894', '#f2a600']
COLUMNAS_DE_TIEMPO = ['t_total'] + [columna for columna, _ in FASES]
# Variantes que compara `scripts/medir.sh comparaciones`, por familia.
FAMILIAS = [
    ('OpenMP, reparto', 'c_openmp_'),
    ('MPI, partición', 'mpi_'),
    ('Python, estrategia', 'python_'),
]
GRIS_TEXTO = '#6b6b6b'
GRIS_IDEAL = '#9c9c9c'
FONDO_SMT = '#f2f2f2'
FONDO_SOBRECARGA = '#e3e3e3'


# ---------- Lectura ----------

def leer_medianas(ruta):
    """{(version, distribucion, N, trabajadores): {columna: ms por paso, ...}}."""
    corridas = defaultdict(list)
    with open(ruta, newline='', encoding='utf-8') as archivo:
        for fila in csv.DictReader(archivo):
            clave = (fila['version'], fila['distribucion'], int(fila['N']), int(fila['trabajadores']))
            pasos = int(fila['pasos'])
            corridas[clave].append({columna: 1e3 * float(fila[columna]) / pasos for columna in COLUMNAS_DE_TIEMPO})

    medianas = {}
    for clave, filas in corridas.items():
        resumen = {columna: statistics.median(f[columna] for f in filas) for columna in COLUMNAS_DE_TIEMPO}
        totales = [f['t_total'] for f in filas]
        resumen['repeticiones'] = len(filas)
        resumen['variacion'] = (max(totales) - min(totales)) / resumen['t_total']
        medianas[clave] = resumen
    return medianas


def serie(medianas, version, distribucion):
    """Mediciones de una versión y distribución, con el N más grande que tenga P = 1.

    Devuelve (N, {P: mediana}) o (None, {}) si no hay datos.
    """
    tamanos = [n for (v, d, n, p) in medianas if v == version and d == distribucion and p == 1]
    if not tamanos:
        return None, {}
    n = max(tamanos)
    return n, {p: valores for (v, d, nn, p), valores in medianas.items()
               if v == version and d == distribucion and nn == n}


def aceleracion(puntos, p):
    return puntos[1]['t_total'] / puntos[p]['t_total']


def karp_flatt(s, p):
    return (1 / s - 1 / p) / (1 - 1 / p)


# ---------- Gráficas ----------

def sombrear_regiones(eje, nucleos, hilos_hardware, p_maximo, con_texto):
    """Fondo gris donde se usan los hilos SMT y donde hay más trabajadores que hilos."""
    eje.axvspan(nucleos, hilos_hardware, color=FONDO_SMT, zorder=0, linewidth=0)
    if p_maximo > hilos_hardware:
        eje.axvspan(hilos_hardware, p_maximo + 0.5, color=FONDO_SOBRECARGA, zorder=0, linewidth=0)
    if con_texto:
        abajo = eje.get_ylim()[0]
        eje.text((nucleos + hilos_hardware) / 2, abajo, 'hilos SMT\n', ha='center', va='bottom', color=GRIS_TEXTO,
                 fontsize=9)
        if p_maximo > hilos_hardware:
            eje.text((hilos_hardware + p_maximo + 0.5) / 2, abajo, 'más que\nhilos\n', ha='center', va='bottom',
                     color=GRIS_TEXTO, fontsize=9)


def limpiar(eje):
    for borde in ('top', 'right'):
        eje.spines[borde].set_visible(False)
    eje.grid(axis='y', color='#e6e6e6', zorder=0)


def grafica_escalado(medianas, distribucion, nucleos, hilos_hardware, carpeta):
    figura, (eje_tiempo, eje_aceleracion, eje_eficiencia) = plt.subplots(1, 3, figsize=(16, 4.8))
    todos_los_p = set()
    mayor_aceleracion = 1.0
    for version, (nombre, color) in VERSIONES.items():
        n, puntos = serie(medianas, version, distribucion)
        if not puntos:
            continue
        ps = sorted(puntos)
        todos_los_p.update(ps)
        etiqueta = f'{nombre} (N = {n:,})'.replace(',', '.')
        estilo = dict(color=color, lw=2, marker='o', ms=8, label=etiqueta, zorder=3)
        eje_tiempo.plot(ps, [puntos[p]['t_total'] for p in ps], **estilo)
        eje_aceleracion.plot(ps, [aceleracion(puntos, p) for p in ps], **estilo)
        eje_eficiencia.plot(ps, [aceleracion(puntos, p) / p for p in ps], **estilo)
        mayor_aceleracion = max(mayor_aceleracion, *(aceleracion(puntos, p) for p in ps))
    if not todos_los_p:
        plt.close(figura)
        return None

    ps = sorted(todos_los_p)
    p_maximo = max(ps)
    eje_aceleracion.plot([1, p_maximo], [1, p_maximo], color=GRIS_IDEAL, lw=1.5, ls='--', label='ideal (S = P)', zorder=2)
    eje_eficiencia.axhline(1, color=GRIS_IDEAL, lw=1.5, ls='--', zorder=2)

    eje_tiempo.set_title('Tiempo por paso')
    eje_tiempo.set_ylabel('ms por paso')
    eje_tiempo.set_ylim(0, None)
    eje_aceleracion.set_title('Aceleración S = T(1) / T(P)')
    eje_aceleracion.set_ylabel('veces más rápido que con 1')
    # La línea ideal llega a P; se corta un poco arriba de la mejor medición
    # para que las curvas medidas no queden aplastadas abajo.
    eje_aceleracion.set_ylim(0, min(p_maximo, max(6, mayor_aceleracion * 1.6)))
    eje_eficiencia.set_title('Eficiencia E = S / P')
    eje_eficiencia.set_ylabel('fracción del ideal')
    eje_eficiencia.set_ylim(0, 1.15)
    for eje in (eje_tiempo, eje_aceleracion, eje_eficiencia):
        eje.set_xlabel('P (hilos o procesos)')
        eje.set_xticks(ps)
        limpiar(eje)
        sombrear_regiones(eje, nucleos, hilos_hardware, p_maximo, con_texto=(eje is eje_aceleracion))
    eje_aceleracion.legend(frameon=False, loc='upper left')
    figura.suptitle(f'Escalado en CPU, distribución {distribucion} '
                    f'({nucleos} núcleos físicos, {hilos_hardware} hilos de hardware)')
    figura.tight_layout()
    ruta = carpeta / f'escalado_{distribucion}.png'
    figura.savefig(ruta, dpi=150)
    plt.close(figura)
    return ruta


def grafica_desglose(medianas, distribucion, nucleos, hilos_hardware, carpeta):
    versiones = [(v, nombre) for v, (nombre, _) in VERSIONES.items() if serie(medianas, v, distribucion)[1]]
    if not versiones:
        return None
    figura, ejes = plt.subplots(1, len(versiones), figsize=(5 * len(versiones), 4.6), squeeze=False)
    for eje, (version, nombre) in zip(ejes[0], versiones):
        n, puntos = serie(medianas, version, distribucion)
        ps = [p for p in (1, nucleos, hilos_hardware) if p in puntos]
        abajo = [0.0] * len(ps)
        for (columna, fase), color in zip(FASES, COLORES_FASES):
            alturas = [puntos[p][columna] for p in ps]
            eje.bar([str(p) for p in ps], alturas, bottom=abajo, color=color, width=0.6, label=fase,
                    edgecolor='white', linewidth=1, zorder=3)
            abajo = [a + h for a, h in zip(abajo, alturas)]
        for x, p in enumerate(ps):
            fuera = 1 - puntos[p]['t_fuerzas'] / puntos[p]['t_total']
            eje.text(x, abajo[x], f'{fuera:.0%} fuera\nde fuerzas', ha='center', va='bottom', fontsize=8, color=GRIS_TEXTO)
        eje.set_title(f'{nombre} (N = {n:,})'.replace(',', '.'))
        eje.set_xlabel('P (hilos o procesos)')
        eje.set_ylabel('ms por paso')
        eje.set_ylim(0, max(abajo) * 1.18)
        limpiar(eje)
    ejes[0][0].legend(frameon=False)
    figura.suptitle(f'Tiempo de cada fase, distribución {distribucion}. '
                    'En MPI, construcción incluye el árbol esencial y ordenamiento el reparto entre procesos.',
                    fontsize=10)
    figura.tight_layout()
    ruta = carpeta / f'desglose_cpu_{distribucion}.png'
    figura.savefig(ruta, dpi=150)
    plt.close(figura)
    return ruta


# ---------- Tablas ----------

def numero(x, decimales=2):
    return f'{x:,.{decimales}f}'.replace(',', ' ').replace('.', ',')


def tablas_escalado(medianas, distribucion):
    series = [(nombre, *serie(medianas, v, distribucion)) for v, (nombre, _) in VERSIONES.items()]
    series = [(nombre, n, puntos) for nombre, n, puntos in series if puntos]
    if not series:
        return []
    ps = sorted({p for _, _, puntos in series for p in puntos})
    tamanos = ', '.join(f'{nombre} N = {numero(n, 0)}' for nombre, n, _ in series)
    lineas = [f'### Escalado, {distribucion} ({tamanos}; ms por paso, mediana)', '',
              '| P | ' + ' | '.join(f'{nombre} ms | S | E' for nombre, _, _ in series) + ' |',
              '|---|' + '---|---|---|' * len(series)]
    for p in ps:
        celdas = []
        for _, _, puntos in series:
            if p in puntos:
                s = aceleracion(puntos, p)
                celdas += [numero(puntos[p]['t_total'], 0), numero(s), numero(s / p)]
            else:
                celdas += ['—', '—', '—']
        lineas.append(f'| {p} | ' + ' | '.join(celdas) + ' |')

    lineas += ['', f'### Fracción secuencial, {distribucion}', '',
               'Karp-Flatt e = (1/S − 1/P) / (1 − 1/P), y la parte del paso que no es cálculo de fuerzas.', '',
               '| P | ' + ' | '.join(f'{nombre} e | {nombre} fuera de fuerzas' for nombre, _, _ in series) + ' |',
               '|---|' + '---|---|' * len(series)]
    for p in ps:
        celdas = []
        for _, _, puntos in series:
            if p in puntos and p > 1:
                celdas.append(numero(karp_flatt(aceleracion(puntos, p), p), 3))
            else:
                celdas.append('—')
            celdas.append(f'{1 - puntos[p]["t_fuerzas"] / puntos[p]["t_total"]:.1%}'.replace('.', ',')
                          if p in puntos else '—')
        lineas.append(f'| {p} | ' + ' | '.join(celdas) + ' |')
    return lineas + ['']


def tablas_comparacion(medianas):
    lineas = []
    for titulo, prefijo in FAMILIAS:
        variantes = sorted({v for (v, _, _, _) in medianas if v.startswith(prefijo)})
        if prefijo == 'python_':   # las estrategias se comparan con el reparto dinámico
            variantes = [v for v in variantes if v.endswith('_dinamico')]
        if len(variantes) < 2:
            continue
        nombres = [v[len(prefijo):].replace('_dinamico', '') for v in variantes]
        filas = []
        for distribucion, n, p in sorted({(d, n, p) for (v, d, n, p) in medianas if v in variantes}):
            if all((v, distribucion, n, p) in medianas for v in variantes):
                celdas = [numero(medianas[(v, distribucion, n, p)]['t_total'], 0) for v in variantes]
                filas.append(f'| {distribucion} | {numero(n, 0)} | {p} | ' + ' | '.join(celdas) + ' |')
        if filas:
            lineas += [f'### {titulo} (ms por paso, mediana)', '',
                       '| distribución | N | P | ' + ' | '.join(nombres) + ' |',
                       '|---|---|---|' + '---|' * len(nombres)] + filas + ['']
    return lineas


# ---------- Principal ----------

def main():
    argumentos = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    argumentos.add_argument('csv', nargs='?', default='resultados/mediciones_cpu.csv')
    argumentos.add_argument('--nucleos', type=int, default=6, help='núcleos físicos del equipo (6)')
    argumentos.add_argument('--hilos-hardware', type=int, default=12, help='hilos de hardware con SMT (12)')
    args = argumentos.parse_args()

    ruta_csv = Path(args.csv)
    carpeta = ruta_csv.parent
    medianas = leer_medianas(ruta_csv)
    distribuciones = sorted({d for (v, d, _, _) in medianas if v in VERSIONES})

    lineas = [f'# Mediciones de CPU ({ruta_csv.name})', '']
    for distribucion in distribuciones:
        for ruta in (grafica_escalado(medianas, distribucion, args.nucleos, args.hilos_hardware, carpeta),
                     grafica_desglose(medianas, distribucion, args.nucleos, args.hilos_hardware, carpeta)):
            if ruta:
                print(f'Gráfica: {ruta}')
        lineas += tablas_escalado(medianas, distribucion)
    lineas += tablas_comparacion(medianas)

    repeticiones = sorted({m['repeticiones'] for m in medianas.values()})
    peor = max(medianas.items(), key=lambda par: par[1]['variacion'])
    lineas += [f'Repeticiones por configuración: {", ".join(map(str, repeticiones))}. '
               f'Mayor diferencia entre repeticiones: {peor[1]["variacion"]:.0%} '
               f'({peor[0][0]}, {peor[0][1]}, P = {peor[0][3]}).', '']

    texto = '\n'.join(lineas)
    (carpeta / 'tablas_mediciones.md').write_text(texto, encoding='utf-8')
    print(f'Tablas: {carpeta / "tablas_mediciones.md"}\n')
    print(texto)


if __name__ == '__main__':
    main()
