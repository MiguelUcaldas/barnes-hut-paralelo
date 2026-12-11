# Resumen de mediciones

Mediana de las repeticiones. El error de fuerzas es el promedio y el máximo de |a_BH − a_directa| / |a_directa| con N = 2000 y θ = 0,5 (`scripts/medir.sh`). Con el mismo θ, Python calcula más interacciones y comete menos error que C y MPI, porque su criterio se evalúa contra la caja de cada grupo de partículas.

## concentrada

| versión | N | mejor ms por paso | con trabajadores | aceleración máxima | ms por paso con 1 | error promedio | error máximo |
|---|---|---|---|---|---|---|---|
| c_openmp_dinamico | 200.000 | 920.7 | 12 | 6.03 | 5554.8 | 0.36 % | 5.2 % |
| cuda | 20.000 | 2.4 | 40 | — | — | ver el notebook | — |
| cuda | 50.000 | 5.3 | 40 | — | — | ver el notebook | — |
| cuda | 100.000 | 8.6 | 40 | — | — | ver el notebook | — |
| cuda | 200.000 | 17.9 | 40 | — | — | ver el notebook | — |
| mpi_costo | 200.000 | 1762.0 | 12 | 4.26 | 7511.9 | 0.38 % | 5.4 % |
| python_compartida_dinamico | 200.000 | 6263.5 | 16 | 4.14 | 25914.9 | 0.08 % | 2.5 % |

## dos_cumulos

| versión | N | mejor ms por paso | con trabajadores | aceleración máxima | ms por paso con 1 | error promedio | error máximo |
|---|---|---|---|---|---|---|---|
| cuda | 20.000 | 2.3 | 40 | — | — | ver el notebook | — |
| cuda | 50.000 | 5.6 | 40 | — | — | ver el notebook | — |
| cuda | 100.000 | 9.2 | 40 | — | — | ver el notebook | — |
| cuda | 200.000 | 17.8 | 40 | — | — | ver el notebook | — |

## uniforme

| versión | N | mejor ms por paso | con trabajadores | aceleración máxima | ms por paso con 1 | error promedio | error máximo |
|---|---|---|---|---|---|---|---|
| c_openmp_dinamico | 200.000 | 490.7 | 24 | 6.80 | 3337.9 | 0.48 % | 5.2 % |
| cuda | 20.000 | 1.8 | 40 | — | — | ver el notebook | — |
| cuda | 50.000 | 3.2 | 40 | — | — | ver el notebook | — |
| cuda | 100.000 | 6.5 | 40 | — | — | ver el notebook | — |
| cuda | 200.000 | 9.4 | 40 | — | — | ver el notebook | — |
| mpi_costo | 200.000 | 874.8 | 12 | 4.24 | 3713.1 | 0.48 % | 5.4 % |
| python_compartida_dinamico | 200.000 | 4138.6 | 16 | 4.55 | 18825.1 | 0.16 % | 5.0 % |
