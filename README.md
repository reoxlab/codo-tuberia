# Codo de tubería 90°: vivo, curvado y recto

Comparativa CFD de tres configuraciones con agua en tubo de D = 0,04 m,
Re = 2 000 (Umedia = 0,05 m/s, nu = 1e-6 m2/s), flujo laminar estacionario.

- **Codo vivo**: esquina recta de 90° sin radio de curvatura (unión de dos
  cilindros), tramos rectos de 0,10 m a cada lado de la esquina.
- **Codo curvado**: radio central R = 0,06 m, mismos tramos rectos.
- **Tubo recto**: longitud igual a la línea central del curvado
  (0,10 + pi/2*0,06 + 0,10 = 0,294 m).

Entrada con perfil parabólico desarrollado; presión media en la sección de
entrada menos la de salida (salida a 0). Geometría y malla tetraédrica con
Gmsh (vivo 151 078, curvado 217 738, recto 212 760 tetraedros; vivo fino
536 277 para estudio de malla).

**Modelado con OpenFOAM** (OpenFOAM 13, foamRun incompressibleFluid,
SIMPLE laminar). Resultados medidos en resultados/resultados.json.

## Reproducir

    python3 scripts/geometria.py
    python3 scripts/preparar_casos.py
    # gmshToFoam por caso, luego:
    python3 scripts/perfil_entrada.py
    # decomposePar y mpirun -np 2 foamRun -parallel en cada caso

## Resultados

- Codo vivo: dp = 2,82 Pa (malla fina; 2,85 Pa en malla base), K = 2,10.
- Reproducción en Magi del caso publicado (linearUpwind): curvado
  dp = 0,78 Pa, recto dp = 0,26 Pa, K = 0,42 (publicado: 0,87 / 0,28 / 0,47).
- El codo vivo pierde unas 3,2 veces lo del curvado y unas 10 veces lo del
  tubo recto equivalente. A la salida el flujo va cargado a la pared externa
  (+24 % de velocidad media en esa mitad, sección a 0,09 m de la esquina).

Nota numérica: con linearUpwind el codo vivo no converge (oscilación en la
esquina); se corrió upwind hasta estabilizar y se pulió con limitedLinear
0,5. El dp quedó estable entre mallas (2,85 -> 2,82 Pa) aunque el residuo
de Ux se estanca ~3e-3 por la singularidad geométrica.
