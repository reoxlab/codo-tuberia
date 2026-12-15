#!/usr/bin/env python3
"""Geometrías y mallas Gmsh de codo-tuberia: vivo, curvado y recto.

Parámetros comunes: tubo D = 0,04 m; tramos rectos de 0,10 m a cada lado
del codo; codo curvado de radio central R = 0,06 m. Genera un .msh por caso
con grupos físicos inlet, outlet, walls y fluid.
"""
import sys
import gmsh

D = 0.04          # diámetro del tubo [m]
R_TUBO = D / 2    # radio del tubo [m]
L_RECTO = 0.10    # tramo recto a cada lado del codo [m]
R_CODO = 0.06     # radio central del codo curvado [m]
LC = 0.0020       # tamaño característico de malla [m]


def clasificar_superficies(entrada, salida):
    """Asigna grupos físicos según el centro de masa de cada superficie.

    Parámetros: entrada y salida, funciones que reciben el centro (x, y, z)
    y devuelven True si la superficie es esa sección. Devuelve nada; crea
    los grupos físicos inlet, outlet, walls y fluid en el modelo Gmsh.
    """
    gmsh.model.occ.synchronize()
    inlet, outlet, walls = [], [], []
    for dim, tag in gmsh.model.getEntities(2):
        centro = gmsh.model.occ.getCenterOfMass(dim, tag)
        if entrada(centro):
            inlet.append(tag)
        elif salida(centro):
            outlet.append(tag)
        else:
            walls.append(tag)
    gmsh.model.addPhysicalGroup(2, inlet, name="inlet")
    gmsh.model.addPhysicalGroup(2, outlet, name="outlet")
    gmsh.model.addPhysicalGroup(2, walls, name="walls")
    volumenes = [tag for _, tag in gmsh.model.getEntities(3)]
    gmsh.model.addPhysicalGroup(3, volumenes, name="fluid")


def mallar(nombre):
    """Malla el volumen actual en tetraedros y guarda el archivo .msh.

    Parámetro: nombre del caso. Devuelve el número de tetraedros.
    """
    gmsh.option.setNumber("Mesh.MeshSizeMax", LC)
    gmsh.option.setNumber("Mesh.MeshSizeMin", LC * 0.6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(3)
    tipos, _, nodos = gmsh.model.mesh.getElements(3)
    n_tet = sum(len(n) // 4 for t, n in zip(tipos, nodos) if t == 4)
    gmsh.write(f"geometria/{nombre}.msh")
    return n_tet


def caso_vivo():
    """Codo vivo de 90°: unión de dos cilindros sin radio de curvatura.

    La línea central entra por x = -0,10 m, gira en la esquina (0, 0) y
    sale por y = 0,10 m. Devuelve el número de tetraedros.
    """
    gmsh.model.add("vivo")
    occ = gmsh.model.occ
    horizontal = occ.addCylinder(-L_RECTO, 0, 0, L_RECTO + R_TUBO, 0, 0, R_TUBO)
    vertical = occ.addCylinder(0, -R_TUBO, 0, 0, L_RECTO + R_TUBO, 0, R_TUBO)
    occ.fuse([(3, horizontal)], [(3, vertical)])
    clasificar_superficies(
        lambda c: abs(c[0] + L_RECTO) < 1e-6,
        lambda c: abs(c[1] - L_RECTO) < 1e-6,
    )
    return mallar("vivo")


def caso_curvado():
    """Codo curvado R = 0,06 m por revolución de la sección circular.

    Entrada en x = -0,10 m, arco de 90° con centro en (0, 0,06) y salida
    en y = 0,16 m sobre x = 0,06 m. Devuelve el número de tetraedros.
    """
    gmsh.model.add("curvado")
    occ = gmsh.model.occ
    entrada = occ.addCylinder(-L_RECTO, 0, 0, L_RECTO, 0, 0, R_TUBO)
    disco = occ.addDisk(0, 0, 0, R_TUBO, R_TUBO, zAxis=[1, 0, 0])
    codo = occ.revolve([(2, disco)], 0, R_CODO, 0, 0, 0, 1, 1.57079632679)
    salida = occ.addCylinder(R_CODO, R_CODO, 0, 0, L_RECTO, 0, R_TUBO)
    volumenes = [(3, entrada), (3, salida)] + [e for e in codo if e[0] == 3]
    occ.fuse([volumenes[0]], volumenes[1:])
    clasificar_superficies(
        lambda c: abs(c[0] + L_RECTO) < 1e-6,
        lambda c: abs(c[1] - (R_CODO + L_RECTO)) < 1e-6,
    )
    return mallar("curvado")


def caso_recto():
    """Tubo recto de longitud igual a la línea central del codo curvado.

    Longitud = 0,10 + (π/2)·0,06 + 0,10 ≈ 0,294 m. Devuelve tetraedros.
    """
    import math
    gmsh.model.add("recto")
    occ = gmsh.model.occ
    longitud = 2 * L_RECTO + math.pi / 2 * R_CODO
    occ.addCylinder(0, 0, 0, longitud, 0, 0, R_TUBO)
    clasificar_superficies(
        lambda c: abs(c[0]) < 1e-6,
        lambda c: abs(c[0] - longitud) < 1e-6,
    )
    return mallar("recto")


def main():
    """Genera las tres mallas e imprime el conteo de tetraedros de cada una."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)
    for nombre, funcion in [("vivo", caso_vivo), ("curvado", caso_curvado),
                            ("recto", caso_recto)]:
        n = funcion()
        print(f"RESULTADO {nombre}: {n} tetraedros", flush=True)
    gmsh.finalize()


if __name__ == "__main__":
    sys.exit(main())
