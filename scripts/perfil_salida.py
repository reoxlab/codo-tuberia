#!/usr/bin/env python3
"""Mide la carga a la pared externa en la sección de salida.

Lee el campo U reconstruido y la malla: para vivo y curvado compara la
velocidad axial media de la mitad externa contra la interna en el parche
outlet. Devuelve dict caso -> (media externa, media interna, porcentaje).
"""
import re
import pathlib


def leer_puntos(ruta):
    """Lee puntos de polyMesh. Devuelve lista de tuplas xyz."""
    texto = pathlib.Path(ruta).read_text()
    cuerpo = texto.split("(", 1)[1].rsplit(")", 1)[0]
    return [tuple(map(float, m.split())) for m in re.findall(r"\(([^)]+)\)", cuerpo)]


def leer_caras(ruta):
    """Lee caras de polyMesh. Devuelve lista de listas de índices."""
    texto = pathlib.Path(ruta).read_text()
    return [[int(i) for i in m.split()] for m in re.findall(r"\d+\(([\d ]+)\)", texto)]


def parche(ruta, nombre):
    """Devuelve (startFace, nFaces) de un parche en boundary."""
    texto = pathlib.Path(ruta).read_text()
    bloque = re.search(nombre + r"\s*\{(.*?)\}", texto, re.S).group(1)
    return (int(re.search(r"startFace\s+(\d+)", bloque).group(1)),
            int(re.search(r"nFaces\s+(\d+)", bloque).group(1)))


def valores_salida(ruta_u):
    """Extrae los vectores U del parche outlet en un archivo de campo.

    Devuelve lista de tuplas (Ux, Uy, Uz) en el orden de las caras.
    """
    texto = pathlib.Path(ruta_u).read_text()
    bloque = re.search(r"outlet\s*\{(.*?)\n    \}", texto, re.S).group(1)
    return [tuple(map(float, m.split()))
            for m in re.findall(r"\(([-0-9.e+]+ [-0-9.e+]+ [-0-9.e+]+)\)", bloque)]


def medir(caso, tiempo, x_centro):
    """Compara mitad externa (x > x_centro) e interna en la salida.

    Parámetros: caso, tiempo reconstruido, x del centro de la sección.
    Devuelve (externa, interna, porcentaje de exceso de la externa).
    """
    base = pathlib.Path("casos") / caso
    puntos = leer_puntos(base / "constant/polyMesh/points")
    caras = leer_caras(base / "constant/polyMesh/faces")
    inicio, n = parche(base / "constant/polyMesh/boundary", "outlet")
    valores = valores_salida(base / str(tiempo) / "U")
    externa, interna = [], []
    for cara, u in zip(caras[inicio:inicio + n], valores):
        cx = sum(puntos[i][0] for i in cara) / len(cara)
        (externa if cx > x_centro else interna).append(u[1])
    me = sum(externa) / len(externa)
    mi = sum(interna) / len(interna)
    return me, mi, 100 * (me - mi) / mi if mi else float("nan")


def main():
    """Imprime la carga externa de vivo (t=2200) y curvado (t=214)."""
    for caso, tiempo, xc in [("vivo", 2200, 0.0), ("curvado", 214, 0.06)]:
        me, mi, pct = medir(caso, tiempo, xc)
        print(f"{caso}: externa {me:.5f} m/s, interna {mi:.5f} m/s, exceso {pct:.1f} %")


if __name__ == "__main__":
    main()
