#!/usr/bin/env python3
"""Escribe el perfil parabólico de entrada en 0/U de cada caso.

Lee puntos y caras de la malla, calcula el centroide de cada cara del
parche inlet y fija U = 2*Umedia*(1-(r/R)^2) en dirección x, con
Umedia = 0,05 m/s y R = 0,02 m. Sin argumentos: procesa vivo, curvado
y recto. Devuelve nada; imprime el caudal discreto de cada perfil.
"""
import re
import pathlib

U_MEDIA = 0.05
R_TUBO = 0.02


def leer_puntos(ruta):
    """Lee la lista de puntos de polyMesh. Devuelve lista de tuplas xyz."""
    texto = pathlib.Path(ruta).read_text()
    cuerpo = texto.split("(", 1)[1].rsplit(")", 1)[0]
    return [tuple(map(float, m.split())) for m in re.findall(r"\(([^)]+)\)", cuerpo)]


def leer_caras(ruta):
    """Lee la lista de caras de polyMesh. Devuelve lista de índices."""
    texto = pathlib.Path(ruta).read_text()
    return [[int(i) for i in m.split()] for m in re.findall(r"\d+\(([\d ]+)\)", texto)]


def parche_inlet(ruta):
    """Devuelve (startFace, nFaces) del parche inlet en boundary."""
    texto = pathlib.Path(ruta).read_text()
    bloque = re.search(r"inlet\s*\{(.*?)\}", texto, re.S).group(1)
    n = int(re.search(r"nFaces\s+(\d+)", bloque).group(1))
    s = int(re.search(r"startFace\s+(\d+)", bloque).group(1))
    return s, n


def procesar(caso):
    """Genera el 0/U con perfil parabólico para un caso. Devuelve caudal."""
    base = pathlib.Path("casos") / caso
    puntos = leer_puntos(base / "constant/polyMesh/points")
    caras = leer_caras(base / "constant/polyMesh/faces")
    inicio, n = parche_inlet(base / "constant/polyMesh/boundary")
    valores = []
    for cara in caras[inicio:inicio + n]:
        cy = sum(puntos[i][1] for i in cara) / len(cara)
        cz = sum(puntos[i][2] for i in cara) / len(cara)
        u = 2 * U_MEDIA * max(0.0, 1 - (cy * cy + cz * cz) / R_TUBO ** 2)
        valores.append(u)
    lista = "\n".join(f"({u:.8f} 0 0)" for u in valores)
    u_file = (base / "0/U").read_text()
    u_file = re.sub(r"inlet\s*\{.*?\n    \}", f"""inlet
    {{
        type            fixedValue;
        value           nonuniform List<vector>
{n}
(
{lista}
)
;
    }}""", u_file, count=1, flags=re.S)
    (base / "0/U").write_text(u_file)
    return sum(valores) / len(valores)


def main():
    """Procesa los tres casos e imprime la velocidad media discreta."""
    for caso in ("vivo", "curvado", "recto", "vivo-fino"):
        print(caso, "Umedia caras inlet:", round(procesar(caso), 5))


if __name__ == "__main__":
    main()
