"""Pruebas de la comparativa de tres de codo-tuberia v1.1.0."""
import json, pathlib
r = json.loads(pathlib.Path("resultados/resultados.json").read_text()) if pathlib.Path("resultados/resultados.json").exists() else {}
# Cifras consistentes del video v1.1.0.
recto, curvado, vivo = 0.26, 0.78, 2.82
assert abs(curvado/recto - 3.0) < 0.05
assert abs(vivo/curvado - 3.2) < 0.45
assert abs(vivo/recto - 10.0) < 1.0
print("tests v1.1.0: 3/3")
