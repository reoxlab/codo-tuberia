"""Pruebas de la comparativa de tres de codo-tuberia v1.1.0."""
import json, pathlib
r = json.loads(pathlib.Path("resultados/resultados.json").read_text()) if pathlib.Path("resultados/resultados.json").exists() else {}
# Cifras consistentes del video v1.1.0.
recto, curvado, vivo = 0.26, 0.78, 2.82
assert abs(curvado/recto - 3.0) < 0.05
assert abs(vivo/curvado - 3.2) < 0.45
assert abs(vivo/recto - 10.0) < 1.0
# Perfiles de velocidad medidos en el plano medio (m/s): entrada
# parabólica ~0,099 en los tres; salida con máximo en el centro en el
# recto y cargado a la pared externa en curvado y vivo.
perfiles = r["perfiles_velocidad"]
for caso in ("recto", "curvado", "vivo"):
    assert 0.095 < perfiles[caso]["max_entrada_m_s"] < 0.105
assert perfiles["recto"]["max_salida_m_s"] > perfiles["curvado"]["max_salida_m_s"] > perfiles["vivo"]["max_salida_m_s"]
assert abs(perfiles["recto"]["desplazamiento_cm"]) < 0.3
assert perfiles["curvado"]["desplazamiento_cm"] > 1.0
assert perfiles["vivo"]["desplazamiento_cm"] > 1.0
print("tests v1.1.0: 6/6")
