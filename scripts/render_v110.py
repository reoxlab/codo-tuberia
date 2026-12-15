"""Renderiza codo-tuberia v1.1.0: comparativa recto/curvado/vivo 90 grados.

Lee campos U y centros de celda (Cx,Cy,Cz) del tiempo final de cada caso
en viz/, rasteriza el plano medio z=0 y compone el video 1080x1920.
Parametros: ninguno (rutas fijas del proyecto). Devuelve: mp4 y portada.
"""
import re, subprocess, pathlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter

BASE = pathlib.Path.home() / "codo-tuberia"
CASOS = [("recto", "Tubo recto", 0.26, None),
         ("curvado", "Codo curvado R = 6 cm", 0.78, 0.42),
         ("vivo", "Codo vivo 90°", 2.82, 2.10)]
W, H, FPS, DUR = 1080, 1920, 30, 45
FONDO, VINO, DORADO, TEXTO = (19, 19, 21), (128, 0, 30), (204, 167, 87), (245, 240, 235)
FUENTE = "/home/rixuko/.fonts/Montserrat-Variable.ttf"


def fuente(tam):
    """Devuelve la fuente Montserrat del tamano pedido en pixeles."""
    return ImageFont.truetype(FUENTE, tam)


def leer_campo(ruta, vector=False):
    """Lee internalField de un campo OpenFOAM; devuelve arreglo numpy."""
    txt = ruta.read_text(errors="ignore")
    m = re.search(r"internalField\s+nonuniform List<[^>]+>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    datos = np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ")
    return datos.reshape(-1, 3) if vector else datos


def panel(caso):
    """Rasteriza |U| en el plano medio del caso; devuelve imagen RGB 960x380."""
    t = sorted((BASE / "viz" / caso).glob("[0-9]*"), key=lambda p: int(p.name))[-1]
    x, y, z = (leer_campo(t / f"Cc{e}") for e in "xyz")
    u = np.linalg.norm(leer_campo(t / "U", vector=True), axis=1)
    sel = np.abs(z) < 0.0025
    x, y, u = x[sel], y[sel], u[sel]
    pw, ph = 960, 380
    img = np.zeros((ph, pw), dtype=float)
    cnt = np.zeros((ph, pw), dtype=float)
    esc = min((pw - 1) / (x.max() - x.min() + 1e-9), (ph - 1) / (y.max() - y.min() + 1e-9))
    xi = ((x - x.min()) * esc + (pw - (x.max() - x.min()) * esc) / 2).astype(int)
    yi = ((y - y.min()) * esc + (ph - (y.max() - y.min()) * esc) / 2).astype(int)
    np.add.at(img, (ph - 1 - yi, xi), u)
    np.add.at(cnt, (ph - 1 - yi, xi), 1)
    img = np.divide(img, cnt, out=np.zeros_like(img), where=cnt > 0)
    # Rellena huecos con el vecino valido mas cercano por filas.
    for fila in img:
        idx = np.where(fila > 0)[0]
        if len(idx):
            fila[:] = fila[idx[np.argmin(np.abs(np.arange(pw)[:, None] - idx[None, :]), axis=1)]]
    v = np.clip(img / 0.11, 0, 1)
    rgb = np.stack([30 + 225 * v, 40 + 160 * v**1.5, 90 + 60 * (1 - v)], axis=-1)
    rgb[cnt == 0] = (28, 28, 32)
    im = Image.fromarray(rgb.astype(np.uint8)).filter(ImageFilter.MaxFilter(7))
    return im.filter(ImageFilter.GaussianBlur(1.2))


def texto_centrado(d, y, s, tam, color=TEXTO):
    """Dibuja texto centrado horizontalmente en la altura y."""
    f = fuente(tam)
    d.text(((W - d.textlength(s, font=f)) / 2, y), s, font=f, fill=color)


def fotograma(t, paneles, logo):
    """Compone el fotograma del segundo t; devuelve imagen PIL."""
    img = Image.new("RGB", (W, H), FONDO)
    d = ImageDraw.Draw(img)
    if logo is not None:
        lg = logo.copy(); lg.thumbnail((300, 110))
        img.paste(lg, (40, 25), lg if lg.mode == "RGBA" else None)
    texto_centrado(d, 150, "¿Por qué un codo frena el agua?", 52)
    texto_centrado(d, 220, "El curvado pierde 3× · el vivo, 10×", 46, DORADO)
    # Paneles con revelado progresivo y barras de presion.
    for i, ((caso, nombre, dp, k), pan) in enumerate(zip(CASOS, paneles)):
        y0 = 310 + i * 440
        d.text((60, y0), nombre, font=fuente(40), fill=TEXTO)
        etiqueta = (f"Δp = {dp:.2f} Pa" + (f"   K = {k:.2f}" if k else "")).replace(".", ",")
        d.text((W - 60 - d.textlength(etiqueta, font=fuente(40)), y0),
               etiqueta, font=fuente(40), fill=DORADO)
        rev = min(1.0, max(0.0, (t - 1 - i * 2) / 6))
        ancho = int(960 * rev)
        if ancho > 0:
            img.paste(pan.crop((0, 0, ancho, 380)), (60, y0 + 55))
        d.rectangle([60, y0 + 55, 1020, y0 + 435], outline=(70, 70, 78), width=2)
    if 20 <= t < 30:  # Fragmento de codigo a mitad del video.
        d.rectangle([60, 700, 1020, 1080], fill=(24, 24, 28), outline=DORADO, width=3)
        lineas = ["# OpenFOAM · agua · Re = 2 000",
                  "D = 0.04 m   R_curvado = 0.06 m",
                  "dp = p_entrada - p_salida",
                  "K  = (dp - friccion) / (0.5*rho*U**2)",
                  "# vivo: K = 2,10 · curvado: K = 0,42"]
        for j, ln in enumerate(lineas):
            d.text((100, 750 + j * 62), ln, font=fuente(38),
                   fill=DORADO if j == 4 else TEXTO)
    if t >= 30:
        texto_centrado(d, 1660, "La esquina viva cuesta 3,2× el codo curvado", 44)
    texto_centrado(d, 1740, "Modelado con OpenFOAM · Sculta · Gmsh", 36, DORADO)
    texto_centrado(d, 1800, "Música propia CC0 1.0", 30, (170, 165, 158))
    if t >= 41:  # Tarjeta final de suscripcion.
        d.rectangle([0, 0, W, H], fill=FONDO)
        if logo is not None:
            lg = logo.copy(); lg.thumbnail((520, 520))
            img.paste(lg, ((W - lg.width) // 2, 480), lg if lg.mode == "RGBA" else None)
        texto_centrado(d, 1080, "Ciencia y tecnología sin humo", 54)
        texto_centrado(d, 1180, "@reoxlab", 64, DORADO)
    return img


def main():
    """Genera video y portada; variante musical por hash md5 del slug % 3."""
    import hashlib
    variantes = ["epica", "ambiente", "pulso"]
    idx = int(hashlib.md5(b"codo-tuberia").hexdigest(), 16) % 3
    musica = pathlib.Path.home() / f"musica-reoxlab/reoxlab-tema-{variantes[idx]}-45s-norm.wav"
    print("variante musical:", variantes[idx])
    paneles = [panel(c[0]) for c in CASOS]
    logo_ruta = BASE / "logo-reoxlab-v2.png"
    logo = Image.open(logo_ruta).convert("RGBA") if logo_ruta.exists() else None
    salida = BASE / "codo-tuberia-9x16-v110.mp4"
    proc = subprocess.Popen(
        ["ffmpeg", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}",
         "-r", str(FPS), "-i", "-", "-i", str(musica), "-t", str(DUR),
         "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "19",
         "-c:a", "aac", "-shortest", str(salida)], stdin=subprocess.PIPE)
    for n in range(FPS * DUR):
        proc.stdin.write(fotograma(n / FPS, paneles, logo).tobytes())
    proc.stdin.close(); proc.wait()
    fotograma(35, paneles, logo).save(BASE / "codo-tuberia-portada-v110.png")
    print("listo:", salida)


if __name__ == "__main__":
    main()
