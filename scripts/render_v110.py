"""Renderiza codo-tuberia v1.1.0 con flujo en movimiento.

Lee el campo U y los centros de celda del tiempo final de cada caso en
viz/, rasteriza el plano medio z=0 como fondo |U| y advecta partículas
trazadoras con la velocidad real de OpenFOAM sobre cada panel, para que
se vean el avance, la carga a la pared externa del curvado y la
recirculación de la esquina viva, con los perfiles de velocidad
de entrada y salida dibujados sobre cada tubo. Parámetros: ninguno (rutas fijas).
Devuelve: mp4 y portada en la raíz del proyecto.
"""
import re, subprocess, pathlib, hashlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter
from scipy.ndimage import distance_transform_edt

BASE = pathlib.Path.home() / "codo-tuberia"
CASOS = [("recto", "Tubo recto", 0.26, None),
         ("curvado", "Codo curvado R = 6 cm", 0.78, 0.42),
         ("vivo", "Codo vivo 90°", 2.82, 2.10)]
W, H, FPS, DUR = 1080, 1920, 30, 45
PW, PH = 960, 380
FONDO, DORADO, TEXTO = (19, 19, 21), (204, 167, 87), (245, 240, 235)
FUENTE = "/home/rixuko/.fonts/Montserrat-Variable.ttf"
# Factor visual: acelera el trazador respecto al tiempo real para que el
# avance se lea en un vídeo de 45 s sin deformar las líneas de corriente.
FACTOR_FLUJO = 1.5
N_PARTICULAS = 650


def fuente(tam):
    """Devuelve la fuente Montserrat del tamaño pedido en píxeles."""
    return ImageFont.truetype(FUENTE, tam)


def leer_campo(ruta, vector=False):
    """Lee internalField de un campo OpenFOAM; devuelve arreglo numpy."""
    txt = ruta.read_text(errors="ignore")
    m = re.search(r"internalField\s+nonuniform List<[^>]+>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    datos = np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ")
    return datos.reshape(-1, 3) if vector else datos


def datos_caso(caso):
    """Rasteriza |U| y la velocidad en píxeles/s del plano medio del caso.

    Parámetro: nombre del caso en viz/. Devuelve tupla (imagen de fondo,
    vx, vy, máscara del fluido, puntos de entrada) en coordenadas del
    panel 960x380, con vy ya orientada a pantalla (crece hacia abajo).
    """
    t = sorted((BASE / "viz2" / caso).glob("[0-9]*"), key=lambda p: int(p.name))[-1]
    x, y, z = (leer_campo(t / f"Cc{e}") for e in "xyz")
    uvec = leer_campo(t / "U", vector=True)
    sel = np.abs(z) < 0.0025
    x, y, uvec = x[sel], y[sel], uvec[sel]
    esc = min((PW - 1) / (x.max() - x.min() + 1e-9),
              (PH - 1) / (y.max() - y.min() + 1e-9))
    xi = ((x - x.min()) * esc + (PW - (x.max() - x.min()) * esc) / 2).astype(int)
    yi = ((y - y.min()) * esc + (PH - (y.max() - y.min()) * esc) / 2).astype(int)
    fila = PH - 1 - yi
    suma = np.zeros((PH, PW, 3))
    cnt = np.zeros((PH, PW))
    np.add.at(suma, (fila, xi), np.column_stack(
        [np.linalg.norm(uvec, axis=1), uvec[:, 0], uvec[:, 1]]))
    np.add.at(cnt, (fila, xi), 1)
    media = np.divide(suma, cnt[..., None], out=np.zeros_like(suma),
                      where=cnt[..., None] > 0)
    # Rellena huecos con la celda válida más cercana (las celdas no cubren
    # todos los píxeles del panel) y define la máscara del fluido.
    dist, idx = distance_transform_edt(cnt == 0, return_indices=True)
    relleno = media[idx[0], idx[1]]
    mascara = dist <= 3
    vx = relleno[..., 1] * esc * FACTOR_FLUJO
    vy = -relleno[..., 2] * esc * FACTOR_FLUJO
    v = np.clip(relleno[..., 0] / 0.11, 0, 1)
    rgb = np.stack([30 + 225 * v, 40 + 160 * v ** 1.5, 90 + 60 * (1 - v)], axis=-1)
    rgb[~mascara] = (28, 28, 32)
    fondo = Image.fromarray(rgb.astype(np.uint8)).filter(ImageFilter.MaxFilter(7))
    fondo = fondo.filter(ImageFilter.GaussianBlur(1.2))
    # Entrada: franja izquierda del fluido con velocidad entrante clara.
    cols = np.where(mascara.any(axis=0))[0]
    entrada = np.argwhere(mascara & (np.arange(PW)[None, :] <= cols.min() + 14)
                          & (vx > 50))
    perfiles = perfiles_caso(caso, x, y, uvec, esc, x.min(), y.min())
    return fondo, vx, vy, mascara, entrada, perfiles


def _perfil(coord, vel, lo, hi, n=25):
    """Promedia la velocidad axial en n franjas entre lo y hi.

    Parámetros: coordenada transversal y velocidad axial de las celdas,
    extremos de la sección. Devuelve (centros, medias) en m y m/s; las
    franjas sin celdas se interpolan para dibujar una curva continua.
    """
    bordes = np.linspace(lo, hi, n + 1)
    centros = (bordes[:-1] + bordes[1:]) / 2
    medias = np.full(n, np.nan)
    for i in range(n):
        sel = (coord >= bordes[i]) & (coord <= bordes[i + 1])
        if sel.any():
            medias[i] = vel[sel].mean()
    buenas = ~np.isnan(medias)
    return centros, np.interp(centros, centros[buenas], medias[buenas])


def perfiles_caso(caso, x, y, uvec, esc, xmin, ymin):
    """Extrae los perfiles de velocidad de entrada y salida del caso.

    Parámetros: nombre del caso, coordenadas y velocidad de las celdas del
    plano medio, escala px/m y origen físico. Devuelve dict con las curvas
    ya en píxeles del panel y los máximos medidos (m/s y posición en m):
    entrada parabólica a la izquierda; salida a la derecha en el recto y
    arriba en los codos, donde la pared externa es el lado +x.
    """
    def px_x(v):
        """Convierte una coordenada x física a píxel del panel."""
        return (v - xmin) * esc + (PW - (x.max() - xmin) * esc) / 2

    def px_y(v):
        """Convierte una coordenada y física a píxel del panel."""
        return PH - 1 - ((v - ymin) * esc + (PH - (y.max() - ymin) * esc) / 2)

    ent = x < xmin + 0.008
    cy, uy = _perfil(y[ent], uvec[ent, 0], -0.02, 0.02)
    x_base = px_x(xmin) + 6
    curva_ent = [(x_base + max(u, 0) / 0.11 * 110, px_y(c))
                 for c, u in zip(cy, uy)]
    if caso == "recto":
        sal = x > x.max() - 0.008
        cy2, uy2 = _perfil(y[sal], uvec[sal, 0], -0.02, 0.02)
        x_base2 = px_x(x.max()) - 6
        curva_sal = [(x_base2 - max(u, 0) / 0.11 * 110, px_y(c))
                     for c, u in zip(cy2, uy2)]
        centro, coord_max = 0.0, cy2[uy2.argmax()]
    else:
        sal = y > y.max() - 0.008
        lo, hi = x[sal].min(), x[sal].max()
        cx2, ux2 = _perfil(x[sal], uvec[sal, 1], lo, hi)
        y_base2 = px_y(y.max()) + 6
        curva_sal = [(px_x(c), y_base2 + max(u, 0) / 0.11 * 110)
                     for c, u in zip(cx2, ux2)]
        centro, coord_max = (lo + hi) / 2, cx2[ux2.argmax()]
        uy2 = ux2
    return {"entrada": curva_ent, "salida": curva_sal,
            "max_entrada": float(uy.max()), "max_salida": float(uy2.max()),
            "desplazamiento_cm": float((coord_max - centro) * 100)}


def muestrear(campo, pos):
    """Interpola bilinealmente un campo del panel en posiciones (x, y)."""
    x = np.clip(pos[:, 0], 0, PW - 1.001)
    y = np.clip(pos[:, 1], 0, PH - 1.001)
    x0, y0 = x.astype(int), y.astype(int)
    fx, fy = x - x0, y - y0
    return (campo[y0, x0] * (1 - fx) * (1 - fy) + campo[y0, x0 + 1] * fx * (1 - fy)
            + campo[y0 + 1, x0] * (1 - fx) * fy + campo[y0 + 1, x0 + 1] * fx * fy)


def crear_particulas(datos, rng):
    """Siembra partículas por todo el fluido, pesadas por velocidad local.

    Devuelve diccionario con posición, posición previa, edad y vida; la
    siembra inicial llena el panel desde el primer fotograma y las
    reposiciones posteriores nacen en la entrada.
    """
    _, vx, vy, mascara, *_ = datos
    coords = np.argwhere(mascara)[:, ::-1].astype(float)  # (x, y)
    peso = np.hypot(vx[mascara], vy[mascara]) + 20
    elegidas = rng.choice(len(coords), N_PARTICULAS, p=peso / peso.sum())
    pos = coords[elegidas] + rng.uniform(-1, 1, (N_PARTICULAS, 2))
    return {"pos": pos, "prev": pos.copy(),
            "edad": rng.uniform(0, 4, N_PARTICULAS),
            "vida": rng.uniform(4, 8, N_PARTICULAS)}


def avanzar(part, datos, dt, rng):
    """Advecta las partículas un paso dt con la velocidad del campo.

    Repone en la entrada las que salen del fluido, se estancan o agotan
    su vida, para mantener el flujo continuo sin cruzar paredes.
    """
    _, vx, vy, mascara, entrada, *_ = datos
    vel = np.column_stack([muestrear(vx, part["pos"]), muestrear(vy, part["pos"])])
    part["prev"] = part["pos"].copy()
    part["pos"] = part["pos"] + vel * dt
    part["edad"] += dt
    xi = np.clip(part["pos"][:, 0].round().astype(int), 0, PW - 1)
    yi = np.clip(part["pos"][:, 1].round().astype(int), 0, PH - 1)
    fuera = (~mascara[yi, xi] | (part["pos"][:, 0] < 0) | (part["pos"][:, 0] >= PW)
             | (part["pos"][:, 1] < 0) | (part["pos"][:, 1] >= PH))
    lenta = (np.hypot(vel[:, 0], vel[:, 1]) < 8) & (part["edad"] > 2)
    muertas = fuera | lenta | (part["edad"] > part["vida"])
    if muertas.any() and len(entrada):
        nacen = entrada[rng.integers(0, len(entrada), muertas.sum())][:, ::-1]
        part["pos"][muertas] = nacen + rng.uniform(-1, 1, (muertas.sum(), 2))
        part["prev"][muertas] = part["pos"][muertas]
        part["edad"][muertas] = 0
        part["vida"][muertas] = rng.uniform(4, 8, muertas.sum())


def texto_centrado(d, y, s, tam, color=TEXTO):
    """Dibuja texto centrado horizontalmente en la altura y."""
    f = fuente(tam)
    d.text(((W - d.textlength(s, font=f)) / 2, y), s, font=f, fill=color)


def fotograma(t, paneles, logo, particulas):
    """Compone el fotograma del segundo t con partículas en movimiento."""
    img = Image.new("RGB", (W, H), FONDO)
    d = ImageDraw.Draw(img)
    if logo is not None:
        lg = logo.copy(); lg.thumbnail((300, 110))
        img.paste(lg, (40, 25), lg if lg.mode == "RGBA" else None)
    texto_centrado(d, 150, "¿Por qué un codo frena el agua?", 52)
    texto_centrado(d, 220, "El curvado pierde 3× · el vivo, 10×", 46, DORADO)
    d.line([250, 292, 310, 292], fill=DORADO, width=5)
    d.text((322, 276), "entrada máx 0,099 m/s", font=fuente(30), fill=TEXTO)
    d.line([660, 292, 720, 292], fill=(120, 220, 255), width=5)
    d.text((732, 276), "perfil salida", font=fuente(30), fill=TEXTO)
    for i, ((caso, nombre, dp, k), datos, part) in enumerate(
            zip(CASOS, paneles, particulas)):
        y0 = 330 + i * 435
        d.text((60, y0), nombre, font=fuente(40), fill=TEXTO)
        etiqueta = (f"Δp = {dp:.2f} Pa" + (f"   K = {k:.2f}" if k else "")).replace(".", ",")
        d.text((W - 60 - d.textlength(etiqueta, font=fuente(40)), y0),
               etiqueta, font=fuente(40), fill=DORADO)
        img.paste(datos[0], (60, y0 + 55))
        # Estelas y cabezas de las partículas advectadas.
        for (px, py), (qx, qy) in zip(part["prev"], part["pos"]):
            d.line([60 + px, y0 + 55 + py, 60 + qx, y0 + 55 + qy],
                   fill=(255, 244, 214), width=3)
            d.ellipse([60 + qx - 3, y0 + 55 + qy - 3, 60 + qx + 3, y0 + 55 + qy + 3],
                      fill=(255, 255, 255))
        # Perfiles de velocidad reales sobre el tubo: entrada dorada y
        # salida cian, con la misma escala en los tres casos.
        perfiles = datos[5]
        for clave, color in (("entrada", DORADO), ("salida", (120, 220, 255))):
            puntos = [(60 + px, y0 + 55 + py) for px, py in perfiles[clave]]
            d.line(puntos, fill=color, width=6, joint="curve")
        desp = perfiles["desplazamiento_cm"]
        donde = ("en el centro" if abs(desp) < 0.3 else
                 f"{abs(desp):.1f} cm hacia la pared externa".replace(".", ","))
        nota = (f"salida máx {perfiles['max_salida']:.3f} m/s · {donde}"
                ).replace(".", ",")
        # La nota va abajo en el recto y arriba en los codos, donde el
        # panel está vacío y no tapa el perfil de entrada.
        ny = y0 + 382 if i == 0 else y0 + 190
        d.rectangle([70, ny, 80 + d.textlength(nota, font=fuente(30)),
                     ny + 46], fill=(19, 19, 21))
        d.text((78, ny + 6), nota, font=fuente(30), fill=(120, 220, 255))
        d.rectangle([60, y0 + 55, 1020, y0 + 435], outline=(70, 70, 78), width=2)
    if 21 <= t < 28:  # Fragmento de código a mitad del vídeo.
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
    if t >= 41:  # Tarjeta final de suscripción.
        d.rectangle([0, 0, W, H], fill=FONDO)
        if logo is not None:
            lg = logo.copy(); lg.thumbnail((520, 520))
            img.paste(lg, ((W - lg.width) // 2, 480), lg if lg.mode == "RGBA" else None)
        texto_centrado(d, 1080, "Ciencia y tecnología sin humo", 54)
        texto_centrado(d, 1180, "@reoxlab", 64, DORADO)
    return img


def main():
    """Genera vídeo y portada; variante musical por hash md5 del slug % 3."""
    variantes = ["epica", "ambiente", "pulso"]
    idx = int(hashlib.md5(b"codo-tuberia").hexdigest(), 16) % 3
    musica = pathlib.Path.home() / f"musica-reoxlab/reoxlab-tema-{variantes[idx]}-45s-norm.wav"
    print("variante musical:", variantes[idx])
    paneles = [datos_caso(c[0]) for c in CASOS]
    rng = np.random.default_rng(42)
    particulas = [crear_particulas(datos, rng) for datos in paneles]
    # Pre-rodaje: el flujo ya viene en marcha en el primer fotograma.
    for _ in range(90):
        for part, datos in zip(particulas, paneles):
            avanzar(part, datos, 1 / FPS, rng)
    logo_ruta = BASE / "logo-reoxlab-v2.png"
    logo = Image.open(logo_ruta).convert("RGBA") if logo_ruta.exists() else None
    salida = BASE / "codo-tuberia-9x16-v110.mp4"
    proc = subprocess.Popen(
        ["ffmpeg", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}",
         "-r", str(FPS), "-i", "-", "-i", str(musica), "-t", str(DUR),
         "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "19",
         "-c:a", "aac", "-shortest", str(salida)], stdin=subprocess.PIPE)
    for n in range(FPS * DUR):
        for part, datos in zip(particulas, paneles):
            avanzar(part, datos, 1 / FPS, rng)
        proc.stdin.write(fotograma(n / FPS, paneles, logo, particulas).tobytes())
    proc.stdin.close(); proc.wait()
    fotograma(35, paneles, logo, particulas).save(BASE / "codo-tuberia-portada-v110.png")
    print("listo:", salida)


if __name__ == "__main__":
    main()
