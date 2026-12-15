# -*- coding: utf-8 -*-
"""
Cartographie de l'exposition à la submersion côtière par MRC
(Total Water Level = niveau au repos + supplément de vagues, SSP5-8.5 p50).

Figures produites (PNG 300 dpi, dossier --out) :
  01_synthese_mrc_TWL.png        chiffres clés, carte du taux de bâtiments
                                 exposés pour 1 000 habitants et valeur exposée
  02_batiments_mrc_TWL.png       bâtiments exposés, 2060 et 2100
  03_installations_sante_TWL.png installations de santé exposées, une par une
  04_puits_mrc_TWL.png           puits exposés, 2060 et 2100
  exposition_mrc_TWL.csv         tableau par MRC (séparateur ;)

Données attendues sous --donnees (recherche récursive) :
  <horizon>_ssp585-slr-p50/infra-batiments.gpkg      couches « batiments (still_water_level) »
  <horizon>_ssp585-slr-p50/infra-puits.gpkg          et « ... (total_water_level) »
  <horizon>_ssp585-slr-p50/infra-installations.gpkg
  DR_2021_QC_LimNum_harmo.shp   limites des MRC (champ CO_MRC, Population)
  ne_10m_land.geojson           terres émergées (Natural Earth)

Règles de nettoyage (reprises de prep.py) : doublons exacts retirés,
profondeur > 0, bâtiments « Disparu », « Erroné », « Indéterminé » exclus.
« Avec vagues » (TWL) = union des couches still_water_level et total_water_level.

Exemple (Windows) :
    python cartographie_mrc.py
    python cartographie_mrc.py --donnees "D:\\v3" --out cartes_mrc
"""
import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

DONNEES = r"\\sabre.uqar.ca\ldgizc-etu\Pape Latyr Faye\Thése Pape\Article 2\v3"
HORIZONS = (2060, 2100)
SCENARIO_SSP = "ssp585-slr-p50"
CRS = "EPSG:32198"                       # Québec Lambert (NAD83)
EXCLUS = ["Disparu", "Erroné", "Indéterminé"]
VARIABLES = ("still_water_level", "total_water_level")

REGIONS = {"01": "Bas-Saint-Laurent",
           "11": "Gaspésie–Îles-de-la-Madeleine",
           "09": "Côte-Nord"}
# Ordre de lecture le long de la côte : rive sud d'ouest en est, Gaspésie,
# Îles, puis Côte-Nord d'ouest en est.
ORDRE_MRC = ["14", "12", "11", "10", "09", "08",
             "04", "03", "02", "05", "06", "01",
             "95", "96", "971", "981", "982"]
REGION_MRC = {**{c: "01" for c in ["14", "12", "11", "10", "09", "08", "07", "13"]},
              **{c: "11" for c in ["04", "03", "02", "05", "06", "01"]},
              **{c: "09" for c in ["95", "96", "971", "972", "981", "982"]}}
# Noms courts pour les étiquettes
NOM_COURT = {"01": "Îles-de-la-Madeleine", "95": "La Haute-Côte-Nord",
             "982": "Le Golfe-du-\nSaint-Laurent"}
# Placement des étiquettes (côté terre) : décalage en points typographiques
# et alignement horizontal.  Rive sud et baie des Chaleurs : sous le symbole
# ou au nord selon la côte ; Côte-Nord : au-dessus.
ETIQ_POS = {
    "14": (10, -12, "left"), "12": (-8, 10, "right"), "11": (-2, -40, "center"),
    "10": (2, -14, "left"), "09": (8, 14, "left"), "08": (6, -14, "left"),
    "04": (0, -16, "center"), "03": (12, 2, "left"), "02": (12, -4, "left"),
    "05": (6, -16, "left"), "06": (-8, -18, "right"), "01": (12, 0, "left"),
    "95": (-10, 8, "right"), "96": (-8, 12, "right"), "971": (0, 14, "center"),
    "981": (0, 14, "center"), "982": (0, 14, "center"),
}

# --------------------------------------------------------------------------- #
# Style : encres de texte, surfaces et rampe séquentielle (bleu, une teinte)
# --------------------------------------------------------------------------- #
TXT = "#191919"          # texte principal
TXT2 = "#666666"         # texte secondaire
TXT3 = "#8c8c8c"         # notes, sources
MER = "#f4f7fa"
TERRE = "#e8e6e1"
TERRE_HORS = "#f0efec"   # MRC sans enjeu exposé / hors zone
TRAIT_COTE = "#b5b3ad"
LIMITE = "#ffffff"
BLEU = {100: "#cce3fd", 150: "#b6d5f8", 250: "#84b9f3", 400: "#338ced",
        450: "#257de0", 550: "#1b64be", 700: "#0e3d7e"}
C2100 = BLEU[250]        # horizon le plus lointain : clair (anneau extérieur)
C2060 = BLEU[550]        # horizon proche : foncé (disque intérieur)


def style():
    import matplotlib as mpl
    from matplotlib import font_manager
    familles = {f.name for f in font_manager.fontManager.ttflist}
    police = next((p for p in ("Inter", "Segoe UI", "Calibri", "Arial",
                               "Liberation Sans") if p in familles), "DejaVu Sans")
    mpl.rcParams.update({
        "font.family": police, "font.size": 9, "text.color": TXT,
        "axes.edgecolor": "#cfcfcf", "axes.labelcolor": TXT2,
        "xtick.color": TXT2, "ytick.color": TXT2, "axes.linewidth": 0.6,
        "figure.facecolor": "white", "savefig.facecolor": "white",
        "axes.titleweight": "semibold", "axes.titlesize": 11,
    })


def fr(n, dec=0):
    """Nombre au format français (espace fine insécable pour les milliers)."""
    s = f"{n:,.{dec}f}".replace(",", "\u202f").replace(".", ",")
    return s


# --------------------------------------------------------------------------- #
# Recherche des fichiers
# --------------------------------------------------------------------------- #
def chercher(nom, racine, preference="", profondeur_max=5):
    if not racine or not os.path.isdir(racine):
        return None
    trouves = []
    racine = os.path.abspath(racine)
    for dossier, sous, fichiers in os.walk(racine):
        if dossier[len(racine):].count(os.sep) >= profondeur_max:
            sous[:] = []
        if nom in fichiers:
            trouves.append(os.path.join(dossier, nom))
    if not trouves:
        return None
    trouves.sort(key=lambda c: (preference.lower() not in c.lower(), len(c)))
    return trouves[0]


# --------------------------------------------------------------------------- #
# Enjeux exposés (TWL = still ∪ total)
# --------------------------------------------------------------------------- #
def code_mrc(s):
    s = s.astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
    return s.where(s.str.len() != 1, "0" + s)


def charger_enjeux(racine, horizon, type_):
    import geopandas as gpd
    import pyogrio
    f = chercher(f"infra-{type_}.gpkg", racine, f"{horizon}_{SCENARIO_SSP}")
    if f is None or f"{horizon}_" not in f:
        sys.exit(f"[!] infra-{type_}.gpkg introuvable pour {horizon} sous {racine}")
    couches = [c for c, _ in pyogrio.list_layers(f)]
    morceaux = []
    for v in VARIABLES:
        nom = f"{type_} ({v})"
        if nom in couches:
            d = gpd.read_file(f, layer=nom)
            d["variable"] = v
            morceaux.append(d)
    if not morceaux:
        return None
    d = pd.concat(morceaux, ignore_index=True)
    d = gpd.GeoDataFrame(d, geometry="geometry", crs=morceaux[0].crs).to_crs(CRS)
    cles = [c for c in d.columns if c not in ("geometry", "variable")]
    d["_wkt"] = d.geometry.to_wkt()
    d = d.drop_duplicates(subset=cles + ["_wkt"]).drop(columns="_wkt")
    d = d[pd.to_numeric(d["depth"], errors="coerce") > 0]
    if type_ == "batiments" and "clas_bat24" in d:
        d = d[~d["clas_bat24"].isin(EXCLUS)]
    col = "mrs_co_mrc" if "mrs_co_mrc" in d else "MRC_CODE"
    d["co_mrc"] = code_mrc(d[col])
    d["horizon"] = horizon
    print(f"  {horizon} {type_:<13} {len(d):>7} exposés (TWL)")
    return d


def tableau_mrc(enjeux, noms):
    """Agrège par MRC : bâtiments, valeur (M$), puits, installations."""
    lignes = []
    for h in HORIZONS:
        b, p, i = (enjeux[(h, t)] for t in ("batiments", "puits", "installations"))
        g = pd.DataFrame({
            "batiments": b.groupby("co_mrc").size(),
            "valeur_M$": pd.to_numeric(b["val_imbl"], errors="coerce")
                           .groupby(b["co_mrc"]).sum() / 1e6,
            "puits": p.groupby("co_mrc").size(),
            "installations": i.groupby("co_mrc").size(),
        }).fillna(0)
        g.columns = [f"{c}_{h}" for c in g.columns]
        lignes.append(g)
    t = pd.concat(lignes, axis=1).fillna(0)
    for c in t.columns:
        if not c.startswith("valeur"):
            t[c] = t[c].astype(int)
    t.index.name = "co_mrc"
    t["nom_mrc"] = [noms.get(c, c) for c in t.index]
    t["region"] = [REGIONS.get(REGION_MRC.get(c, ""), "") for c in t.index]
    ordre = {c: k for k, c in enumerate(ORDRE_MRC)}
    t = t.loc[sorted(t.index, key=lambda c: ordre.get(c, 99))]
    return t


# --------------------------------------------------------------------------- #
# Fond : terres et limites de MRC
# --------------------------------------------------------------------------- #
def emprise(enjeux, marge=45_000):
    import geopandas as gpd
    pts = pd.concat([enjeux[k].geometry for k in enjeux])
    x0, y0, x1, y1 = gpd.GeoSeries(pts).total_bounds
    return x0 - marge, y0 - marge, x1 + marge, y1 + marge


ICI = os.path.dirname(os.path.abspath(__file__))
TERRES_LIVREES = os.path.join(ICI, "donnees", "terres_est_quebec.gpkg")


def charger_terres(racine, bbox, chemin=None):
    """Terres émergées (Natural Earth 1:10 M).  Un extrait pour l'Est du Québec
    est livré avec le script (donnees/terres_est_quebec.gpkg)."""
    import geopandas as gpd
    from shapely.geometry import box
    f = chemin or (TERRES_LIVREES if os.path.isfile(TERRES_LIVREES) else None) \
        or chercher("ne_10m_land.geojson", racine) or chercher("ne_10m_land.shp", racine)
    if f is None:
        sys.exit("[!] Trait de côte introuvable : copie le dossier « donnees » livré avec "
                 "le script à côté de cartographie_mrc.py, ou donne --terres ne_10m_land.geojson")
    print(f"  trait de côte : {f}")
    cadre = gpd.GeoSeries([box(*bbox)], crs=CRS).buffer(200_000)
    terres = gpd.read_file(f)
    if terres.crs is None or terres.crs.to_epsg() != 32198:
        c4326 = cadre.to_crs(4326)
        terres = gpd.clip(terres.to_crs(4326), box(*c4326.total_bounds)).explode(index_parts=False)
        terres = terres[~terres.is_empty].to_crs(CRS)
    terres = gpd.clip(terres, box(*cadre.total_bounds))
    terres["geometry"] = terres.geometry.buffer(0)
    return terres[terres.is_valid & ~terres.is_empty]


def chercher_large(nom, racine, niveaux_parents=3):
    """Cherche sous `racine`, puis sous ses dossiers parents (jusqu'à 3 niveaux)."""
    f = chercher(nom, racine)
    d = os.path.abspath(racine) if racine else ""
    for _ in range(niveaux_parents):
        if f or not d:
            break
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
        print(f"  ... recherche de {nom} sous {d}")
        f = chercher(nom, d, profondeur_max=4)
    return f


def charger_mrc(racine, chemin=None):
    """Limites des MRC (DR 2021, champs CO_MRC, NOM_MRC, Population).
    Retourne (GeoDataFrame | None, noms, population)."""
    import geopandas as gpd
    f = chemin or chercher_large("DR_2021_QC_LimNum_harmo.shp", racine)
    if f and os.path.isfile(f):
        g = gpd.read_file(f).to_crs(CRS)
        g["co_mrc"] = code_mrc(g["CO_MRC"])
        print(f"  limites MRC : {f}")
        return g, dict(zip(g.co_mrc, g.NOM_MRC)), dict(zip(g.co_mrc, g.Population))
    print("\n" + "=" * 78 +
          "\n[!] LIMITES DES MRC INTROUVABLES (DR_2021_QC_LimNum_harmo.shp).\n"
          "    Les cartes sont faites sans limites de MRC (symboles seulement) et la\n"
          "    carte du taux pour 1 000 habitants est remplacée par la valeur exposée.\n"
          "    Pour les limites, relance avec le chemin du fichier, par exemple :\n"
          '    python cartographie_mrc.py --mrc "...\\Limites QC\\Limites MRC\\'
          'DR_2021_QC_LimNum_harmo.shp"\n' + "=" * 78 + "\n")
    return None, {}, {}


# --------------------------------------------------------------------------- #
# Éléments de carte
# --------------------------------------------------------------------------- #
def fond(ax, bbox, terres, mrc, remplissage=None):
    ax.set_facecolor(MER)
    if terres is not None:
        terres.plot(ax=ax, color=TERRE_HORS if mrc is not None else TERRE,
                    edgecolor="none", zorder=1)
    if mrc is not None:
        if remplissage is None:
            mrc.plot(ax=ax, color=TERRE, edgecolor="none", zorder=2)
        else:
            mrc.plot(ax=ax, color=remplissage, edgecolor="none", zorder=2)
        if terres is not None:   # MRC « harmonisées » : on retire la mer
            mer = terres.union_all()
            mrc_terre = mrc.copy()
            mrc_terre["geometry"] = mrc.geometry.intersection(mer)
        else:
            mrc_terre = mrc
        mrc_terre.boundary.plot(ax=ax, color=LIMITE, linewidth=0.9, zorder=3)
    if terres is not None:
        terres.boundary.plot(ax=ax, color=TRAIT_COTE, linewidth=0.45, zorder=4)
    ax.set_xlim(bbox[0], bbox[2])
    ax.set_ylim(bbox[1], bbox[3])
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_anchor("C")
    for s in ax.spines.values():
        s.set_visible(False)


def masquer_mer(ax, mrc, terres):
    """Les MRC harmonisées couvrent la mer : on repeint la mer par-dessus."""
    if terres is None or mrc is None:
        return
    import geopandas as gpd
    from shapely.geometry import box
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    mer = box(x0, y0, x1, y1).difference(terres.union_all())
    gpd.GeoSeries([mer], crs=CRS).plot(ax=ax, color=MER, edgecolor="none", zorder=2.5)


def echelle_nord(ax, longueur_km=100):
    ax.set_xlabel(""); ax.set_ylabel("")
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    L = longueur_km * 1000
    x, y = x0 + 0.02 * (x1 - x0), y0 + 0.80 * (y1 - y0)
    h = 0.006 * (y1 - y0)
    ax.fill([x, x + L / 2, x + L / 2, x], [y, y, y + h, y + h], color=TXT2, zorder=20, lw=0)
    ax.fill([x + L / 2, x + L, x + L, x + L / 2], [y, y, y + h, y + h],
            facecolor="white", edgecolor=TXT2, lw=0.6, zorder=20)
    for k, t in ((0, "0"), (0.5, f"{longueur_km // 2}"), (1, f"{longueur_km} km")):
        ax.text(x + k * L, y + 2.4 * h, t, ha="center", va="bottom",
                fontsize=7, color=TXT2, zorder=20)
    # Flèche du nord, discrète
    xn, yn = x + L + 0.03 * (x1 - x0), y - 0.005 * (y1 - y0)
    ax.annotate("", xy=(xn, yn + 0.07 * (y1 - y0)), xytext=(xn, yn),
                arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.5",
                                color=TXT2, lw=0.8), zorder=20)
    ax.text(xn, yn + 0.075 * (y1 - y0), "N", ha="center", va="bottom",
            fontsize=8, color=TXT2, fontweight="semibold", zorder=20)


def ancres(enjeux_ref):
    """Position du symbole de chaque MRC : médiane des enjeux exposés."""
    g = enjeux_ref.groupby("co_mrc")
    return pd.DataFrame({"x": g.geometry.apply(lambda s: np.median(s.x)),
                         "y": g.geometry.apply(lambda s: np.median(s.y))})


def nom_etiquette(code, noms):
    return NOM_COURT.get(code, noms.get(code, code))


def etiquettes(ax, pos, noms, valeurs=None, codes=None, taille=7.5, rayons=None):
    """Nom de la MRC (gris) et valeur (gras, plus près du symbole) ; trait de
    rappel si l'étiquette est éloignée du symbole."""
    import matplotlib.patheffects as pe
    halo = [pe.withStroke(linewidth=2.6, foreground="white", alpha=0.92)]
    lh = taille * 1.2
    for c in (codes if codes is not None else pos.index):
        if c not in pos.index:
            continue
        dx, dy, ha = ETIQ_POS.get(c, (0, -14, "center"))
        r = float(rayons.get(c, 0)) if rayons is not None else 0.0
        if r:   # l'étiquette commence au bord du cercle
            if dy:
                dy = dy + np.sign(dy) * max(r - 8, 0)
            if dx and (not dy or ha != "center"):
                dx = dx + np.sign(dx) * max(r * (0.75 if dy else 1.0) - 6, 0)
        nom = nom_etiquette(c, noms)
        nl = nom.count("\n") + 1
        val = valeurs[c] if valeurs is not None and c in valeurs.index else None
        if dy < 0:            # sous le symbole : nom puis valeur
            yn, yv, va = dy, dy - nl * lh, "top"
        elif dy > 0:          # au-dessus : valeur sous le nom
            yn, yv, va = dy + (lh if val else 0), dy, "bottom"
        else:                 # à côté
            yn, yv, va = (lh / 2 if val else 0), -lh / 2, "center"
        fleche = None
        if abs(dy) > 24 + r or abs(dx) > 24 + r:
            fleche = dict(arrowstyle="-", color=TXT3, lw=0.5, shrinkA=0, shrinkB=3,
                          relpos=(0.5, 1) if dy < 0 else (0.5, 0))
        ax.annotate(nom, (pos.x[c], pos.y[c]), xytext=(dx, yn),
                    textcoords="offset points", ha=ha, va=va, fontsize=taille,
                    color=TXT2, zorder=30, path_effects=halo, linespacing=1.0,
                    arrowprops=fleche)
        if val:
            ax.annotate(val, (pos.x[c], pos.y[c]), xytext=(dx, yv),
                        textcoords="offset points", ha=ha, va=va, fontsize=taille,
                        color=TXT, fontweight="semibold", zorder=30, path_effects=halo)


def titre(fig, pos, texte, sous_titre):
    g = pos["_g"]
    fig.text(g, texte_haut(fig, pos, "titre", 0.30), texte, fontsize=15,
             fontweight="semibold", color=TXT, ha="left", va="top")
    fig.text(g, texte_haut(fig, pos, "titre", 0.62), sous_titre, fontsize=9.5,
             color=TXT2, ha="left", va="top")


def source(fig, pos, approx):
    t = ("Approche statique : profondeur = niveau d'eau total − altitude (CGVD28). "
         "Scénario SSP5-8.5, médiane (p50). « Avec vagues » = union des couches niveau au "
         "repos et supplément de vagues.\nBâtiments disparus, erronés ou indéterminés exclus. "
         "Fond : Natural Earth.  Projection : Québec Lambert (EPSG:32198).")
    if approx:
        t += "  Limites de MRC non disponibles lors de la production de cette figure."
    fig.text(pos["_g"], texte_haut(fig, pos, "source", 0.12), t, fontsize=6.6,
             color=TXT3, ha="left", va="top", linespacing=1.45)


def cercles(ax, pos, v60, v100, echelle):
    """Cercles proportionnels emboîtés : 2100 (clair) et 2060 (foncé)."""
    ordre = v100.sort_values(ascending=False).index
    for c in ordre:
        if c not in pos.index:
            continue
        for v, col, z in ((v100.get(c, 0), C2100, 10), (v60.get(c, 0), C2060, 11)):
            if v <= 0:
                continue
            ax.scatter(pos.x[c], pos.y[c], s=v * echelle, color=col,
                       edgecolor="white", linewidth=0.9, zorder=z)


def panneau(ax, x, y, w, h):
    """Fond blanc discret derrière une légende (coordonnées d'axes)."""
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.01",
                                transform=ax.transAxes, facecolor="white", alpha=0.88,
                                edgecolor="#e4e4e4", lw=0.5, zorder=35))


def legende_cercles(ax, valeurs, echelle, x, y, titre_leg, unite=""):
    """Cercles emboîtés alignés par le bas, à la même échelle que la carte."""
    tr = ax.transAxes
    fig = ax.figure
    p = ax.get_position()
    h_pt = p.height * fig.get_figheight() * 72
    w_pt = p.width * fig.get_figwidth() * 72
    rmax_pt = np.sqrt(max(valeurs) * echelle / np.pi)
    ry, rx = rmax_pt / h_pt, rmax_pt / w_pt
    base = y - 0.035 - 2 * ry
    cx = x + rx + 0.004
    panneau(ax, x - 0.012, base - 0.085, 2 * rx + 0.115, (y + 0.035) - (base - 0.085))
    ax.text(x, y, titre_leg, transform=tr, fontsize=7.5, color=TXT, va="bottom",
            fontweight="semibold", zorder=40)
    for v in sorted(valeurs, reverse=True):
        r_pt = np.sqrt(v * echelle / np.pi)
        cy = base + r_pt / h_pt
        ax.scatter([cx], [cy], s=v * echelle, transform=tr, facecolor="none",
                   edgecolor=TXT2, lw=0.6, zorder=40)
        yt = base + 2 * r_pt / h_pt
        ax.plot([cx, cx + rx + 0.012], [yt, yt], transform=tr, color=TXT3, lw=0.5, zorder=40)
        ax.text(cx + rx + 0.016, yt, fr(v) + unite, transform=tr, fontsize=7,
                color=TXT2, va="center", zorder=40)
    yy = base - 0.045
    for k, (col, lab) in enumerate(((C2060, "2060"), (C2100, "2100"))):
        ax.scatter([x + 0.006 + k * 0.06], [yy], s=55, color=col, edgecolor="white",
                   lw=0.8, transform=tr, zorder=40)
        ax.text(x + 0.018 + k * 0.06, yy, lab, transform=tr, fontsize=7.5, color=TXT2,
                va="center", zorder=40)


def colonnes(ax, t, col60, col100, unite="", dec=0, ylabel=""):
    """Colonnes groupées par MRC, d'ouest en est, regroupées par région."""
    x = np.arange(len(t))
    w = 0.38
    v60, v100 = t[col60].values, t[col100].values
    ax.bar(x - w / 2 - 0.01, v60, w, color=C2060, label="2060", zorder=3)
    ax.bar(x + w / 2 + 0.01, v100, w, color=C2100, label="2100", zorder=3)
    for xi, v in zip(x, v100):
        if v > 0:
            ax.text(xi + w / 2 + 0.01, v, fr(v, dec), ha="center", va="bottom",
                    fontsize=6.5, color=TXT2, rotation=0)
    ax.set_xticks(x)
    ax.set_xticklabels([NOM_COURT.get(c, t.nom_mrc[c]).replace("\n", "") for c in t.index],
                       rotation=40, ha="right", fontsize=7.2, color=TXT2)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.tick_params(axis="y", labelsize=7, length=0)
    ax.yaxis.set_major_formatter(
        __import__("matplotlib").ticker.FuncFormatter(lambda v, _: fr(v, 0)))
    ax.grid(axis="y", color="#ececec", lw=0.6, zorder=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlim(-0.6, len(t) - 0.4)
    ax.set_ylabel(ylabel, fontsize=7.5, color=TXT2)
    ax.margins(y=0.12)
    # Séparateurs et noms de régions
    reg = t["region"].values
    debut = 0
    for k in range(1, len(t) + 1):
        if k == len(t) or reg[k] != reg[debut]:
            if k < len(t):
                ax.axvline(k - 0.5, color="#d0d0d0", lw=0.6, zorder=1)
            ax.text((debut + k - 1) / 2, 1.0, reg[debut], transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=7.5, color=TXT, fontweight="semibold")
            debut = k
    ax.legend(loc="upper right", frameon=False, fontsize=7.5, ncol=2,
              bbox_to_anchor=(1.0, 1.13), handlelength=1, handleheight=0.9)


# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
LARGEUR = 13.0           # pouces


def ajuster(bbox, aspect):
    """Agrandit l'emprise pour qu'elle ait exactement le rapport largeur/hauteur
    de la zone de carte (pas de bandes vides)."""
    x0, y0, x1, y1 = bbox
    w, h = x1 - x0, y1 - y0
    if w / h < aspect:
        d = (h * aspect - w) / 2; x0, x1 = x0 - d, x1 + d
    else:
        d = (w / aspect - h) / 2; y0, y1 = y0 - d, y1 + d
    return x0, y0, x1, y1


def mise_en_page(blocs, bbox, gauche=0.35, droite=0.35):
    """Empile des blocs verticaux (nom, hauteur en pouces ; « carte » = hauteur
    déduite de l'emprise).  Retourne fig, {nom: (y0, y1) en fraction}, bbox."""
    import matplotlib.pyplot as plt
    lc = LARGEUR - gauche - droite
    asp = (bbox[2] - bbox[0]) / (bbox[3] - bbox[1])
    hauteurs = [(n, lc / asp if h == "carte" else h) for n, h in blocs]
    H = sum(h for _, h in hauteurs)
    fig = plt.figure(figsize=(LARGEUR, H))
    pos, y = {}, H
    for n, h in hauteurs:
        pos[n] = ((y - h) / H, y / H)
        y -= h
    pos["_g"], pos["_d"], pos["_H"] = gauche / LARGEUR, 1 - droite / LARGEUR, H
    return fig, pos, ajuster(bbox, asp)


def axes(fig, pos, nom, g=None, d=None, haut=0.0, bas=0.0):
    y0, y1 = pos[nom]
    g = pos["_g"] if g is None else g
    d = pos["_d"] if d is None else d
    H = pos["_H"]
    return fig.add_axes([g, y0 + bas / H, d - g, (y1 - y0) - (haut + bas) / H])


def texte_haut(fig, pos, nom, dy_pouces):
    """Ordonnée (fraction) à dy pouces sous le haut du bloc."""
    return pos[nom][1] - dy_pouces / pos["_H"]

def legende_rampe(ax, couleurs, etiq, titre_leg, x, y, w=0.042, aucun=True):
    import matplotlib.pyplot as plt
    tr = ax.transAxes
    panneau(ax, x - 0.012, y - (0.115 if aucun else 0.05), len(couleurs) * (w + 0.002) + 0.022,
            (0.19 if aucun else 0.125) + 0.035)
    ax.text(x, y + 0.045, titre_leg, transform=tr, fontsize=7.5, fontweight="semibold",
            color=TXT, va="bottom", zorder=40, linespacing=1.15)
    for k, (col, e) in enumerate(zip(couleurs, etiq)):
        ax.add_patch(plt.Rectangle((x + k * (w + 0.002), y), w, 0.028, color=col,
                                   transform=tr, zorder=40, lw=0))
        ax.text(x + k * (w + 0.002) + w / 2, y - 0.01, e, transform=tr, fontsize=6.6,
                color=TXT2, ha="center", va="top", zorder=40)
    if aucun:
        ax.add_patch(plt.Rectangle((x, y - 0.095), w * 0.6, 0.028, facecolor=TERRE_HORS,
                                   edgecolor="#cfcfcf", lw=0.5, transform=tr, zorder=40))
        ax.text(x + w * 0.6 + 0.008, y - 0.081, "MRC sans enjeu exposé", transform=tr,
                fontsize=6.8, color=TXT2, va="center", zorder=40)


def figure_synthese(t, enjeux, mrc, terres, bbox, noms, pop, approx, out):
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    fig, pos, bbox = mise_en_page([("titre", 0.95), ("chiffres", 1.25), ("carte", "carte"),
                                   ("colonnes", 2.6), ("source", 0.5)], bbox)
    titre(fig, pos, "Exposition à la submersion côtière par MRC — niveau d'eau total (avec vagues)",
          "Est du Québec maritime, scénario SSP5-8.5 (p50), horizons 2060 et 2100")

    # Chiffres clés
    cles = [("Bâtiments exposés", "batiments", 0, ""),
            ("Valeur foncière exposée", "valeur_M$", 0, " M$"),
            ("Puits exposés", "puits", 0, ""),
            ("Installations de santé exposées", "installations", 0, "")]
    g, d = pos["_g"], pos["_d"]
    for k, (lab, c, dec, u) in enumerate(cles):
        x = g + k * (d - g) / 4
        fig.text(x, texte_haut(fig, pos, "chiffres", 0.05), lab, fontsize=8.5, color=TXT2, va="top")
        fig.text(x, texte_haut(fig, pos, "chiffres", 0.27), fr(t[f"{c}_2100"].sum(), dec) + u,
                 fontsize=22, fontweight="semibold", color=TXT, va="top")
        fig.text(x, texte_haut(fig, pos, "chiffres", 0.78),
                 f"en 2100  ·  {fr(t[f'{c}_2060'].sum(), dec)}{u} en 2060",
                 fontsize=8, color=TXT2, va="top")
    yl = texte_haut(fig, pos, "chiffres", 1.13)
    fig.add_artist(plt.Line2D([g, d], [yl, yl], color="#e2e2e2", lw=0.8))

    # Carte : bâtiments exposés pour 1 000 habitants (2100)
    ax = axes(fig, pos, "carte")
    taux = pd.Series({c: t.batiments_2100[c] / pop[c] * 1000
                      for c in t.index if pop.get(c)}, dtype=float)
    bornes = [0, 10, 25, 50, 100, 1e9]
    couleurs = [BLEU[100], BLEU[250], BLEU[400], BLEU[550], BLEU[700]]
    cmap, norm = ListedColormap(couleurs), BoundaryNorm(bornes, len(couleurs))
    pos_m = ancres(enjeux[(2100, "batiments")])
    if mrc is not None and len(taux):
        m = mrc.merge(taux.rename("taux"), left_on="co_mrc", right_index=True, how="left")
        rempl = [cmap(norm(v)) if pd.notna(v) else TERRE_HORS for v in m["taux"]]
        fond(ax, bbox, terres, m, remplissage=rempl)
        masquer_mer(ax, m, terres)
        ax.scatter(pos_m.x, pos_m.y, s=9, color=TXT, edgecolor="white", lw=0.6, zorder=25)
        etiquettes(ax, pos_m, noms, taux.map(lambda v: fr(v, 0) + " ‰"), codes=t.index)
        legende_rampe(ax, couleurs, ["< 10", "10–25", "25–50", "50–100", "≥ 100"],
                      "Bâtiments exposés pour 1 000 habitants\n(‰), horizon 2100", 0.745, 0.44)
    else:   # sans limites de MRC : cercles de valeur exposée
        fond(ax, bbox, terres, None)
        v60, v100 = t["valeur_M$_2060"], t["valeur_M$_2100"]
        echelle = np.pi * 30 ** 2 / max(v100.max(), 1)
        cercles(ax, pos_m, v60, v100, echelle)
        etiquettes(ax, pos_m, noms, v100.map(lambda v: fr(v) + " M$"), codes=t.index,
                   rayons=np.sqrt(v100 * echelle / np.pi))
        legende_cercles(ax, [50, 200, 500], echelle, 0.80, 0.42,
                        "Valeur foncière exposée", unite=" M$")
    echelle_nord(ax)

    axb = axes(fig, pos, "colonnes", g=pos["_g"] + 0.035, haut=0.45, bas=1.0)
    colonnes(axb, t, "valeur_M$_2060", "valeur_M$_2100", ylabel="Valeur foncière exposée (M$)")
    source(fig, pos, approx)
    fig.savefig(out, dpi=300)
    plt.close(fig)


def figure_cercles(t, enjeux, mrc, terres, bbox, noms, approx, out, type_, titre_txt,
                   sous_titre, leg_titre, leg_valeurs, ylabel):
    import matplotlib.pyplot as plt
    fig, pos, bbox = mise_en_page([("titre", 1.0), ("carte", "carte"),
                                   ("colonnes", 2.6), ("source", 0.5)], bbox)
    titre(fig, pos, titre_txt, sous_titre)
    ax = axes(fig, pos, "carte")
    fond(ax, bbox, terres, mrc)
    masquer_mer(ax, mrc, terres)
    v60, v100 = t[f"{type_}_2060"], t[f"{type_}_2100"]
    echelle = np.pi * 30 ** 2 / max(v100.max(), 1)     # plus grand cercle : 30 pt de rayon
    pos_m = ancres(enjeux[(2100, type_)])
    cercles(ax, pos_m, v60, v100, echelle)
    rayons = np.sqrt(v100 * echelle / np.pi)
    etiquettes(ax, pos_m, noms, v100.map(lambda v: fr(v)),
               codes=[c for c in t.index if v100[c] > 0], rayons=rayons)
    echelle_nord(ax)
    legende_cercles(ax, leg_valeurs, echelle, 0.80, 0.42, leg_titre)
    axb = axes(fig, pos, "colonnes", g=pos["_g"] + 0.035, haut=0.45, bas=1.0)
    colonnes(axb, t, f"{type_}_2060", f"{type_}_2100", ylabel=ylabel)
    source(fig, pos, approx)
    fig.savefig(out, dpi=300)
    plt.close(fig)


def titre_propre(s):
    """« CLSC DE L'EST » -> « CLSC de l'Est » ; petits mots en minuscules,
    y compris dans les noms composés (Pointe-à-la-Croix)."""
    petits = {"de", "du", "des", "la", "le", "les", "et", "en", "à", "aux", "au"}
    sigles = {"clsc", "chsld", "gmf", "chu", "ch", "cisss", "ciusss"}

    def mot(m, premier):
        if m in sigles:
            return m.upper()
        for ap in ("l'", "d'"):
            if m.startswith(ap) and len(m) > 2:
                return ap + m[2:3].upper() + m[3:]
        if m in petits and not premier:
            return m
        return m[:1].upper() + m[1:]

    r = []
    for k, m in enumerate(str(s).lower().split()):
        parts = m.split("-")
        r.append("-".join(mot(p, k == 0 and j == 0 or j == 0 and p not in petits)
                          for j, p in enumerate(parts)))
    return " ".join(r)


def figure_installations(enjeux, mrc, terres, bbox, noms, approx, out):
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    i100 = enjeux[(2100, "installations")].copy()
    i60 = enjeux[(2060, "installations")]
    i100["en_2060"] = i100["INSTAL_COD"].isin(i60["INSTAL_COD"])
    i100 = i100.sort_values("depth", ascending=False).drop_duplicates("INSTAL_COD")
    i100["x"], i100["y"] = i100.geometry.x, i100.geometry.y
    i100 = i100.sort_values("x").reset_index(drop=True)
    i100["num"] = np.arange(1, len(i100) + 1)

    nlig = int(np.ceil(len(i100) / 2))
    fig, pos, bbox = mise_en_page([("titre", 1.0), ("carte", "carte"),
                                   ("liste", 0.55 + 0.42 * nlig), ("source", 0.5)], bbox)
    titre(fig, pos, "Installations de santé exposées — niveau d'eau total (avec vagues)",
          f"{len(i100)} installations exposées en 2100, dont {int(i100.en_2060.sum())} dès 2060  ·  "
          "SSP5-8.5 (p50)")
    ax = axes(fig, pos, "carte")
    fond(ax, bbox, terres, mrc)
    masquer_mer(ax, mrc, terres)
    bornes = [0, 0.5, 1.5, 99]
    couleurs = [BLEU[250], BLEU[450], BLEU[700]]
    etiq_classes = ["< 0,5 m", "0,5 – 1,5 m", "≥ 1,5 m"]
    i100["classe"] = np.digitize(i100["depth"].astype(float), bornes[1:-1])
    halo = [pe.withStroke(linewidth=2.4, foreground="white")]
    # Décalage alterné pour les installations proches
    for _, r in i100.iterrows():
        col = couleurs[r.classe]
        if r.en_2060:
            ax.scatter(r.x, r.y, s=70, marker="D", color=col, edgecolor="white",
                       lw=1.0, zorder=12)
        else:
            ax.scatter(r.x, r.y, s=62, marker="D", facecolor="white", edgecolor=col,
                       lw=1.6, zorder=12)
    # Numéros : installations voisines (< 5 km) regroupées en « 1–3 »
    groupes, vus = [], set()
    for k, r in i100.iterrows():
        if k in vus:
            continue
        g = [j for j, q in i100.iterrows()
             if j not in vus and np.hypot(q.x - r.x, q.y - r.y) < 5_000]
        vus.update(g)
        groupes.append(g)
    for g in groupes:
        nums = i100.loc[g, "num"].tolist()
        lab = str(nums[0]) if len(nums) == 1 else f"{nums[0]}–{nums[-1]}" \
            if nums == list(range(nums[0], nums[-1] + 1)) else ", ".join(map(str, nums))
        r = i100.loc[g[0]]
        ax.annotate(lab, (r.x, r.y), xytext=(0, 9), textcoords="offset points",
                    ha="center", va="bottom", fontsize=7.5, fontweight="semibold",
                    color=TXT, zorder=30, path_effects=halo)
    echelle_nord(ax)
    # Légende
    lx, ly = 0.80, 0.34
    tr = ax.transAxes
    panneau(ax, lx - 0.012, ly - 0.30, 0.15, 0.335)
    ax.text(lx, ly, "Profondeur d'eau, 2100", transform=tr, fontsize=7.5,
            fontweight="semibold", color=TXT, va="bottom", zorder=40)
    for k, (col, e) in enumerate(zip(couleurs, etiq_classes)):
        yy = ly - 0.045 - k * 0.045
        ax.scatter(lx + 0.008, yy, s=55, marker="D", color=col, edgecolor="white",
                   transform=tr, zorder=40)
        ax.text(lx + 0.022, yy, e, transform=tr, fontsize=7.2, color=TXT2,
                va="center", zorder=40)
    yy = ly - 0.045 * 4 - 0.01
    ax.scatter(lx + 0.008, yy, s=55, marker="D", color=TXT2, edgecolor="white", transform=tr, zorder=40)
    ax.text(lx + 0.022, yy, "exposée dès 2060", transform=tr, fontsize=7.2, color=TXT2, va="center", zorder=40)
    ax.scatter(lx + 0.008, yy - 0.045, s=48, marker="D", facecolor="white", edgecolor=TXT2,
               lw=1.4, transform=tr, zorder=40)
    ax.text(lx + 0.022, yy - 0.045, "exposée en 2100 seulement", transform=tr, fontsize=7.2,
            color=TXT2, va="center", zorder=40)

    # Liste numérotée en deux colonnes
    moitie = nlig
    g, d = pos["_g"], pos["_d"]
    largeur_col = (d - g) / 2 - 0.02
    for k, r in i100.iterrows():
        colx = g if k < moitie else g + (d - g) / 2 + 0.02
        y = texte_haut(fig, pos, "liste", 0.5 + 0.42 * (k if k < moitie else k - moitie))
        nom = titre_propre(r.INSTAL_NOM)
        if len(nom) > 80:
            nom = nom[:78].rstrip() + "…"
        mrc_nom = noms.get(r.co_mrc, r.get("MRC_NOM", ""))
        lieu = titre_propre(r.get("MUN_NOM", "")) if pd.notna(r.get("MUN_NOM", None)) else ""
        fig.text(colx, y, f"{r.num}", fontsize=8.5, fontweight="semibold", color=TXT, va="top")
        fig.text(colx + 0.022, y, nom, fontsize=8.5, color=TXT, va="top")
        fig.text(colx + 0.022, y - 0.17 / pos["_H"], f"{lieu}  ·  {mrc_nom}", fontsize=7,
                 color=TXT2, va="top")
        fig.text(colx + largeur_col, y, f"{fr(float(r.depth), 2)} m", fontsize=8.5,
                 color=TXT, va="top", ha="right")
        fig.text(colx + largeur_col, y - 0.17 / pos["_H"],
                 "dès 2060" if r.en_2060 else "2100", fontsize=7, color=TXT2, va="top", ha="right")
    for colx in (g, g + (d - g) / 2 + 0.02):
        fig.text(colx + largeur_col, texte_haut(fig, pos, "liste", 0.22),
                 "profondeur d'eau en 2100", fontsize=6.8, color=TXT3, ha="right", va="top")
        fig.text(colx, texte_haut(fig, pos, "liste", 0.22), "Installation", fontsize=6.8,
                 color=TXT3, va="top")
    source(fig, pos, approx)
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return i100


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donnees", default=DONNEES, help="dossier racine des données (v3)")
    ap.add_argument("--mrc", default=None, help="chemin de DR_2021_QC_LimNum_harmo.shp")
    ap.add_argument("--terres", default=None, help="terres émergées (défaut : extrait livré)")
    ap.add_argument("--out", default="cartes_mrc", help="dossier de sortie")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    style()

    print("Lecture des enjeux exposés (TWL = repos + vagues)")
    enjeux = {(h, ty): charger_enjeux(a.donnees, h, ty)
              for h in HORIZONS for ty in ("batiments", "puits", "installations")}
    bbox = emprise({k: v for k, v in enjeux.items() if k[1] == "batiments"})
    terres = charger_terres(a.donnees, bbox, a.terres)
    mrc, noms, pop = charger_mrc(a.donnees, a.mrc)
    approx = mrc is None
    # Noms manquants : ceux des données d'enjeux
    b = enjeux[(2100, "batiments")]
    for c, n in zip(b.co_mrc, b.get("mrs_nm_mrc", b.get("MRC"))):
        noms.setdefault(c, n)

    t = tableau_mrc(enjeux, noms)
    csv = os.path.join(a.out, "exposition_mrc_TWL.csv")
    t.round(1).to_csv(csv, sep=";", encoding="utf-8-sig", decimal=",")
    print(f"  tableau : {csv}")
    for h in HORIZONS:
        print(f"  Total {h} : {fr(t[f'batiments_{h}'].sum())} bâtiments, "
              f"{fr(t[f'valeur_M$_{h}'].sum(), 1)} M$, {fr(t[f'puits_{h}'].sum())} puits, "
              f"{fr(t[f'installations_{h}'].sum())} installations de santé")

    print("Figures")
    f1 = os.path.join(a.out, "01_synthese_mrc_TWL.png")
    figure_synthese(t, enjeux, mrc, terres, bbox, noms, pop, approx, f1); print("  ", f1)
    f2 = os.path.join(a.out, "02_batiments_mrc_TWL.png")
    figure_cercles(t, enjeux, mrc, terres, bbox, noms, approx, f2, "batiments",
                   "Bâtiments exposés à la submersion par MRC — niveau d'eau total (avec vagues)",
                   "Nombre de bâtiments dont la profondeur d'eau est positive, SSP5-8.5 (p50)",
                   "Bâtiments exposés", [200, 800, 1800], "Bâtiments exposés"); print("  ", f2)
    f3 = os.path.join(a.out, "03_installations_sante_TWL.png")
    figure_installations(enjeux, mrc, terres, bbox, noms, approx, f3); print("  ", f3)
    f4 = os.path.join(a.out, "04_puits_mrc_TWL.png")
    figure_cercles(t, enjeux, mrc, terres, bbox, noms, approx, f4, "puits",
                   "Puits exposés à la submersion par MRC — niveau d'eau total (avec vagues)",
                   "Nombre de puits dont la profondeur d'eau est positive, SSP5-8.5 (p50)",
                   "Puits exposés", [10, 40, 80], "Puits exposés"); print("  ", f4)


if __name__ == "__main__":
    main()
