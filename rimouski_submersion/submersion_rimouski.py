#!/usr/bin/env python3
"""
Cartographie de la submersion côtière à Rimouski — niveau d'eau total (avec vagues).

Données (dossier « Donnée Submersion Pape nouvelle version », copie sur le serveur UQAR) :
  20261029_mnt/mnt.vrt + tiles/RIM_*.tif     MNT LiDAR 1 m (EPSG:32198, CGVD28) ;
                                             seules les tuiles RIM_ sont lues.
  {2060,2100}_ssp585-slr-p50/MASK.gpkg       zones submergées, couches
                                             « … (still_water_level) »  : niveau au repos
                                             « … (total_water_level) »  : supplément dû aux
                                             vagues (disjoint du précédent).
                                             Chaque zone porte son niveau d'eau (champ level).
  {2060,2100}_ssp585-slr-p50/infra-*.gpkg    bâtiments, puits, installations de santé exposés.

Méthode (identique à l'analyse d'exposition) :
  hauteur d'eau = niveau d'eau de la zone (level) − altitude du sol (MNT), approche statique.
  « Avec vagues » (total water level) = réunion des couches still_water_level et
  total_water_level ; « au repos » = still_water_level seule.

Sorties (dossier sorties_rimouski) :
  carte_<scenario>_<horizon>.png        carte détaillée de Rimouski (style carte d'aléa)
  carte_<scenario>_<horizon>_zoom.png   zoom automatique sur le secteur le plus touché
  comparaison_scenarios.png             panneaux empilés : repos / vagues × 2060 / 2100
  hauteur_eau_<scenario>_<horizon>.tif  hauteur d'eau (m), GeoTIFF
  bilan_rimouski.csv                    superficies par classe et enjeux exposés

Lancement : vérifiez DONNEES dans la section CONFIGURATION, puis
  python submersion_rimouski.py
Options utiles :
  --horizons 2100            un seul horizon
  --scenarios vagues         seulement le niveau d'eau total (avec vagues)
  --zoom XMIN YMIN XMAX YMAX emprise du zoom en EPSG:32198
  --fond relief              fond de carte = relief ombré (sans Internet)
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.merge import merge
from rasterio.transform import array_bounds, rowcol

import warnings

import matplotlib

warnings.filterwarnings("ignore")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, LightSource  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402


# =========================================================================== #
#  CONFIGURATION
# =========================================================================== #
# Dossier qui contient toutes les données (copie du Drive sur le serveur UQAR).
# mnt.vrt, MASK.gpkg et infra-*.gpkg y sont cherchés automatiquement.
DONNEES = r"\\sabre.uqar.ca\ldgizc-etu\Pape Latyr Faye\Thése Pape\Article 2\v3"

HORIZONS_DEFAUT = [2060, 2100]
SCENARIOS_DEFAUT = ["vagues", "repos"]   # vagues = total water level ; repos = still
RESOLUTION_DEFAUT = 2.0                  # m (1 = pleine résolution, beaucoup de mémoire)
SORTIES_DEFAUT = "sorties_rimouski"
FOND_DEFAUT = "ombrage"   # ombrage (hills.vrt) | satellite | esri | osm | relief
Z_ESTRAN_DEFAUT = 0.0     # m CGVD28 : sous cette altitude = fleuve / estran (affiché en eau)
# =========================================================================== #

SCENARIO_SSP = "ssp585-slr-p50"
NOMS_SCEN = {"vagues": "Niveau d'eau total (avec vagues)",
             "repos": "Niveau d'eau au repos"}
CLASSES_EXCLUES = ["Disparu", "Erroné", "Indéterminé"]

# classes de hauteur d'eau (comme la carte d'aléa de référence)
BORNES = [0.0, 0.2, 0.5, 1.0, 1.5, 99.0]
ETIQ = ["< 20 cm", "20 cm – 50 cm", "50 cm – 1 m", "1 m – 1,5 m", "> 1,5 m"]
COUL = ["#d9d9d9", "#7fe9ef", "#74aef0", "#6060e6", "#5b72b5"]
CMAP = ListedColormap(COUL)
NORM = BoundaryNorm(BORNES, CMAP.N)


# --------------------------------------------------------------------------- #
# Recherche des fichiers
# --------------------------------------------------------------------------- #
def chercher(nom, racine, preference="", profondeur_max=5):
    """Cherche `nom` sous `racine` ; préfère un chemin contenant `preference`."""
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


def dossier_horizon(racine, horizon):
    """Dossier « <horizon>_ssp585-slr-p50 » contenant MASK.gpkg."""
    m = chercher("MASK.gpkg", racine, f"{horizon}_{SCENARIO_SSP}")
    if m and f"{horizon}_" in os.path.basename(os.path.dirname(m)):
        return os.path.dirname(m)
    return None


# --------------------------------------------------------------------------- #
# MNT (tuiles RIM_ seulement)
# --------------------------------------------------------------------------- #
def tuiles_rimouski(vrt_path, prefixe="RIM_"):
    racine = os.path.dirname(os.path.abspath(vrt_path))
    chemins = []
    for el in ET.parse(vrt_path).iter("SourceFilename"):
        nom = el.text.strip()
        if not os.path.basename(nom).startswith(prefixe):
            continue
        if el.get("relativeToVRT") == "1":
            nom = os.path.join(racine, nom)
        if nom not in chemins:
            chemins.append(nom)
    return chemins


def emprise_tuiles(tuiles):
    manquantes = [t for t in tuiles if not os.path.exists(t)]
    if manquantes:
        sys.exit("Tuiles introuvables :\n  " + "\n  ".join(manquantes))
    b = []
    for t in tuiles:
        with rasterio.open(t) as src:
            b.append(src.bounds)
            crs = src.crs
    return (min(v.left for v in b), min(v.bottom for v in b),
            max(v.right for v in b), max(v.top for v in b)), crs


def emprise_zones(masques, bornes_rim, marge=500.0):
    """Emprise des zones submergées de MASK.gpkg dans l'emprise de Rimouski (+ marge)."""
    import pyogrio
    xs0, ys0, xs1, ys1 = [], [], [], []
    for m in masques:
        for lay in lister_couches(m):
            try:
                _, bb = pyogrio.read_bounds(m, layer=lay, bbox=tuple(bornes_rim))
            except Exception:
                continue
            if bb.size:
                xs0.append(bb[0].min()); ys0.append(bb[1].min())
                xs1.append(bb[2].max()); ys1.append(bb[3].max())
    if not xs0:
        return None
    return (max(min(xs0) - marge, bornes_rim[0]), max(min(ys0) - marge, bornes_rim[1]),
            min(max(xs1) + marge, bornes_rim[2]), min(max(ys1) + marge, bornes_rim[3]))


def lire_mnt(tuiles, res, emprise=None):
    srcs = [rasterio.open(t) for t in tuiles]
    try:
        crs = srcs[0].crs
        z, transform = merge(srcs, bounds=emprise, res=res, nodata=np.nan, dtype="float32",
                             resampling=Resampling.average if res > 1 else Resampling.bilinear)
    finally:
        for s in srcs:
            s.close()
    z = z[0].astype("float32")
    z[(z < -100) | (z > 10000)] = np.nan
    return z, transform, crs


# --------------------------------------------------------------------------- #
# Zones de submersion (MASK.gpkg) et niveaux d'eau
# --------------------------------------------------------------------------- #
def lister_couches(chemin):
    import pyogrio
    return [l for l, _ in pyogrio.list_layers(chemin)]


def couche(couches, mot):
    for c in couches:
        if mot in c.lower():
            return c
    return None


def lire_bbox(chemin, layer, bornes, crs):
    import geopandas as gpd
    from shapely.geometry import box
    g = gpd.read_file(chemin, layer=layer, bbox=gpd.GeoSeries([box(*bornes)], crs=crs))
    if g.crs is not None and crs is not None and g.crs != crs:
        g = g.to_crs(crs)
    return g


def niveaux_par_zone(dossier):
    """Niveau d'eau de chaque zone, repris des enjeux (secours si MASK n'a pas « level »).
    Clé : (« still » ou « total », zone)."""
    import pyogrio
    table = {}
    for f in ("infra-puits.gpkg", "infra-batiments.gpkg", "infra-installations.gpkg"):
        p = os.path.join(dossier, f)
        if not os.path.exists(p):
            continue
        for l in lister_couches(p):
            genre = "still" if "still" in l.lower() else "total"
            d = pyogrio.read_dataframe(p, layer=l, columns=["zone", "level"], read_geometry=False)
            for z, v in d.dropna().groupby("zone")["level"].median().items():
                table[(genre, z)] = float(v)
    return table


def points_niveau(dossier, genre, bornes, crs, marge=30000.0):
    """Points des enjeux (x, y, level) de la couche « still » ou « total » autour de Rimouski.
    Sert à donner un niveau d'eau aux zones de MASK.gpkg qui n'en portent pas."""
    import pyogrio
    xs, ys, lv = [], [], []
    for etendue in ((bornes[0] - marge, bornes[1] - marge, bornes[2] + marge, bornes[3] + marge),
                    None):
        for f in ("infra-batiments.gpkg", "infra-puits.gpkg", "infra-installations.gpkg"):
            p = os.path.join(dossier, f)
            if not os.path.exists(p):
                continue
            for l in lister_couches(p):
                if genre not in l.lower():
                    continue
                d = pyogrio.read_dataframe(p, layer=l, columns=["level"], bbox=etendue)
                if d.crs is not None and crs is not None and d.crs != crs:
                    d = d.to_crs(crs)
                d = d[d["level"].notna() & ~d.geometry.is_empty]
                pt = d.geometry.representative_point()
                xs.append(pt.x.values); ys.append(pt.y.values); lv.append(d["level"].values)
        if xs and sum(len(v) for v in xs):
            break
        xs, ys, lv = [], [], []
    if not xs:
        return None
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(lv).astype("float64")


def niveau_plus_proche(masque, transform, pts, k=3):
    """Niveau d'eau de chaque cellule du masque = médiane des k enjeux les plus proches."""
    from scipy.spatial import cKDTree
    x, y, lv = pts
    k = min(k, len(lv))
    arbre = cKDTree(np.column_stack([x, y]))
    r, c = np.nonzero(masque)
    out = np.full(masque.shape, np.nan, "float32")
    dmax = 0.0
    for i in range(0, r.size, 2_000_000):          # par blocs (mémoire)
        rr, cc = r[i:i + 2_000_000], c[i:i + 2_000_000]
        cx = transform.c + (cc + 0.5) * transform.a
        cy = transform.f + (rr + 0.5) * transform.e
        d, j = arbre.query(np.column_stack([cx, cy]), k=k)
        v = lv[j] if k == 1 else np.median(lv[j], axis=1)
        out[rr, cc] = v
        dmax = max(dmax, float(np.max(d)))
    return out, dmax


def champ_niveau(g):
    for c in ("level", "niveau", "wl", "twl", "swl", "water_level"):
        for col in g.columns:
            if col.lower() == c and g[col].dtype.kind in "fi":
                return col
    return None


def raster_niveaux(mask_path, dossier, forme, transform, crs, scenario):
    """Raster du niveau d'eau (m) dans les zones submergées du scénario ; NaN ailleurs.
    Retourne (niveau, zone_repos_bool, description)."""
    bornes = array_bounds(forme[0], forme[1], transform)
    couches = lister_couches(mask_path)
    c_repos = couche(couches, "still")
    c_vagues = couche(couches, "total")
    if c_repos is None and c_vagues is None:      # couche unique
        c_vagues = couches[0]
    a_lire = [c_repos] + ([c_vagues] if scenario == "vagues" else [])
    a_lire = [c for c in a_lire if c]
    niveau = np.full(forme, np.nan, "float32")
    repos = np.zeros(forme, bool)
    table = None
    infos = []
    for lay in a_lire:
        g = lire_bbox(mask_path, lay, bornes, crs)
        if g.empty:
            infos.append(f"{lay} : aucune zone à Rimouski")
            continue
        col = champ_niveau(g)
        genre = "still" if lay == c_repos else "total"
        if col is None and "zone" not in g.columns:
            # MASK sans attribut : niveau repris des enjeux les plus proches (même couche)
            pts = points_niveau(dossier, genre, bornes, crs)
            if pts is None:
                sys.exit(f"Couche « {lay} » de MASK.gpkg sans niveau d'eau, et aucun enjeu "
                         f"« {genre} » avec un champ level dans {dossier}.")
            m = rasterize(((geom, 1) for geom in g.geometry), out_shape=forme,
                          transform=transform, fill=0, dtype="uint8").astype(bool)
            r, dmax = niveau_plus_proche(m, transform, pts)
            ok = m & ~np.isnan(r)
            niveau[ok] = r[ok]
            if lay == c_repos:
                repos |= ok
            infos.append(f"{lay} : {len(g)} polygone(s) ; niveau repris de {len(pts[2])} "
                         f"enjeux proches ({np.nanmin(r):.2f}–{np.nanmax(r):.2f} m, "
                         f"distance max {dmax / 1000:.1f} km)")
            continue
        if col is None:
            if table is None:
                table = niveaux_par_zone(dossier)
            g = g.assign(level=[table.get((genre, zn)) for zn in g["zone"]])
            g["level"] = g["level"].astype(float)
            manquant = g["level"].isna().sum()
            if manquant:
                print(f"  ! {manquant} zone(s) sans niveau connu dans « {lay} » : ignorées")
            g = g.dropna(subset=["level"])
            col = "level"
        r = rasterize(((geom, float(v)) for geom, v in zip(g.geometry, g[col])),
                      out_shape=forme, transform=transform, fill=np.nan, dtype="float32")
        ok = ~np.isnan(r)
        niveau[ok] = r[ok]
        if lay == c_repos:
            repos |= ok
        infos.append(f"{lay} : {len(g)} zone(s), niveau {g[col].min():.2f}–{g[col].max():.2f} m")
    return niveau, repos, infos


# --------------------------------------------------------------------------- #
# Enjeux exposés (infra-*.gpkg)
# --------------------------------------------------------------------------- #
def enjeux(dossier, type_, scenario, bornes, crs):
    p = os.path.join(dossier, f"infra-{type_}.gpkg")
    if not os.path.exists(p):
        return None
    morceaux = []
    for lay in lister_couches(p):
        if "still" in lay.lower() or (scenario == "vagues" and "total" in lay.lower()):
            g = lire_bbox(p, lay, bornes, crs)
            if len(g):
                morceaux.append(g)
    if not morceaux:
        return None
    import pandas as pd
    g = pd.concat(morceaux, ignore_index=True)
    g = g.drop_duplicates([c for c in g.columns if c != "geometry"])
    if "depth" in g.columns:
        g = g[g["depth"] > 0]
    if type_ == "batiments" and "clas_bat24" in g.columns:
        g = g[~g["clas_bat24"].isin(CLASSES_EXCLUES)]
    return g


# --------------------------------------------------------------------------- #
# Dessin
# --------------------------------------------------------------------------- #
def ombrage(z, res):
    zf = np.where(np.isfinite(z), z, np.nanmin(z) if np.isfinite(z).any() else 0)
    hs = LightSource(azdeg=315, altdeg=45).hillshade(zf, vert_exag=6, dx=res, dy=res)
    lo, hi = np.nanpercentile(z, [2, 98]) if np.isfinite(z).any() else (0, 1)
    alt = np.clip((zf - lo) / max(hi - lo, 1e-6), 0, 1)
    return np.ma.masked_where(~np.isfinite(z), 0.55 * hs + 0.45 * (0.35 + 0.65 * alt))


def fenetre(transform, forme, emprise):
    """Indices (lignes, colonnes) et extent matplotlib d'une emprise (xmin, ymin, xmax, ymax)."""
    xmin, ymin, xmax, ymax = emprise
    r0, c0 = rowcol(transform, xmin, ymax)
    r1, c1 = rowcol(transform, xmax, ymin)
    r0, c0 = max(r0, 0), max(c0, 0)
    r1, c1 = min(r1 + 1, forme[0]), min(c1 + 1, forme[1])
    rs, cs = slice(r0, r1), slice(c0, c1)
    x0, y1 = transform * (c0, r0)
    x1, y0 = transform * (c1, r1)
    return rs, cs, (x0, x1, y0, y1)


def emprise_inondee(prof, transform, marge_rel=0.06, carre=False):
    r, c = np.where(np.isfinite(prof))
    if r.size == 0:
        b = array_bounds(prof.shape[0], prof.shape[1], transform)
        return b
    x0, y1 = transform * (c.min(), r.min())
    x1, y0 = transform * (c.max() + 1, r.max() + 1)
    m = marge_rel * max(x1 - x0, y1 - y0) + 100
    return (x0 - m, y0 - m, x1 + m, y1 + m)


POIDS_ZOOM = {"batiments": 1.0, "puits": 25.0, "installations": 25.0}


def emprise_zoom(prof, transform, res, enjeux_d=None, poids_types=None,
                 largeur=2500.0, hauteur=1900.0):
    """Fenêtre de taille fixe qui contient le plus d'enjeux exposés (pondérés par type :
    un puits ou une installation de santé compte autant que 25 bâtiments)."""
    poids_types = poids_types or POIDS_ZOOM
    poids = np.isfinite(prof).astype("float64") * 0.01
    for t, g in (enjeux_d or {}).items():
        if g is None or not len(g) or not poids_types.get(t):
            continue
        pts = g.geometry.representative_point()
        r, c = rowcol(transform, pts.x.values, pts.y.values)
        r, c = np.asarray(r), np.asarray(c)
        ok = (r >= 0) & (r < prof.shape[0]) & (c >= 0) & (c < prof.shape[1])
        np.add.at(poids, (r[ok], c[ok]), poids_types[t])
    pas = max(1, int(50 / res))                     # agrégation à ~50 m
    h, w = poids.shape[0] // pas, poids.shape[1] // pas
    if h < 2 or w < 2:
        return None
    agr = poids[:h * pas, :w * pas].reshape(h, pas, w, pas).sum(axis=(1, 3))
    kh, kw = max(1, int(hauteur / (res * pas))), max(1, int(largeur / (res * pas)))
    if kh >= h or kw >= w:
        return None
    ii = np.pad(agr.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    s = ii[kh:, kw:] - ii[:-kh, kw:] - ii[kh:, :-kw] + ii[:-kh, :-kw]
    i, j = np.unravel_index(np.argmax(s), s.shape)
    x0, y1 = transform * (j * pas, i * pas)
    return (x0, y1 - hauteur, x0 + largeur, y1)


def _gris(ax):
    """Passe en niveaux de gris clairs la dernière image ajoutée (tuiles OSM en couleur)."""
    im = ax.get_images()[-1]
    a = np.asarray(im.get_array())
    if a.ndim == 3 and a.shape[2] >= 3:
        a = a.astype("float32")
        if a.max() > 1.5:
            a = a / 255.0
        g = 0.299 * a[..., 0] + 0.587 * a[..., 1] + 0.114 * a[..., 2]
        g = 1.0 - (1.0 - g) * 0.55                 # éclaircir
        im.set_data(np.dstack([g, g, g]))


def tuiles(ax, crs, mode, zoom="auto"):
    """Fond de carte en tuiles. mode : satellite (image réelle), esri (gris clair) ou osm
    (mis en gris), tous sans clé.
    Retourne le mode réellement utilisé, ou None si aucune tuile n'a pu être chargée."""
    import contextily as cx
    essais = {"satellite": ["satellite", "esri", "osm"], "esri": ["esri", "osm"],
              "osm": ["osm", "esri"]}[mode]
    erreur = None
    for m in essais:
        try:
            if m == "satellite":
                cx.add_basemap(ax, crs=crs.to_string(), source=cx.providers.Esri.WorldImagery,
                               attribution="Imagerie : Esri, Maxar, Earthstar Geographics",
                               attribution_size=5, zoom=zoom, zorder=0)
            elif m == "esri":
                cx.add_basemap(ax, crs=crs.to_string(), source=cx.providers.Esri.WorldGrayCanvas,
                               attribution="Fond : Esri, HERE, Garmin, © OpenStreetMap",
                               attribution_size=5, zoom=zoom, zorder=0)
            else:
                cx.add_basemap(ax, crs=crs.to_string(), source=cx.providers.OpenStreetMap.Mapnik,
                               attribution="© contributeurs OpenStreetMap",
                               attribution_size=5, zoom=zoom, zorder=0)
                _gris(ax)
            return m
        except Exception as e:
            erreur = e
    raise erreur


def emprise_puits(puits, prof, transform, res, marge=400.0, cote_min=1500.0,
                  cote_max=10000.0):
    """Cadre qui contient tous les puits exposés (ou leur groupe le plus dense)."""
    if puits is None or not len(puits):
        return None
    pts = puits.geometry.representative_point()
    x0, x1, y0, y1 = pts.x.min(), pts.x.max(), pts.y.min(), pts.y.max()
    if max(x1 - x0, y1 - y0) + 2 * marge > cote_max:
        return emprise_zoom(prof, transform, res, {"puits": puits}, {"puits": 1.0},
                            largeur=4000.0, hauteur=3000.0)
    cx_, cy_ = (x0 + x1) / 2, (y0 + y1) / 2
    w = max(x1 - x0 + 2 * marge, cote_min)
    h = max(y1 - y0 + 2 * marge, cote_min * 0.76, w * 0.6)
    w = max(w, h / 0.9)
    return (cx_ - w / 2, cy_ - h / 2, cx_ + w / 2, cy_ + h / 2)


def dans(g, emp):
    if g is None or not len(g) or emp is None:
        return 0
    pts = g.geometry.representative_point()
    return int(((pts.x >= emp[0]) & (pts.x <= emp[2]) & (pts.y >= emp[1]) & (pts.y <= emp[3])).sum())


TUILES_OMBRAGE = []     # tuiles hills/RIM_*.tif (renseigné dans main)


def lire_ombrage(extent, max_px=3000):
    """Ombrage précalculé (hills.vrt, tuiles RIM_) sur l'emprise de la carte, à la
    résolution d'affichage. NoData (0) = eau."""
    x0, x1, y0, y1 = extent
    res = max((x1 - x0) / max_px, (y1 - y0) / max_px, 1.0)
    srcs = [rasterio.open(t) for t in TUILES_OMBRAGE]
    try:
        a, _ = merge(srcs, bounds=(x0, y0, x1, y1), res=res, nodata=0,
                     resampling=Resampling.average if res > 1.5 else Resampling.bilinear)
    finally:
        for s_ in srcs:
            s_.close()
    return np.ma.masked_equal(a[0], 0)


def fond_de_carte(ax, crs, mode, z_crop, extent, res):
    if mode == "ombrage":
        if TUILES_OMBRAGE:
            try:
                ax.imshow(lire_ombrage(extent), cmap="gray", vmin=30, vmax=255, extent=extent,
                          interpolation="bilinear", zorder=0)
                return "ombrage"
            except Exception as e:
                print(f"  (hills.vrt illisible : {type(e).__name__} — ombrage recalculé)")
        else:
            print("  (hills.vrt introuvable — ombrage recalculé à partir du MNT)")
    if mode in ("satellite", "esri", "osm"):
        try:
            return tuiles(ax, crs, mode)
        except Exception as e:  # pas d'Internet ou contextily absent
            print(f"  (fond de carte en ligne indisponible : {type(e).__name__} — relief ombré ;"
                  " installez contextily : pip install contextily)")
    ax.imshow(ombrage(z_crop, res), cmap="gray", vmin=-0.15, vmax=1.05, extent=extent,
              interpolation="bilinear", zorder=0)
    return "relief"


def fleche_nord(ax, x=0.955, y=0.06):
    ax.annotate("", xy=(x, y + 0.075), xytext=(x, y), xycoords="axes fraction",
                arrowprops=dict(facecolor="#333", edgecolor="#333", width=7, headwidth=16,
                                headlength=12), zorder=20)
    ax.text(x, y + 0.085, "N", transform=ax.transAxes, ha="center", va="bottom",
            fontsize=11, fontweight="bold", zorder=20)


def barre_echelle(ax, extent):
    larg = extent[1] - extent[0]
    cible = larg / 6
    longueur = min((v for v in [50, 100, 250, 500, 1000, 2000, 2500, 5000, 10000]
                    if v >= cible * 0.6), default=10000)
    x1 = extent[0] + 0.90 * larg
    x0 = x1 - longueur
    y0 = extent[2] + 0.035 * (extent[3] - extent[2])
    h = 0.012 * (extent[3] - extent[2])
    ax.add_patch(Rectangle((x0, y0), longueur, h, fc="#d98c95", ec="#7a3b44", lw=0.8,
                           zorder=20))
    txt = f"{longueur / 1000:g} km" if longueur >= 1000 else f"{longueur:g} m"
    ax.text(x0 + longueur / 2, y0 + 1.6 * h, txt, ha="center", va="bottom", fontsize=9,
            zorder=20)


def _essaie_tuiles(ax, crs, fond):
    try:
        tuiles(ax, crs, fond, zoom=7)
        for t in ax.texts:            # pas d'attribution dans l'encart (déjà sur la carte)
            t.set_visible(False)
        return True
    except Exception:
        return False


def encart(fig, ax, terre, emprise_carte, emprise_rim, crs, fond="relief"):
    ins = ax.inset_axes([0.775, 0.735, 0.215, 0.255])
    ins.set_facecolor("white")
    cx_, cy_ = (emprise_rim[0] + emprise_rim[2]) / 2, (emprise_rim[1] + emprise_rim[3]) / 2
    demi = 140000
    ins.set_xlim(cx_ - demi, cx_ + demi)
    ins.set_ylim(cy_ - demi * 0.85, cy_ + demi * 0.85)
    if terre is not None and len(terre):
        terre.plot(ax=ins, facecolor="#f2f2f2", edgecolor="black", lw=0.6)
        ins.set_facecolor("#ffffff")
        ins.set_xlim(cx_ - demi, cx_ + demi)
        ins.set_ylim(cy_ - demi * 0.85, cy_ + demi * 0.85)
    elif _essaie_tuiles(ins, crs, fond if fond in ("satellite", "esri", "osm") else "esri"):
        pass
    else:
        ins.add_patch(Rectangle(emprise_rim[:2], emprise_rim[2] - emprise_rim[0],
                                emprise_rim[3] - emprise_rim[1], fc="#e5e5e5", ec="k", lw=0.5))
    x0, y0, x1, y1 = emprise_carte
    w = max(x1 - x0, 6000)
    h = max(y1 - y0, 6000)
    ins.add_patch(Rectangle(((x0 + x1 - w) / 2, (y0 + y1 - h) / 2), w, h, fc="none",
                            ec="#e8434f", lw=1.4, zorder=5))
    ins.set_xticks([])
    ins.set_yticks([])
    ins.set_xlabel("")
    ins.set_ylabel("")
    for s in ins.spines.values():
        s.set_edgecolor("#555")
    ins.set_aspect("equal", adjustable="box")


COUL_FLEUVE = "#c9dcea"


MAX_PIXELS_AFFICHAGE = 2500   # au-delà, l'image est sous-échantillonnée pour le dessin


def pas_affichage(forme):
    return max(1, int(np.ceil(max(forme) / MAX_PIXELS_AFFICHAGE)))


def carte(prof, repos, z, transform, crs, res, emprise, titre, sous_titre, enjeux_d,
          fond, terre, emprise_rim, chemin, scenario, z_estran=0.0):
    rs, cs, extent = fenetre(transform, prof.shape, emprise)
    k = pas_affichage((rs.stop - rs.start, cs.stop - cs.start))
    rs, cs = slice(rs.start, rs.stop, k), slice(cs.start, cs.stop, k)
    res = res * k
    p = prof[rs, cs]
    fig, ax = plt.subplots(figsize=(11, 11 * (extent[3] - extent[2]) / (extent[1] - extent[0])
                                    + 0.9))
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect("equal")
    type_fond = fond_de_carte(ax, crs, fond, z[rs, cs], extent, res)
    zc = z[rs, cs]
    eau = (~np.isfinite(zc) if type_fond in ("relief", "ombrage")
           else np.zeros(zc.shape, bool)) | (zc < z_estran)
    satellite = type_fond == "satellite"
    if satellite:
        eau[:] = False          # l'image montre déjà l'eau
    if eau.any():
        ax.imshow(np.ma.masked_where(~eau, eau.astype("uint8")),
                  cmap=ListedColormap([COUL_FLEUVE]), extent=extent,
                  interpolation="nearest", zorder=1)
    ax.imshow(np.ma.masked_invalid(p), cmap=CMAP, norm=NORM, extent=extent,
              interpolation="nearest", alpha=0.85, zorder=2)
    elems_sup = []
    if scenario == "vagues" and repos is not None and repos[rs, cs].any():
        rp = (repos[rs, cs] & np.isfinite(p)).astype("uint8")
        ax.contourf(rp, levels=[0.5, 1.5], colors="none", hatches=["\\\\\\\\"],
                    extent=extent, origin="upper", zorder=3)
        ax.contour(rp, levels=[0.5], colors="#222", linewidths=0.5, extent=extent,
                   origin="upper", zorder=3)
        elems_sup.append(Patch(fc="none", ec="#222", hatch="\\\\\\\\",
                               label="Zone submergée au repos"))
    # enjeux exposés
    sym = {"batiments": dict(marker="s", s=7, facecolor="none", edgecolor="#333",
                             linewidths=0.5, label="Bâtiment exposé"),
           "puits": dict(marker="v", s=75, facecolor="#0b3d91", edgecolor="white",
                         linewidths=1.0, label="Puits exposé"),
           "installations": dict(marker="P", s=110, facecolor="#e2231a", edgecolor="white",
                                 linewidths=0.8, label="Installation de santé exposée")}
    if satellite:      # symboles lisibles sur une photo
        sym["batiments"].update(edgecolor="white", linewidths=0.9, s=9)
    xmin, xmax, ymin, ymax = extent
    for t, g in enjeux_d.items():
        if g is None or not len(g):
            continue
        pts = g.geometry.representative_point()
        sel = (pts.x >= xmin) & (pts.x <= xmax) & (pts.y >= ymin) & (pts.y <= ymax)
        kw = dict(sym[t])
        lab = kw.pop("label")
        if sel.any():
            ax.scatter(pts.x[sel], pts.y[sel], zorder=7 if t != "batiments" else 6, **kw)
        n_ici, n_tot = int(sel.sum()), len(g)
        compte = f"{n_tot}" if n_ici == n_tot else f"{n_ici} ici / {n_tot} à Rimouski"
        elems_sup.append(Line2D([], [], ls="", marker=kw["marker"],
                                mfc=kw["facecolor"], mec=kw["edgecolor"] if t != "batiments" else "#333",
                                ms=8 if t != "batiments" else 5, label=f"{lab} ({compte})"))
    # légende
    elems = [Patch(fc=c, ec="#888", lw=0.4, label=l) for c, l in zip(COUL, ETIQ)]
    if not satellite:
        elems.append(Patch(fc=COUL_FLEUVE, ec="#888", lw=0.4, label="Fleuve / estran"))
    allongee = (extent[3] - extent[2]) / (extent[1] - extent[0]) < 0.6
    if elems_sup and not allongee:
        elems += [Patch(visible=False, label=" ")] + elems_sup
    elif elems_sup:
        elems += elems_sup
    opts = dict(title="Hauteur d'eau", fontsize=9, title_fontsize=10, frameon=True,
                framealpha=0.95, edgecolor="#333", fancybox=False, borderpad=0.8,
                handlelength=2.2)
    if allongee:     # carte très large : légende sous la carte
        leg = ax.legend(handles=elems, loc="upper center", bbox_to_anchor=(0.5, -0.02),
                        ncol=4, **opts)
    else:
        leg = ax.legend(handles=elems, loc="lower left", **opts)
    leg._legend_box.align = "left"
    leg.set_zorder(25)
    encart(fig, ax, terre, emprise, emprise_rim, crs, fond)
    fleche_nord(ax)
    barre_echelle(ax, extent)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_edgecolor("#333")
    ax.set_title(titre, fontsize=13, loc="left", pad=18)
    ax.text(0, 1.008, sous_titre, transform=ax.transAxes, fontsize=9, color="#444",
            va="bottom")
    fig.savefig(chemin, dpi=200, bbox_inches="tight")
    plt.close(fig)


def comparaison(resultats, z, transform, res, emprise, chemin):
    rs, cs, extent = fenetre(transform, z.shape, emprise)
    k = pas_affichage((rs.stop - rs.start, cs.stop - cs.start))
    rs, cs = slice(rs.start, rs.stop, k), slice(cs.start, cs.stop, k)
    res = res * k
    hs = ombrage(z[rs, cs], res)
    n = len(resultats)
    ratio = (extent[3] - extent[2]) / (extent[1] - extent[0])
    fig = plt.figure(figsize=(12.5, 11.0 * ratio * n + 1.3))
    gs = fig.add_gridspec(n + 1, 1, height_ratios=[0.09 / max(ratio, 0.05)] + [1] * n,
                          hspace=0.1, left=0.17, right=0.98, top=0.96, bottom=0.02)
    lax = fig.add_subplot(gs[0])
    lax.axis("off")
    lax.legend(handles=[Patch(fc=c, ec="#888", lw=0.4, label=l) for c, l in zip(COUL, ETIQ)],
               title="Hauteur d'eau", ncol=5, loc="center", frameon=False, fontsize=9)
    for i, ((scen, hor), (prof, aire)) in enumerate(resultats.items()):
        ax = fig.add_subplot(gs[i + 1])
        ax.imshow(hs, cmap="gray", vmin=-0.15, vmax=1.05, extent=extent,
                  interpolation="bilinear")
        ax.imshow(np.ma.masked_invalid(prof[rs, cs]), cmap=CMAP, norm=NORM, extent=extent,
                  interpolation="nearest", alpha=0.9)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(-0.015, 0.5, f"{hor}\n{'Avec vagues' if scen == 'vagues' else 'Au repos'}",
                transform=ax.transAxes, ha="right", va="center", fontsize=12)
        ax.text(0.99, 0.04, f"{aire:.2f} km²", transform=ax.transAxes, ha="right",
                fontsize=9, bbox=dict(fc="white", ec="none", alpha=0.8, pad=2))
        if i == n - 1:
            barre_echelle(ax, extent)
    fig.suptitle("Rimouski — submersion côtière, SSP5-8.5 (élévation médiane du niveau marin)",
                 fontsize=12, y=0.995)
    fig.savefig(chemin, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--donnees", default=DONNEES, help="dossier des données")
    p.add_argument("--vrt", help="chemin de mnt.vrt (sinon cherché dans --donnees)")
    p.add_argument("--horizons", type=int, nargs="+", default=HORIZONS_DEFAUT)
    p.add_argument("--scenarios", nargs="+", choices=["vagues", "repos"],
                   default=SCENARIOS_DEFAUT)
    p.add_argument("--res", type=float, default=RESOLUTION_DEFAUT)
    p.add_argument("--prefixe", default="RIM_")
    p.add_argument("--fond", choices=["ombrage", "satellite", "esri", "osm", "relief"],
                   default=FOND_DEFAUT,
                   help="fond de carte : ombrage (hills.vrt, LiDAR, hors ligne), satellite "
                        "(image réelle, Internet), esri (gris clair), osm (OpenStreetMap en "
                        "gris) ou relief (ombrage recalculé)")
    p.add_argument("--zoom", type=float, nargs=4, metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
                   help="emprise du zoom (EPSG:32198) ; défaut : secteur le plus touché")
    p.add_argument("--z-estran", type=float, default=Z_ESTRAN_DEFAUT,
                   help="altitude (m CGVD28) sous laquelle le terrain est le fleuve ou "
                        "l'estran, affiché comme eau et non comme terre submergée")
    p.add_argument("--out", default=SORTIES_DEFAUT)
    a = p.parse_args()

    vrt = a.vrt or os.path.join(a.donnees, "20261029_mnt", "mnt.vrt")
    if not os.path.exists(vrt):
        vrt = chercher("mnt.vrt", a.donnees, "mnt")
    if not vrt:
        sys.exit(f"mnt.vrt introuvable dans {a.donnees}\n-> Vérifiez DONNEES dans la "
                 "section CONFIGURATION en haut du fichier (réseau UQAR / VPN connecté ?).")
    print(f"MNT : {vrt}")
    hills = os.path.join(os.path.dirname(vrt), "hills.vrt")
    if a.fond == "ombrage" and os.path.exists(hills):
        TUILES_OMBRAGE[:] = [t for t in tuiles_rimouski(hills, a.prefixe) if os.path.exists(t)]
        print(f"Ombrage : {hills} ({len(TUILES_OMBRAGE)} tuiles {a.prefixe}*)")
    tuiles = tuiles_rimouski(vrt, a.prefixe)
    if not tuiles:
        sys.exit(f"Aucune tuile « {a.prefixe}* » dans {vrt}")
    print(f"Tuiles Rimouski ({len(tuiles)}) :", *[os.path.basename(t) for t in tuiles])
    bornes_rim, _ = emprise_tuiles(tuiles)
    dossiers = {}
    for hor in sorted(a.horizons):
        d = dossier_horizon(a.donnees, hor)
        if d is None:
            print(f"! Dossier {hor}_{SCENARIO_SSP} (avec MASK.gpkg) introuvable : horizon ignoré")
        else:
            dossiers[hor] = d
    if not dossiers:
        sys.exit("Aucun MASK.gpkg trouvé pour les horizons demandés.")
    emp = emprise_zones([os.path.join(d, "MASK.gpkg") for d in dossiers.values()], bornes_rim)
    if emp is None:
        print("  ! aucune zone submergée trouvée dans l'emprise Rimouski : MNT lu en entier")
    else:
        print(f"  bande côtière utile : {(emp[2] - emp[0]) / 1000:.1f} x "
              f"{(emp[3] - emp[1]) / 1000:.1f} km")
    print(f"Lecture du MNT à {a.res:g} m ...")
    z, transform, crs = lire_mnt(tuiles, a.res, emp)
    forme = z.shape
    bornes = array_bounds(forme[0], forme[1], transform)
    print(f"  grille {forme[1]} x {forme[0]}, z de {np.nanmin(z):.2f} à {np.nanmax(z):.2f} m")

    terre = None
    ne = chercher("ne_10m_land.geojson", a.donnees)
    if ne:
        try:
            import geopandas as gpd
            from shapely.geometry import box
            terre = gpd.read_file(ne, bbox=(-75, 45, -58, 52)).to_crs(crs)
            terre = terre.clip(box(bornes[0] - 300000, bornes[1] - 300000,
                                   bornes[2] + 300000, bornes[3] + 300000))
        except Exception as e:
            print(f"  (encart sans trait de côte : {e})")

    os.makedirs(a.out, exist_ok=True)
    lignes, resultats = [], {}
    for hor, dossier in dossiers.items():
        mask = os.path.join(dossier, "MASK.gpkg")
        print(f"\n=== Horizon {hor} — {mask}")
        print("  couches :", lister_couches(mask))
        for scen in a.scenarios:
            niveau, repos, infos = raster_niveaux(mask, dossier, forme, transform, crs, scen)
            for t in infos:
                print("  ", t)
            prof = niveau - z
            prof[~(prof > 0)] = np.nan          # hors zone, NoData ou terrain au-dessus
            prof[z < a.z_estran] = np.nan       # fleuve / estran : pas de la terre submergée
            prof = prof.astype("float32")
            aire = np.isfinite(prof).sum() * a.res ** 2 / 1e6
            resultats[(scen, hor)] = (prof, aire)
            enj = {t: enjeux(dossier, t, scen, bornes, crs)
                   for t in ("batiments", "puits", "installations")}
            ligne = {"horizon": hor, "scenario": NOMS_SCEN[scen],
                     "niveau_eau_min_m": round(float(np.nanmin(niveau)), 2) if np.isfinite(niveau).any() else "",
                     "niveau_eau_max_m": round(float(np.nanmax(niveau)), 2) if np.isfinite(niveau).any() else "",
                     "superficie_submergee_km2": round(aire, 3)}
            for b0, b1, et in zip(BORNES[:-1], BORNES[1:], ETIQ):
                ligne[f"km2 {et}"] = round(((prof > b0) & (prof <= b1)).sum() * a.res ** 2 / 1e6, 3)
            for t, g in enj.items():
                ligne[f"{t}_exposes"] = 0 if g is None else len(g)
            lignes.append(ligne)
            print(f"  {NOMS_SCEN[scen]} : {aire:.2f} km², "
                  + ", ".join(f"{t} {ligne[f'{t}_exposes']}" for t in enj))

            with rasterio.open(os.path.join(a.out, f"hauteur_eau_{scen}_{hor}.tif"), "w",
                               driver="GTiff", height=forme[0], width=forme[1], count=1,
                               dtype="float32", crs=crs, transform=transform, nodata=np.nan,
                               compress="deflate", tiled=True) as dst:
                dst.write(prof, 1)

            titre = f"Rimouski — {NOMS_SCEN[scen].lower()}, horizon {hor}"
            sous = (f"SSP5-8.5, élévation médiane du niveau marin (p50) · hauteur d'eau = "
                    f"niveau d'eau de la zone − altitude du sol (CGVD28) · {aire:.2f} km² submergés")
            emp = emprise_inondee(prof, transform)
            carte(prof, repos, z, transform, crs, a.res, emp, titre, sous, enj, a.fond, terre,
                  bornes, os.path.join(a.out, f"carte_{scen}_{hor}.png"), scen, a.z_estran)
            ez = tuple(a.zoom) if a.zoom else emprise_zoom(prof, transform, a.res, enj)
            if ez:
                carte(prof, repos, z, transform, crs, a.res, ez, titre + " — zoom", sous, enj,
                      a.fond, terre, bornes, os.path.join(a.out, f"carte_{scen}_{hor}_zoom.png"),
                      scen, a.z_estran)
                print(f"  zoom : {', '.join(f'{v:.0f}' for v in ez)} (EPSG:32198)")
            pu = enj.get("puits")
            if pu is not None and len(pu) and dans(pu, ez) < len(pu):
                ep = emprise_puits(pu, prof, transform, a.res)
                if ep:
                    carte(prof, repos, z, transform, crs, a.res, ep, titre + " — puits", sous,
                          enj, a.fond, terre, bornes,
                          os.path.join(a.out, f"carte_{scen}_{hor}_puits.png"), scen, a.z_estran)
                    print(f"  carte des puits : {dans(pu, ep)} / {len(pu)} puits dans le cadre")

    if not lignes:
        sys.exit("Aucun résultat : MASK.gpkg introuvable pour les horizons demandés.")
    with open(os.path.join(a.out, "bilan_rimouski.csv"), "w", newline="",
              encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(lignes[0].keys()), delimiter=";")
        w.writeheader()
        w.writerows(lignes)

    if len(resultats) > 1:
        union = np.zeros(forme, bool)
        for prof, _ in resultats.values():
            union |= np.isfinite(prof)
        emp = emprise_inondee(np.where(union, 1.0, np.nan), transform)
        ordre = sorted(resultats, key=lambda k: (k[1], k[0] != "repos"))
        comparaison({k: resultats[k] for k in ordre}, z, transform, a.res, emp,
                    os.path.join(a.out, "comparaison_scenarios.png"))
    print(f"\nTerminé → {os.path.abspath(a.out)}")


if __name__ == "__main__":
    main()
