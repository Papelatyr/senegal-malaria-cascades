#!/usr/bin/env python3
"""
Cartographie de la submersion côtière à Rimouski en fonction du niveau d'eau.

Entrées (dossier Google Drive du projet) :
  - mnt.vrt + tiles/*.tif   : MNT LiDAR (EPSG:32198, 1 m). Seules les tuiles
                              dont le nom commence par « RIM_ » sont lues.
  - MASK.gpkg               : masque (optionnel). Par défaut son contour est
                              tracé en rouge sur les cartes, comme référence ;
                              voir --mask-role.

Méthode (« baignoire connectée ») :
  pour chaque niveau h, une cellule est inondée si z < h ET si elle est reliée
  hydrauliquement (connexité 8) à la mer : cellules du masque, cellules NoData
  du MNT en bordure côté mer, ou cellules dont l'altitude est <= --z-mer.
  La lame d'eau est h - z, affichée en bleu.

Sorties (dans --out) :
  - submersion_rimouski.png      : panneaux empilés, un par niveau d'eau
  - submersion_<h>m.png          : une carte par niveau
  - lame_eau_<h>m.tif            : GeoTIFF de la lame d'eau (m)
  - superficies.csv              : superficie inondée par niveau

Lancement : vérifiez DONNEES dans la section CONFIGURATION, puis
  python submersion_rimouski.py
  (ou bouton « Exécuter » dans Spyder / VS Code / PyCharm)

Exemple avec options :
  python submersion_rimouski.py --vrt /chemin/mnt.vrt --mask /chemin/MASK.gpkg \
      --niveaux 3 3.5 4 4.5 5 6 --res 2 --out sorties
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
from rasterio.merge import merge
from rasterio.transform import array_bounds
from scipy import ndimage

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LightSource  # noqa: E402

# =========================================================================== #
#  CONFIGURATION — à vérifier avant de lancer (utilisée si aucun argument)
# =========================================================================== #
# Dossier qui contient toutes les données (copie du Drive sur le serveur UQAR) :
DONNEES = r"\\sabre.uqar.ca\ldgizc-etu\Pape Latyr Faye\Thése Pape\Article 2\v3"

# Chemins attendus ; s'ils n'existent pas, le script cherche lui-même
# mnt.vrt et MASK.gpkg dans DONNEES (sous-dossiers compris).
VRT_DEFAUT = os.path.join(DONNEES, "20261029_mnt", "mnt.vrt")        # + tiles/RIM_*.tif
MASK_DEFAUT = os.path.join(DONNEES, "2100_ssp585-slr-p50", "MASK.gpkg")
NIVEAUX_DEFAUT = [3.0, 3.5, 4.0, 4.5, 5.0, 6.0]   # m, même référentiel que le MNT
RESOLUTION_DEFAUT = 2.0                             # m (1 = pleine résolution)
SORTIES_DEFAUT = "sorties_rimouski"
# =========================================================================== #


def chercher(nom, racine, preference="", profondeur_max=5):
    """Cherche le fichier `nom` sous `racine` ; préfère un chemin contenant `preference`."""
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
# Lecture du MNT (tuiles RIM_ seulement)
# --------------------------------------------------------------------------- #
def tuiles_rimouski(vrt_path: str, prefixe: str = "RIM_") -> list[str]:
    """Liste les fichiers sources du VRT dont le nom commence par `prefixe`."""
    racine = os.path.dirname(os.path.abspath(vrt_path))
    tree = ET.parse(vrt_path)
    chemins = []
    for el in tree.iter("SourceFilename"):
        nom = el.text.strip()
        if not os.path.basename(nom).startswith(prefixe):
            continue
        if el.get("relativeToVRT") == "1":
            nom = os.path.join(racine, nom)
        if nom not in chemins:
            chemins.append(nom)
    return chemins


def lire_mnt(tuiles: list[str], res: float):
    """Mosaïque les tuiles à la résolution `res` (m). Retourne (z, transform, crs)."""
    manquantes = [t for t in tuiles if not os.path.exists(t)]
    if manquantes:
        sys.exit("Tuiles introuvables :\n  " + "\n  ".join(manquantes))
    srcs = [rasterio.open(t) for t in tuiles]
    try:
        crs = srcs[0].crs
        z, transform = merge(
            srcs, res=res, nodata=np.nan, dtype="float32",
            resampling=Resampling.average if res > 1 else Resampling.bilinear,
        )
    finally:
        for s in srcs:
            s.close()
    z = z[0].astype("float32")
    z[(z < -100) | (z > 10000)] = np.nan  # valeurs NoData du type -9999
    return z, transform, crs


# --------------------------------------------------------------------------- #
# Masque
# --------------------------------------------------------------------------- #
def rasteriser_masque(mask_path, shape, transform, crs):
    import geopandas as gpd
    from rasterio.features import rasterize
    from shapely.geometry import box

    bornes = array_bounds(shape[0], shape[1], transform)  # (ouest, sud, est, nord)
    # lecture limitée à l'emprise de Rimouski (le fichier complet est gros)
    gdf = gpd.read_file(mask_path, bbox=gpd.GeoSeries([box(*bornes)], crs=crs))
    if gdf.crs is not None and crs is not None and gdf.crs != crs:
        gdf = gdf.to_crs(crs)
    gdf = gdf[gdf.intersects(box(*bornes))]
    if gdf.empty:
        print("  ! MASK.gpkg ne recoupe pas l'emprise de Rimouski : ignoré.")
        return None
    print(f"  masque : {len(gdf)} polygone(s) dans l'emprise")
    return rasterize(
        ((g, 1) for g in gdf.geometry), out_shape=shape, transform=transform,
        fill=0, dtype="uint8",
    ).astype(bool)


# --------------------------------------------------------------------------- #
# Submersion
# --------------------------------------------------------------------------- #
STRUCT8 = np.ones((3, 3), dtype=bool)


def graines_mer(z, masque_mer, z_mer):
    """Cellules d'où part la submersion (la mer)."""
    nodata = np.isnan(z)
    # NoData relié au bord du raster = hors levé, généralement le fleuve
    lab, _ = ndimage.label(nodata, structure=STRUCT8)
    bord = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    nodata_bord = np.isin(lab, bord[bord > 0])
    graines = nodata_bord.copy()
    if masque_mer is not None:
        graines |= masque_mer
    bas = np.nan_to_num(z, nan=np.inf) <= z_mer
    if graines.any():
        # cellules sous z_mer : seulement celles reliées à la mer déjà connue
        # (une cuvette isolée sous 0 m derrière une digue n'est PAS la mer)
        lab, _ = ndimage.label(bas | graines, structure=STRUCT8)
        ids = np.unique(lab[graines])
        graines |= bas & np.isin(lab, ids[ids > 0])
    else:
        print("  ! ni masque ni NoData côté mer : la mer = cellules <= --z-mer")
        graines = bas
    return graines


def submersion(z, niveau, graines, connectee=True):
    """Lame d'eau (m) pour un niveau donné ; NaN hors zone inondée."""
    zf = np.nan_to_num(z, nan=-np.inf)
    sous = (zf < niveau) | graines
    if connectee:
        lab, _ = ndimage.label(sous, structure=STRUCT8)
        ids = np.unique(lab[graines & sous])
        inonde = np.isin(lab, ids[ids > 0])
    else:
        inonde = sous
    inonde &= ~np.isnan(z)          # on ne dessine que la terre submergée
    if graines is not None:
        inonde &= ~graines           # ... et pas le fleuve lui-même
    lame = np.where(inonde, niveau - z, np.nan).astype("float32")
    return lame


# --------------------------------------------------------------------------- #
# Affichage
# --------------------------------------------------------------------------- #
BLEUS = LinearSegmentedColormap.from_list(
    "submersion", ["#c6e3ff", "#6fb3f0", "#2a7fd4", "#0b4f9c", "#06275a"]
)


def ombrage(z, res):
    zf = np.where(np.isnan(z), np.nanmin(z) if np.isfinite(np.nanmin(z)) else 0, z)
    hs = LightSource(azdeg=315, altdeg=45).hillshade(zf, vert_exag=6, dx=res, dy=res)
    lo, hi = np.nanpercentile(z, [2, 98]) if np.isfinite(z).any() else (0, 1)
    alt = np.clip((zf - lo) / max(hi - lo, 1e-6), 0, 1)
    img = 0.55 * hs + 0.45 * (0.35 + 0.65 * alt)     # ombrage + altitude (clair = haut)
    return np.ma.masked_where(np.isnan(z), img)


def emprise_zoom(lames, z, marge=None):
    """Cadre ajusté à la plus grande zone inondée (+ marge en pixels)."""
    tout = np.zeros(z.shape, bool)
    for l in lames:
        tout |= ~np.isnan(l)
    if not tout.any():
        return slice(None), slice(None)
    r, c = np.where(tout)
    if marge is None:   # ~8 % de l'étendue inondée, pour voir le fleuve et l'arrière-pays
        marge = int(0.08 * max(r.max() - r.min(), c.max() - c.min())) + 10
    r0, r1 = max(r.min() - marge, 0), min(r.max() + marge, z.shape[0])
    c0, c1 = max(c.min() - marge, 0), min(c.max() + marge, z.shape[1])
    return slice(r0, r1), slice(c0, c1)


COUL_FLEUVE = "#b7c9d9"


def dessiner(ax, hs, lame, extent, vmax, mer=None, contour=None):
    ax.set_facecolor(COUL_FLEUVE)        # NoData (hors levé) = fleuve
    ax.imshow(hs, cmap="gray", vmin=-0.15, vmax=1.05, extent=extent,
              interpolation="bilinear")
    if mer is not None and mer.any():
        ax.imshow(np.ma.masked_where(~mer, mer), cmap=LinearSegmentedColormap.from_list(
            "f", [COUL_FLEUVE, COUL_FLEUVE]), extent=extent, interpolation="nearest")
    im = ax.imshow(lame, cmap=BLEUS, vmin=0, vmax=vmax, extent=extent,
                   interpolation="nearest", alpha=0.9)
    if contour is not None and contour.any():
        ax.contour(contour.astype("uint8"), levels=[0.5], colors="red",
                   linewidths=0.8, extent=extent, origin="upper")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return im


def echelle(ax, extent, longueur=None):
    largeur = extent[1] - extent[0]
    if longueur is None:
        longueur = 10 ** np.floor(np.log10(largeur / 4))
        if largeur / 4 / longueur >= 5:
            longueur *= 5
        elif largeur / 4 / longueur >= 2:
            longueur *= 2
    x0 = extent[0] + 0.03 * largeur
    y0 = extent[2] + 0.07 * (extent[3] - extent[2])
    ax.plot([x0, x0 + longueur], [y0, y0], color="k", lw=3, solid_capstyle="butt")
    txt = f"{longueur/1000:g} km" if longueur >= 1000 else f"{longueur:g} m"
    ax.text(x0 + longueur / 2, y0, txt + "\n", ha="center", va="bottom", fontsize=8)


# --------------------------------------------------------------------------- #
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vrt", default=VRT_DEFAUT, help="chemin de mnt.vrt")
    p.add_argument("--mask", default=MASK_DEFAUT,
                   help="chemin de MASK.gpkg (optionnel ; '' pour aucun)")
    p.add_argument("--mask-role", choices=["contour", "mer", "exclure", "aucun"],
                   default="contour",
                   help="contour : contour rouge du masque sur les cartes (référence, "
                        "p. ex. zone submergée 2100) ; mer : polygones = eau libre d'où part la submersion ; "
                        "exclure : zones à ne jamais inonder ; aucun : ignorer")
    p.add_argument("--niveaux", type=float, nargs="+",
                   default=NIVEAUX_DEFAUT,
                   help="niveaux d'eau en m (même référentiel que le MNT)")
    p.add_argument("--res", type=float, default=RESOLUTION_DEFAUT, help="résolution de calcul (m)")
    p.add_argument("--z-mer", type=float, default=0.0,
                   help="altitude sous laquelle une cellule est considérée comme mer")
    p.add_argument("--bathtub", action="store_true",
                   help="baignoire simple (sans contrainte de connexité)")
    p.add_argument("--prefixe", default="RIM_", help="préfixe des tuiles à lire")
    p.add_argument("--pas-de-zoom", action="store_true",
                   help="garder toute l'emprise au lieu de zoomer sur la côte")
    p.add_argument("--out", default=SORTIES_DEFAUT)
    a = p.parse_args()

    if not os.path.exists(a.vrt):
        print(f"{a.vrt} absent : recherche de mnt.vrt dans {DONNEES} ...")
        trouve = chercher("mnt.vrt", DONNEES, "mnt") if os.path.isdir(DONNEES) else None
        if trouve is None:
            sys.exit(f"MNT introuvable.\n-> Vérifiez DONNEES dans la section "
                     "CONFIGURATION en haut du fichier, ou passez --vrt \"chemin\\mnt.vrt\".")
        a.vrt = trouve
    print(f"MNT    : {a.vrt}")
    if a.mask and not os.path.exists(a.mask):
        trouve = chercher("MASK.gpkg", DONNEES, "2100") if os.path.isdir(DONNEES) else None
        if trouve is None:
            print("  ! MASK.gpkg introuvable : cartes sans contour de référence")
        a.mask = trouve
    if a.mask:
        print(f"Masque : {a.mask}")

    os.makedirs(a.out, exist_ok=True)
    tuiles = tuiles_rimouski(a.vrt, a.prefixe)
    if not tuiles:
        sys.exit(f"Aucune tuile « {a.prefixe}* » dans {a.vrt}")
    print(f"Tuiles Rimouski ({len(tuiles)}) :", *[os.path.basename(t) for t in tuiles])

    print(f"Lecture du MNT à {a.res:g} m ...")
    z, transform, crs = lire_mnt(tuiles, a.res)
    print(f"  grille {z.shape[1]} x {z.shape[0]}, z de {np.nanmin(z):.2f} à {np.nanmax(z):.2f} m")

    masque_mer = None
    contour = None
    if a.mask and a.mask_role != "aucun":
        print("Lecture du masque ...")
        m = rasteriser_masque(a.mask, z.shape, transform, crs)
        if m is not None:
            if a.mask_role == "contour":
                contour = m
            elif a.mask_role == "mer":
                masque_mer = m
            else:  # exclure
                z = np.where(m, np.inf, z).astype("float32")

    graines = graines_mer(z, masque_mer, a.z_mer)
    niveaux = sorted(a.niveaux)
    lames, lignes = [], []
    for h in niveaux:
        lame = submersion(z, h, graines, connectee=not a.bathtub)
        lames.append(lame)
        aire = np.count_nonzero(~np.isnan(lame)) * a.res ** 2 / 1e6
        prof = np.nanmax(lame) if aire > 0 else 0.0
        lignes.append((h, aire, prof))
        print(f"  niveau {h:5.2f} m : {aire:8.3f} km² inondés, lame max {prof:.2f} m")

        prof_tif = os.path.join(a.out, f"lame_eau_{h:g}m.tif")
        with rasterio.open(prof_tif, "w", driver="GTiff", height=z.shape[0],
                           width=z.shape[1], count=1, dtype="float32", crs=crs,
                           transform=transform, nodata=np.nan, compress="deflate",
                           tiled=True) as dst:
            dst.write(lame, 1)

    with open(os.path.join(a.out, "superficies.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["niveau_m", "superficie_inondee_km2", "lame_max_m"])
        for h, aire, prof in lignes:
            w.writerow([f"{h:g}", f"{aire:.4f}", f"{prof:.3f}"])

    # ---- figures ---------------------------------------------------------
    rs, cs = (slice(None), slice(None)) if a.pas_de_zoom else emprise_zoom(lames, z)
    zc = z[rs, cs]
    ouest, sud, est, nord = array_bounds(z.shape[0], z.shape[1], transform)
    x0 = ouest + (cs.start or 0) * a.res
    y1 = nord - (rs.start or 0) * a.res
    extent = (x0, x0 + zc.shape[1] * a.res, y1 - zc.shape[0] * a.res, y1)
    hs = ombrage(np.where(np.isinf(zc), np.nan, zc), a.res)
    vmax = max(1.0, np.ceil(max(l for _, _, l in lignes)))

    # figure empilée (comme l'exemple)
    ratio = zc.shape[0] / zc.shape[1]
    largeur = 12
    haut_panneau = largeur * ratio
    fig = plt.figure(figsize=(largeur + 1.6, haut_panneau * len(niveaux) + 1.4))
    gs = fig.add_gridspec(len(niveaux) + 1, 1,
                          height_ratios=[0.08 * largeur / max(haut_panneau, 1e-6)]
                          + [1] * len(niveaux), hspace=0.12,
                          left=0.12, right=0.98, top=0.95, bottom=0.02)
    cax = fig.add_subplot(gs[0])
    for i, (h, lame) in enumerate(zip(niveaux, lames)):
        ax = fig.add_subplot(gs[i + 1])
        im = dessiner(ax, hs, lame[rs, cs], extent, vmax, graines[rs, cs],
                      None if contour is None else contour[rs, cs])
        aire = lignes[i][1]
        ax.text(-0.02, 0.5, f"$h$ = {h:g} m", transform=ax.transAxes,
                ha="right", va="center", fontsize=14)
        ax.text(0.99, 0.04, f"{aire:.2f} km²", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=9,
                bbox=dict(fc="white", ec="none", alpha=0.75, pad=2))
        if i == len(niveaux) - 1:
            echelle(ax, extent)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.ax.xaxis.set_ticks_position("bottom")
    cax.set_title("Lame d'eau (m) — submersion à Rimouski selon le niveau d'eau",
                  fontsize=12)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    elems = [Patch(fc=COUL_FLEUVE, ec="none", label="Fleuve")]
    if contour is not None:
        elems.append(Line2D([], [], color="red", lw=1.2,
                            label=f"Contour {os.path.basename(a.mask)}"))
    fig.legend(handles=elems, loc="upper right", ncol=len(elems), frameon=False,
               fontsize=9, bbox_to_anchor=(0.98, 0.995))
    fig.savefig(os.path.join(a.out, "submersion_rimouski.png"), dpi=200)
    plt.close(fig)

    # une carte par niveau
    for h, lame, (_, aire, _) in zip(niveaux, lames, lignes):
        fig, ax = plt.subplots(figsize=(12, 12 * ratio + 1.2))
        im = dessiner(ax, hs, lame[rs, cs], extent, vmax, graines[rs, cs],
                      None if contour is None else contour[rs, cs])
        echelle(ax, extent)
        ax.set_title(f"Rimouski — niveau d'eau {h:g} m  ({aire:.2f} km² submergés)")
        fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.04, pad=0.03,
                     label="Lame d'eau (m)")
        fig.savefig(os.path.join(a.out, f"submersion_{h:g}m.png"), dpi=200,
                    bbox_inches="tight")
        plt.close(fig)

    print(f"Terminé → {os.path.abspath(a.out)}")


if __name__ == "__main__":
    main()
