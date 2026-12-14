# Submersion côtière — Rimouski

`submersion_rimouski.py` affiche en bleu la zone submergée (lame d'eau, m) à Rimouski
pour une série de niveaux d'eau, en panneaux empilés (un par niveau).

* MNT : `mnt.vrt` (EPSG:32198, 1 m) — seules les tuiles `RIM_*.tif` sont lues.
* Masque : `MASK.gpkg` (dossier `2100_ssp585-slr-p50`) — par défaut son contour
  est tracé en rouge comme référence (`--mask-role contour`). Autres choix :
  `mer` (polygones = fleuve d'où part l'eau), `exclure`, `aucun`.
* Méthode : baignoire **connectée** (connexité 8) : une cellule est inondée si
  z < niveau et qu'elle est reliée à la mer. `--bathtub` désactive la connexité.

## Installation

```bash
pip install rasterio geopandas pyogrio scipy matplotlib
```

## Lancement le plus simple

Ouvrez `submersion_rimouski.py`, vérifiez la ligne `DONNEES = ...` dans la
section CONFIGURATION (dossier des données, par défaut sur le serveur UQAR ;
mnt.vrt et MASK.gpkg y sont cherchés automatiquement), puis lancez :

```bash
python submersion_rimouski.py
```

## Utilisation en ligne de commande

Le dossier contenant `mnt.vrt` doit aussi contenir `tiles/RIM_003316.tif`,
`tiles/RIM_004058.tif` et `tiles/RIM_004676.tif`.

```bash
python submersion_rimouski.py --vrt /chemin/mnt.vrt --mask /chemin/MASK.gpkg --niveaux 3 3.5 4 4.5 5 6 --res 2 --out sorties_rimouski
```

Sorties : `submersion_rimouski.png` (figure empilée), `submersion_<h>m.png`,
`lame_eau_<h>m.tif`, `superficies.csv`.

Les niveaux doivent être dans le même référentiel vertical que le MNT
(vérifier CGVD2013 vs CGVD28). `--res 1` donne la pleine résolution mais
demande beaucoup de mémoire (~41 × 29 km).
