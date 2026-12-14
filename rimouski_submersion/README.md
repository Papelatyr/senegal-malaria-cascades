# Submersion côtière — Rimouski (niveau d'eau total)

`submersion_rimouski.py` cartographie la hauteur d'eau à Rimouski pour les scénarios
SSP5-8.5 (élévation médiane du niveau marin, p50), horizons 2060 et 2100 :

* **avec vagues (total water level)** = couches `still_water_level` + `total_water_level`
  de `MASK.gpkg` (disjointes) ;
* **au repos** = couche `still_water_level` seule.

Hauteur d'eau = niveau d'eau de la zone (`level`) − altitude du sol (MNT, CGVD28),
comme dans l'analyse d'exposition. Seules les tuiles `RIM_*` de `mnt.vrt` sont lues.

## Données attendues (dossier `DONNEES`, cherchées automatiquement)

```
v3/
  20261029_mnt/mnt.vrt + tiles/RIM_*.tif
  2060_ssp585-slr-p50/MASK.gpkg, infra-batiments.gpkg, infra-puits.gpkg, infra-installations.gpkg
  2100_ssp585-slr-p50/(mêmes fichiers)
  .../donnees_auxiliaires/ne_10m_land.geojson   (encart, facultatif)
```

## Lancement

```bash
pip install rasterio geopandas pyogrio scipy matplotlib contextily
python submersion_rimouski.py
```

Options : `--horizons 2100`, `--scenarios vagues`, `--zoom XMIN YMIN XMAX YMAX`
(EPSG:32198), `--fond relief` (sans Internet), `--res 1`, `--z-estran 0`.

## Sorties (`sorties_rimouski/`)

| Fichier | Contenu |
|---|---|
| `carte_vagues_2100.png` … | carte de Rimouski : hauteur d'eau par classe, zone au repos hachurée, enjeux exposés, encart, nord, échelle |
| `carte_vagues_2100_zoom.png` … | zoom automatique sur le secteur comptant le plus de bâtiments exposés |
| `comparaison_scenarios.png` | panneaux empilés : 2060 / 2100 × repos / vagues |
| `hauteur_eau_<scenario>_<horizon>.tif` | hauteur d'eau (m) |
| `bilan_rimouski.csv` | superficie par classe de hauteur, enjeux exposés |

Les images de `exemple/` sont faites sur des **données fictives** (mise en page seulement).
