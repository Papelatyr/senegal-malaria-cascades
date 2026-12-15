# Cartographie de l'exposition par MRC — niveau d'eau total (avec vagues)

Script : `cartographie_mrc.py`. Il produit quatre figures (PNG à 300 dpi) et un tableau par MRC à partir des fichiers `infra-*.gpkg` (horizons 2060 et 2100, scénario SSP5-8.5 p50).

| Fichier | Contenu |
|---|---|
| `01_synthese_mrc_TWL.png` | Chiffres clés ; carte des bâtiments exposés pour 1 000 habitants ; valeur foncière exposée par MRC |
| `02_batiments_mrc_TWL.png` | Bâtiments exposés : cercles proportionnels (2060 foncé dans 2100 clair) et colonnes par MRC |
| `03_installations_sante_TWL.png` | Chaque installation de santé exposée : profondeur en 2100, exposée dès 2060 ou non, liste numérotée |
| `04_puits_mrc_TWL.png` | Puits exposés par MRC |
| `exposition_mrc_TWL.csv` | Tableau par MRC (séparateur `;`, s'ouvre dans Excel) |

## Méthode (identique à prep.py)
- « Avec vagues » (TWL) = union des couches `still_water_level` et `total_water_level`.
- Doublons exacts retirés ; profondeur > 0 ; bâtiments `Disparu`, `Erroné` et `Indéterminé` exclus.
- Valeur = `val_imbl`. La MRC vient de `mrs_co_mrc` (ou de `MRC_CODE` pour les installations), puis est jointe à `CO_MRC` de `DR_2021_QC_LimNum_harmo.shp`.
- Totaux obtenus (identiques au README d'exposition) :
  - 2060 : 11 638 bâtiments, 2 443,7 M$, 382 puits, 11 installations ;
  - 2100 : 13 786 bâtiments, 2 928,7 M$, 465 puits, 15 installations.

## Lancer
```
pip install geopandas pyogrio matplotlib
python cartographie_mrc.py --mrc "\\sabre.uqar.ca\...\Limites QC\Limites MRC\DR_2021_QC_LimNum_harmo.shp"
```
- Les enjeux (`infra-*.gpkg`) sont cherchés sous `--donnees`. Par défaut : `\\sabre.uqar.ca\ldgizc-etu\Pape Latyr Faye\Thése Pape\Article 2\v3`.
- Le trait de côte est livré avec le script, dans `donnees/terres_est_quebec.gpkg` (extrait Natural Earth). Garde ce dossier à côté du script.
- Les limites des MRC (`DR_2021_QC_LimNum_harmo.shp`, dossier « Limites QC/Limites MRC ») sont cherchées sous `--donnees`, puis dans les dossiers parents. Si le script ne les trouve pas, il **le dit clairement**. Il produit alors les cartes sans limites de MRC : symboles seulement, et la carte du taux pour 1 000 habitants est remplacée par la valeur exposée. Donne le chemin avec `--mrc`.
- `--out` : dossier de sortie (défaut `cartes_mrc`).

## Aperçu (`apercu/`)
Les aperçus sont faits avec les vraies données d'enjeux, sans les limites de MRC : le fichier de 14,6 Mo ne passe pas par le connecteur Drive. Avec `--mrc`, la première figure devient une carte des MRC colorées selon le nombre de bâtiments exposés pour 1 000 habitants, et les limites de MRC apparaissent sur toutes les cartes.
