"""
Lanceur : modifiez les chemins ci-dessous, puis exécutez
    python lancer_rimouski.py
(ou ouvrez ce fichier dans Spyder / VS Code / PyCharm et lancez-le).

Les chemins pointent vers votre Google Drive synchronisé
(Google Drive pour ordinateur). Placez ce fichier dans le même dossier
que submersion_rimouski.py.
"""
import os
import sys

# ------------------------------------------------------------------ #
# 1) DOSSIER DU PROJET SUR VOTRE DRIVE — adaptez la première ligne
# ------------------------------------------------------------------ #
# Windows (Google Drive pour ordinateur, lecteur G:) :
DRIVE = r"G:\Mon Drive"
# macOS :   DRIVE = os.path.expanduser("~/Library/CloudStorage/GoogleDrive-VOTRE_COURRIEL/Mon disque")
# Colab :   from google.colab import drive; drive.mount("/content/drive"); DRIVE = "/content/drive/MyDrive"

PROJET = os.path.join(DRIVE, "Donnée Submersion ",           # attention : espace final
                      "Donnée Submersion Pape nouvelle version")

VRT  = os.path.join(PROJET, "20261029_mnt", "mnt.vrt")         # + tiles/RIM_*.tif
MASK = os.path.join(PROJET, "2100_ssp585-slr-p50", "MASK.gpkg")
SORTIES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sorties_rimouski")

# ------------------------------------------------------------------ #
# 2) PARAMÈTRES
# ------------------------------------------------------------------ #
NIVEAUX = [3.0, 3.5, 4.0, 4.5, 5.0, 6.0]  # niveaux d'eau (m), même référentiel que le MNT
RESOLUTION = 2      # m ; 1 = pleine résolution (beaucoup de mémoire)
MASK_ROLE = "contour"  # "contour" (tracé rouge), "mer", "exclure" ou "aucun"

# ------------------------------------------------------------------ #
for chemin in (VRT, MASK):
    if not os.path.exists(chemin):
        sys.exit(f"Introuvable : {chemin}\n-> Vérifiez la variable DRIVE en haut du fichier.")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import submersion_rimouski  # noqa: E402

sys.argv = ["submersion_rimouski.py", "--vrt", VRT, "--mask", MASK,
            "--mask-role", MASK_ROLE, "--res", str(RESOLUTION), "--out", SORTIES,
            "--niveaux", *map(str, NIVEAUX)]
submersion_rimouski.main()
