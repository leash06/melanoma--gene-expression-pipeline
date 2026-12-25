# Enquete sur une maladie : le melanome cutane (GEO GSE15605)

Module Shell / Fichiers / Administration systeme / Script / Python

## Question

Quels genes distinguent le **melanome cutane** de la **peau normale**, et
lesquels varient entre **melanome primitif** et **metastase** (progression
tumorale) ?

Le jeu GSE15605 contient 74 echantillons : 16 peaux normales, 46 melanomes
primitifs et 12 metastases (puces Affymetrix HG-U133 Plus 2.0). Il ne
contient pas de naevus : la peau normale sert de reference benigne.

## Motif recherche

Une sonde (un gene) est retenue comme **biomarqueur** si :

| Critere | Seuil |
|---|---|
| p-value ajustee (test t de Welch + correction de Benjamini-Hochberg) | < 0.05 |
| changement d'expression (fold change) | >= 1.5 (\|log2FC\| >= 0.585) |

Le motif est recherche dans deux comparaisons :
`melanome_vs_normale` (primitif + metastase contre peau normale) et
`metastase_vs_primitif`.

## Installation (machine propre Ubuntu / WSL)

```bash
sudo apt update
sudo apt install -y git curl python3 python3-venv cron
git clone https://github.com/leash06/melanoma--gene-expression-pipeline.git projet_melanome
cd projet_melanome
```

Rien d'autre a installer a la main : au premier lancement, `run.sh` cree
l'environnement Python isole `.venv/` et y installe les versions figees de
`requirements.txt`.

## Mode d'emploi

```bash
./run.sh            # pipeline complet (environ 345 Mo telecharges au 1er lancement)
./run.sh -h         # aide
./run.sh -f         # forcer le re-telechargement des donnees brutes
./run.sh -d DOSSIER -o DOSSIER   # autres dossiers de donnees / resultats
```

Le script peut etre relance autant de fois que voulu sans nettoyage : les
donnees deja presentes et verifiees ne sont pas retelechargees, les resultats
sont recalcules et une nouvelle archive datee est creee.

### Etapes executees par `run.sh`

| # | Etape | Outils |
|---|---|---|
| 0 | dossiers, journal horodate, verification des outils | `mkdir`, `mktemp`, `date` |
| 1 | environnement Python isole | `python3 -m venv`, `pip` |
| 2 | telechargement GEO (si absent) | `curl` |
| 3 | integrite + lecture seule | `sha256sum -c`, `gzip -t`, `tar -tf`, `chmod 444` |
| 4 | extraction et nettoyage par tubes | `zcat`, `sed`, `grep`, `tr`, `cut`, `awk`, `paste`, `sort`, `uniq` |
| 5 | tests automatiques | `pytest` |
| 6 | analyse statistique + motif | `scripts/analyse.py` |
| 7 | figures | `scripts/figures.py` |
| 8 | sommes de controle des resultats + archive datee | `sha256sum`, `tar -czf` |

### Codes de retour

| Code | Signification |
|---|---|
| 0 | succes |
| 1 | erreur (option invalide, commande en echec...) |
| 2 | fichier manquant ou vide |
| 3 | outil ou paquet manquant |
| 4 | telechargement impossible |
| 5 | somme SHA-256 differente (donnee corrompue) |
| 130 / 143 | interruption (Ctrl+C) / arret (kill) |

En cas d'erreur, le message indique la ligne et la commande en echec ;
le `trap` supprime toujours les fichiers temporaires (`tmp.XXXXXX/`).

## Arborescence

```
projet_melanome/
├── run.sh                  script unique : tout le pipeline
├── requirements.txt        environnement Python (versions figees)
├── README.md  SOURCES.md  LIEN_GIT.txt  rapport.pdf
├── scripts/
│   ├── fonctions.sh        fonctions shell reutilisees (log, erreur, verifier_fichier,
│   │                       verifier_commande, telecharger, verifier_somme, proteger)
│   ├── analyse.py          statistiques + recherche du motif (argparse)
│   └── figures.py          figures PNG (argparse)
├── tests/
│   ├── conftest.py
│   └── test_analyse.py     11 tests automatiques (donnees synthetiques)
├── cron/
│   └── installer_cron.sh   installation de la tache planifiee
├── checksums/              sommes SHA-256 de reference generees au 1er telechargement
├── data/                   (non versionne, cree par run.sh)
│   ├── raw/                donnees brutes GEO, en lecture seule
│   └── clean/              donnees nettoyees par les tubes shell
├── results/                (non versionne, cree par run.sh)
│   ├── tables/  figures/  archives/
│   └── resultats.sha256
└── logs/                   journaux horodates run_AAAAMMJJ_HHMMSS.log
```

## Fichiers produits

| Fichier | Contenu |
|---|---|
| `data/raw/GSE15605_RAW.tar` | archive brute GEO (74 fichiers .CEL, ~345 Mo) |
| `data/raw/GSE15605_series_matrix.txt.gz` | matrice d'expression normalisee (MAS5) + metadonnees |
| `data/raw/GPL570.annot.gz` | annotation des sondes (symboles des genes) |
| `data/clean/inventaire_cel.txt` | liste des fichiers .CEL de l'archive brute |
| `data/clean/echantillons.tsv` | identifiant GSM et titre de chaque echantillon |
| `data/clean/expression.tsv` | matrice sondes x echantillons nettoyee |
| `data/clean/annotation.tsv` | correspondance sonde -> gene |
| `results/tables/effectifs_shell.tsv` | effectifs par groupe calcules en shell |
| `results/tables/effectifs_groupes.csv` | effectifs par groupe calcules en Python |
| `results/tables/de_melanome_vs_normale.csv` | statistiques de toutes les sondes, melanome vs peau normale |
| `results/tables/de_metastase_vs_primitif.csv` | statistiques de toutes les sondes, metastase vs primitif |
| `results/tables/motif_biomarqueurs.csv` | sondes correspondant au motif (les deux comparaisons) |
| `results/tables/resume.json` | resume chiffre : effectifs, nombre de biomarqueurs, top 10 |
| `results/figures/volcano_melanome_vs_normale.png` | volcano plot |
| `results/figures/volcano_metastase_vs_primitif.png` | volcano plot |
| `results/figures/acp_echantillons.png` | ACP des 74 echantillons |
| `results/figures/top_biomarqueurs.png` | expression des 6 meilleurs biomarqueurs par groupe |
| `results/resultats.sha256` | sommes SHA-256 de tous les resultats |
| `results/archives/resultats_GSE15605_AAAAMMJJ_HHMMSS.tar.gz` | archive datee des resultats |
| `logs/run_AAAAMMJJ_HHMMSS.log` | journal horodate de chaque execution |

## Integrite et droits d'acces

- Les sommes SHA-256 de reference sont generees dans `checksums/` au premier
  telechargement (non versionnees). A chaque lancement, `sha256sum -c` verifie
  les donnees brutes ; une reference manquante est recalculee automatiquement.
- Les donnees brutes sont mises en lecture seule (`chmod 444` : `r--r--r--`).
- Les scripts sont executables (`chmod +x`), les journaux en `640`.

## Tache planifiee (cron)

```bash
sudo service cron start            # sous WSL, cron n'est pas demarre par defaut
./cron/installer_cron.sh           # chaque lundi a 03h00
./cron/installer_cron.sh -p "30 2 * * *"   # autre periode (ici : tous les jours a 02h30)
./cron/installer_cron.sh -s        # supprimer la tache
crontab -l                         # verifier
```

Ligne installee :
`0 3 * * 1 cd <projet> && ./run.sh >> logs/cron.log 2>&1 # pipeline_melanome`

## Tests

Les tests sont lances automatiquement par `run.sh` (etape 5). Pour les lancer seuls :

```bash
.venv/bin/python -m pytest -v tests
```

## Membres du groupe

| Membre | Matricule |
|---|---|
| ZAHAF Moussaab Abdsattar | 122609002505 |
| RAHABI Abdelmalek | 132634050413 |
| BOUDJEMAA Achref Abdelkafi | 232331432506 |
| DERMOUCH Houssem | 212131000947 |
| SAADI Zaid | 212231444313 |
