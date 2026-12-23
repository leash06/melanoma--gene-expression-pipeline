#!/usr/bin/env bash
# =============================================================================
# run.sh - Pipeline "Enquete sur une maladie" : melanome cutane (GEO GSE15605)
#
# Execute tout le pipeline, de la donnee brute jusqu'aux resultats :
#   1. environnement Python isole (.venv + requirements.txt)
#   2. telechargement des donnees GEO (curl)
#   3. verification d'integrite (SHA-256) + donnees brutes en lecture seule
#   4. extraction et nettoyage avec les outils shell (tubes)
#   5. tests automatiques (pytest)
#   6. analyse statistique et recherche du motif (Python)
#   7. figures (Python)
#   8. sommes de controle des resultats + archive datee (tar)
#
# Usage : ./run.sh [-d DOSSIER] [-o DOSSIER] [-f] [-h]
# =============================================================================

set -euo pipefail
set -E   # le trap ERR s'applique aussi dans les fonctions

# --- Chemins fixes -----------------------------------------------------------
RACINE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$RACINE"
DOSSIER_CHECKSUMS="$RACINE/checksums"
DOSSIER_LOGS="$RACINE/logs"
VENV="$RACINE/.venv"

# --- Donnees GEO -------------------------------------------------------------
ACCESSION="GSE15605"
BASE_GEO="https://ftp.ncbi.nlm.nih.gov/geo"
URL_BRUT="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15605/suppl/GSE15605_RAW.tar"
URL_SERIE="$BASE_GEO/series/GSE15nnn/GSE15605/matrix/GSE15605_series_matrix.txt.gz"
URL_ANNOT="$BASE_GEO/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
FICHIER_BRUT="GSE15605_RAW.tar"
FICHIER_SERIE="GSE15605_series_matrix.txt.gz"
FICHIER_ANNOT="GPL570.annot.gz"

# --- Valeurs par defaut des options ------------------------------------------
DOSSIER_DONNEES="data"
DOSSIER_RESULTATS="results"
FORCER=0
DOSSIER_TEMP=""
LOG_FICHIER=""

# --- Fonctions partagees -----------------------------------------------------
# shellcheck source=scripts/fonctions.sh
source "$RACINE/scripts/fonctions.sh"

# --- Aide --------------------------------------------------------------------
usage() {
    cat <<EOF
Usage : ./run.sh [-d DOSSIER] [-o DOSSIER] [-f] [-h]

Pipeline reproductible : profils d'expression du melanome (GEO $ACCESSION).

Options :
  -d DOSSIER   dossier des donnees   (defaut : data)
  -o DOSSIER   dossier des resultats (defaut : results)
  -f           forcer le re-telechargement des donnees brutes
  -h           afficher cette aide

Codes de retour :
  0 succes | 1 erreur | 2 fichier manquant | 3 outil manquant
  4 telechargement impossible | 5 somme SHA-256 differente | 130 interruption
EOF
}

# --- Gestion des erreurs et des signaux --------------------------------------
# ERR  : une commande echoue -> message clair (ligne + commande)
# EXIT : toujours execute a la fin -> suppression des fichiers temporaires
# INT  : Ctrl+C ; TERM : kill -> on sort avec 130 / 143 (EXIT nettoie)
sur_erreur() {
    local code=$? ligne="$1" commande="$2"
    log "ERREUR" "Echec ligne $ligne (code $code) : $commande"
}

nettoyer() {
    local code=$?
    if [ -n "$DOSSIER_TEMP" ] && [ -d "$DOSSIER_TEMP" ]; then
        rm -rf "$DOSSIER_TEMP"
        log "INFO" "Fichiers temporaires supprimes : $DOSSIER_TEMP"
    fi
    if [ "$code" -eq 0 ]; then
        log "INFO" "Pipeline termine avec succes. Journal : $LOG_FICHIER"
    else
        log "ERREUR" "Pipeline arrete (code $code). Journal : $LOG_FICHIER"
    fi
    exit "$code"
}

trap 'sur_erreur "$LINENO" "$BASH_COMMAND"' ERR
trap nettoyer EXIT
trap 'log "ERREUR" "Interruption (Ctrl+C)"; exit 130' INT
trap 'log "ERREUR" "Arret demande (TERM)"; exit 143' TERM

# --- Lecture des options -----------------------------------------------------
while getopts ":d:o:fh" opt; do
    case "$opt" in
        d) DOSSIER_DONNEES="$OPTARG" ;;
        o) DOSSIER_RESULTATS="$OPTARG" ;;
        f) FORCER=1 ;;
        h) usage; exit 0 ;;
        :) echo "Erreur : l'option -$OPTARG demande un argument." >&2; usage >&2; exit 1 ;;
        \?) echo "Erreur : option inconnue -$OPTARG" >&2; usage >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

RAW="$DOSSIER_DONNEES/raw"
CLEAN="$DOSSIER_DONNEES/clean"
TABLES="$DOSSIER_RESULTATS/tables"
FIGURES="$DOSSIER_RESULTATS/figures"
ARCHIVES="$DOSSIER_RESULTATS/archives"

# =============================================================================
# Etape 0 - Preparation : dossiers, journal horodate, dossier temporaire
# =============================================================================
preparer() {
    mkdir -p "$RAW" "$CLEAN" "$TABLES" "$FIGURES" "$ARCHIVES" \
             "$DOSSIER_LOGS" "$DOSSIER_CHECKSUMS"
    LOG_FICHIER="$DOSSIER_LOGS/run_$(date '+%Y%m%d_%H%M%S').log"
    touch "$LOG_FICHIER"
    chmod 640 "$LOG_FICHIER"
    DOSSIER_TEMP="$(mktemp -d "$RACINE/tmp.XXXXXX")"
    log "INFO" "=== Pipeline $ACCESSION - demarrage ==="
    log "INFO" "Donnees : $DOSSIER_DONNEES | Resultats : $DOSSIER_RESULTATS | Forcer : $FORCER"
    verifier_commande curl sha256sum tar gzip zcat awk sed grep cut sort uniq python3
    verifier_fichier "$RACINE/requirements.txt"
}

# =============================================================================
# Etape 1 - Environnement Python isole et reproductible (.venv)
# =============================================================================
preparer_python() {
    # Le fichier temoin contient la somme de requirements.txt : il n'est ecrit
    # qu'apres une installation reussie. Installation interrompue ou
    # requirements.txt modifie -> on reinstalle au lancement suivant.
    local temoin="$VENV/.requirements.sha256"
    local somme
    somme="$(sha256sum "$RACINE/requirements.txt" | cut -d' ' -f1)"
    if [ ! -x "$VENV/bin/python" ]; then
        log "INFO" "Creation de l'environnement isole $VENV"
        python3 -m venv "$VENV" \
            || erreur "Impossible de creer le venv (sudo apt install python3-venv)" 3
    fi
    if [ "$(cat "$temoin" 2>/dev/null)" != "$somme" ]; then
        log "INFO" "Installation des paquets de requirements.txt (quelques minutes)"
        "$VENV/bin/python" -m pip install --quiet -r "$RACINE/requirements.txt" \
            >> "$LOG_FICHIER" 2>&1 \
            || erreur "Installation des paquets impossible (voir $LOG_FICHIER)" 3
        echo "$somme" > "$temoin"
    fi
    PYTHON="$VENV/bin/python"
    log "INFO" "Python : $("$PYTHON" --version 2>&1) ($PYTHON)"
}

# =============================================================================
# Etape 2 - Telechargement (seulement si absent, ou si -f)
# =============================================================================
acquerir() {
    local paire url fichier
    for paire in "$URL_BRUT|$FICHIER_BRUT" "$URL_SERIE|$FICHIER_SERIE" "$URL_ANNOT|$FICHIER_ANNOT"; do
        url="${paire%%|*}"
        fichier="$RAW/${paire##*|}"
        if [ -s "$fichier" ] && [ "$FORCER" -eq 0 ]; then
            log "INFO" "Deja present, pas de telechargement : $fichier"
        else
            [ -e "$fichier" ] && chmod u+w "$fichier" && rm -f "$fichier"
            telecharger "$url" "$fichier"
        fi
    done
}

# =============================================================================
# Etape 3 - Integrite (SHA-256 + controle des formats) et lecture seule
# =============================================================================
verifier_donnees() {
    local f
    for f in "$FICHIER_BRUT" "$FICHIER_SERIE" "$FICHIER_ANNOT"; do
        verifier_fichier "$RAW/$f"
        verifier_somme "$RAW/$f"
    done
    gzip -t "$RAW/$FICHIER_SERIE" || erreur "Archive gzip corrompue : $FICHIER_SERIE" 5
    gzip -t "$RAW/$FICHIER_ANNOT" || erreur "Archive gzip corrompue : $FICHIER_ANNOT" 5
    tar -tf "$RAW/$FICHIER_BRUT" > /dev/null || erreur "Archive tar corrompue : $FICHIER_BRUT" 5
    proteger "$RAW/$FICHIER_BRUT" "$RAW/$FICHIER_SERIE" "$RAW/$FICHIER_ANNOT"
}

# =============================================================================
# Etape 4 - Extraction et nettoyage avec les outils shell (tubes)
#   Les fichiers sont d'abord ecrits dans le dossier temporaire puis deplaces :
#   une interruption ne laisse donc jamais de fichier incomplet dans clean/.
# =============================================================================
nettoyer_donnees() {
    local serie="$RAW/$FICHIER_SERIE"

    # 4a. Inventaire des fichiers .CEL contenus dans l'archive brute
    tar -tf "$RAW/$FICHIER_BRUT" \
        | grep -i '\.cel' \
        | sed -E 's/\.gz$//I' \
        | sort > "$DOSSIER_TEMP/inventaire_cel.txt"
    log "INFO" "Archive brute : $(wc -l < "$DOSSIER_TEMP/inventaire_cel.txt") fichiers .CEL"

    # 4b. Table des echantillons : identifiant GSM <tab> titre
    #     tr transforme la ligne (1 colonne par echantillon) en 1 ligne par echantillon
    zcat "$serie" | grep '^!Sample_geo_accession' | cut -f2- | tr '\t' '\n' | tr -d '"\r' \
        > "$DOSSIER_TEMP/gsm.txt"
    zcat "$serie" | grep '^!Sample_title' | cut -f2- | tr '\t' '\n' | tr -d '"\r' \
        > "$DOSSIER_TEMP/titres.txt"
    {
        printf 'gsm\ttitre\n'
        paste "$DOSSIER_TEMP/gsm.txt" "$DOSSIER_TEMP/titres.txt"
    } > "$DOSSIER_TEMP/echantillons.tsv"

    # 4c. Matrice d'expression : bloc entre les balises, sans guillemets,
    #     sans lignes vides ni sondes de controle Affymetrix (AFFX-...)
    zcat "$serie" \
        | sed -n '/^!series_matrix_table_begin/,/^!series_matrix_table_end/p' \
        | grep -v '^!' \
        | tr -d '"\r' \
        | grep -v '^AFFX-' \
        | awk -F'\t' 'NF > 1' \
        > "$DOSSIER_TEMP/expression.tsv"

    # 4d. Annotation des sondes : ID <tab> symbole du gene (colonne trouvee par son nom)
    zcat "$RAW/$FICHIER_ANNOT" \
        | sed -n '/^!platform_table_begin/,/^!platform_table_end/p' \
        | grep -v '^!' \
        | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "Gene symbol") c = i;
                                 print "sonde\tgene"; next }
                      c && $c != "" { print $1 "\t" $c }' \
        > "$DOSSIER_TEMP/annotation.tsv"

    # 4e. Effectifs par type d'echantillon, calcules en shell (controle croise
    #     avec le comptage Python)
    cut -f2 "$DOSSIER_TEMP/echantillons.tsv" \
        | tail -n +2 \
        | tr '[:upper:]' '[:lower:]' \
        | sed -E -e 's/.*normal.*skin.*/peau_normale/' \
                 -e 's/.*metasta.*/metastase/' \
                 -e '/^(peau_normale|metastase)$/!s/.*/melanome_primitif/' \
        | sort | uniq -c \
        | awk '{ printf "%s\t%s\n", $2, $1 }' \
        > "$DOSSIER_TEMP/effectifs_shell.tsv"

    local f
    for f in inventaire_cel.txt echantillons.tsv expression.tsv annotation.tsv; do
        verifier_fichier "$DOSSIER_TEMP/$f"
        mv -f "$DOSSIER_TEMP/$f" "$CLEAN/$f"
    done
    mv -f "$DOSSIER_TEMP/effectifs_shell.tsv" "$TABLES/effectifs_shell.tsv"

    log "INFO" "Echantillons : $(( $(wc -l < "$CLEAN/echantillons.tsv") - 1 ))" \
               "| sondes : $(( $(wc -l < "$CLEAN/expression.tsv") - 1 ))" \
               "| sondes annotees : $(( $(wc -l < "$CLEAN/annotation.tsv") - 1 ))"
    while IFS=$'\t' read -r groupe n; do
        log "INFO" "  effectif $groupe : $n"
    done < "$TABLES/effectifs_shell.tsv"
}

# =============================================================================
# Etape 5 - Tests automatiques du traitement
# =============================================================================
tester() {
    log "INFO" "Tests automatiques (pytest)"
    "$PYTHON" -m pytest -q "$RACINE/tests" 2>&1 | tee -a "$LOG_FICHIER"
}

# =============================================================================
# Etape 6 - Analyse statistique et recherche du motif
# =============================================================================
analyser() {
    log "INFO" "Analyse statistique et recherche du motif"
    "$PYTHON" "$RACINE/scripts/analyse.py" \
        --expression "$CLEAN/expression.tsv" \
        --echantillons "$CLEAN/echantillons.tsv" \
        --annotation "$CLEAN/annotation.tsv" \
        --sortie "$TABLES" 2>&1 | tee -a "$LOG_FICHIER"
}

# =============================================================================
# Etape 7 - Figures
# =============================================================================
figures() {
    log "INFO" "Generation des figures"
    "$PYTHON" "$RACINE/scripts/figures.py" \
        --expression "$CLEAN/expression.tsv" \
        --echantillons "$CLEAN/echantillons.tsv" \
        --tables "$TABLES" \
        --sortie "$FIGURES" 2>&1 | tee -a "$LOG_FICHIER"
}

# =============================================================================
# Etape 8 - Sommes de controle des resultats et archive datee
# =============================================================================
archiver() {
    local horodatage archive
    ( cd "$DOSSIER_RESULTATS" && find tables figures -type f | sort | xargs sha256sum ) \
        > "$DOSSIER_RESULTATS/resultats.sha256"
    log "INFO" "Sommes des resultats : $DOSSIER_RESULTATS/resultats.sha256"

    horodatage="$(date '+%Y%m%d_%H%M%S')"
    archive="$ARCHIVES/resultats_${ACCESSION}_${horodatage}.tar.gz"
    tar -czf "$archive" -C "$DOSSIER_RESULTATS" tables figures resultats.sha256
    tar -tzf "$archive" > /dev/null || erreur "Archive illisible : $archive" 1
    log "INFO" "Archive des resultats : $archive ($(du -h "$archive" | cut -f1))"
}

# =============================================================================
# Programme principal
# =============================================================================
preparer
preparer_python
acquerir
verifier_donnees
nettoyer_donnees
tester
analyser
figures
archiver
