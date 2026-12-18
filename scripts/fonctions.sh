#!/usr/bin/env bash
# =============================================================================
# fonctions.sh - Fonctions reutilisees par run.sh
#
# Ce fichier n'est pas lance directement : run.sh le charge avec
#     source scripts/fonctions.sh
# Variable attendue (definie par run.sh) :
#     LOG_FICHIER  chemin du journal horodate dans logs/
# =============================================================================

# -----------------------------------------------------------------------------
# log NIVEAU MESSAGE...
#   Ecrit "[2026-11-24 07:10:00] [INFO] message" a l'ecran ET dans le journal.
#   Les erreurs vont sur la sortie d'erreur (>&2).
# -----------------------------------------------------------------------------
log() {
    local niveau="$1"
    shift
    local ligne
    ligne="[$(date '+%Y-%m-%d %H:%M:%S')] [$niveau] $*"
    if [ "$niveau" = "ERREUR" ]; then
        echo "$ligne" >&2
    else
        echo "$ligne"
    fi
    if [ -n "${LOG_FICHIER:-}" ]; then
        echo "$ligne" >> "$LOG_FICHIER"
    fi
}

# -----------------------------------------------------------------------------
# erreur MESSAGE [CODE]
#   Affiche un message clair et arrete le script avec un code non nul.
# -----------------------------------------------------------------------------
erreur() {
    log "ERREUR" "$1"
    exit "${2:-1}"
}

# -----------------------------------------------------------------------------
# verifier_fichier CHEMIN
#   Arrete le pipeline (code 2) si le fichier n'existe pas ou est vide.
# -----------------------------------------------------------------------------
verifier_fichier() {
    if [ ! -s "$1" ]; then
        erreur "Fichier manquant ou vide : $1" 2
    fi
}

# -----------------------------------------------------------------------------
# verifier_commande NOM...
#   Arrete le pipeline (code 3) si un outil necessaire n'est pas installe.
# -----------------------------------------------------------------------------
verifier_commande() {
    local cmd
    for cmd in "$@"; do
        if ! command -v "$cmd" > /dev/null 2>&1; then
            erreur "Outil introuvable : $cmd (installez-le, voir README.md)" 3
        fi
    done
}

# -----------------------------------------------------------------------------
# telecharger URL DESTINATION
#   Telecharge dans le dossier temporaire puis deplace le fichier complet.
#   Ainsi un telechargement interrompu ne laisse jamais de fichier a moitie
#   ecrit dans data/raw/ (le trap supprime le dossier temporaire).
# -----------------------------------------------------------------------------
telecharger() {
    local url="$1" destination="$2"
    local partiel
    partiel="$DOSSIER_TEMP/$(basename "$destination").part"
    log "INFO" "Telechargement : $url"
    if ! curl -fSL -A "Mozilla/5.0" --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 \
            -o "$partiel" "$url"; then
        erreur "Echec du telechargement : $url (verifiez la connexion)" 4
    fi
    mv "$partiel" "$destination"
    log "INFO" "Enregistre : $destination ($(du -h "$destination" | cut -f1))"
}

# -----------------------------------------------------------------------------
# verifier_somme FICHIER
#   Verifie le fichier avec sa somme SHA-256 de reference (checksums/).
#   - reference absente : elle est calculee et enregistree (1re execution) ;
#   - reference presente : sha256sum -c compare, et arrete (code 5) si
#     la somme differe (fichier corrompu ou modifie).
# -----------------------------------------------------------------------------
verifier_somme() {
    local fichier="$1"
    local nom reference
    nom="$(basename "$fichier")"
    reference="$DOSSIER_CHECKSUMS/$nom.sha256"
    if [ ! -f "$reference" ]; then
        ( cd "$(dirname "$fichier")" && sha256sum "$nom" ) > "$reference"
        log "INFO" "Somme de reference creee : $reference"
    fi
    if ( cd "$(dirname "$fichier")" && sha256sum --quiet -c "$reference" ); then
        log "INFO" "Integrite SHA-256 OK : $nom"
    else
        erreur "Somme SHA-256 differente pour $nom : fichier corrompu. Relancez avec -f pour le retelecharger." 5
    fi
}

# -----------------------------------------------------------------------------
# proteger FICHIER...
#   Retire le droit d'ecriture a tout le monde (chmod 444 = r--r--r--).
# -----------------------------------------------------------------------------
proteger() {
    chmod 444 "$@"
    log "INFO" "Lecture seule : $*"
}
