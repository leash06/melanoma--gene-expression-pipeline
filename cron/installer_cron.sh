#!/usr/bin/env bash
# =============================================================================
# installer_cron.sh - Planifie l'execution automatique de run.sh avec cron.
#
# Usage : ./cron/installer_cron.sh [-p "PERIODE CRON"] [-s] [-h]
#   -p   periode au format cron (defaut : "0 3 * * 1" = chaque lundi a 03h00)
#   -s   supprimer la tache planifiee
#   -h   aide
#
# La ligne installee ressemble a :
#   0 3 * * 1 cd /home/ash/projet_melanome && ./run.sh >> logs/cron.log 2>&1 # pipeline_melanome
# Le commentaire "# pipeline_melanome" est A LA FIN : il sert de marqueur pour
# retrouver la ligne sans empecher la commande de s'executer.
# =============================================================================
set -euo pipefail

PROJET="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MARQUEUR="# pipeline_melanome"
PERIODE="0 3 * * 1"
SUPPRIMER=0

while getopts ":p:sh" opt; do
    case "$opt" in
        p) PERIODE="$OPTARG" ;;
        s) SUPPRIMER=1 ;;
        h) sed -n '2,15p' "$0"; exit 0 ;;
        :) echo "Erreur : -$OPTARG demande un argument." >&2; exit 1 ;;
        \?) echo "Erreur : option inconnue -$OPTARG" >&2; exit 1 ;;
    esac
done

command -v crontab > /dev/null 2>&1 || {
    echo "Erreur : crontab absent (sudo apt install cron)." >&2
    exit 3
}

# Taches existantes, sans l'ancienne ligne du pipeline (|| true : crontab vide)
anciennes="$(crontab -l 2>/dev/null | grep -v -F "$MARQUEUR" || true)"

if [ "$SUPPRIMER" -eq 1 ]; then
    printf '%s\n' "$anciennes" | sed '/^$/d' | crontab -
    echo "Tache planifiee supprimee."
    exit 0
fi

ligne="$PERIODE cd $PROJET && ./run.sh >> logs/cron.log 2>&1 $MARQUEUR"
printf '%s\n%s\n' "$anciennes" "$ligne" | sed '/^$/d' | crontab -
echo "Tache planifiee installee :"
crontab -l | grep -F "$MARQUEUR"
