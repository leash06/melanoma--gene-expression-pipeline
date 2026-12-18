"""figures.py - Figures du pipeline GSE15605 (PNG).

Produit dans --sortie :
  volcano_melanome_vs_normale.png    log2FC vs -log10(p ajustee), motif en rouge
  volcano_metastase_vs_primitif.png  idem pour la progression
  acp_echantillons.png               ACP des echantillons coloree par groupe
  top_biomarqueurs.png               expression des 6 meilleures sondes du motif
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")          # pas d'ecran necessaire (cron, serveur)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyse import (METASTASE, NORMALE, PRIMITIF, charger_expression,
                     charger_groupes, en_log2)

COULEURS = {NORMALE: "#2c7bb6", PRIMITIF: "#fdae61", METASTASE: "#d7191c"}
ORDRE = [NORMALE, PRIMITIF, METASTASE]


def volcano(de: pd.DataFrame, titre: str, destination: Path) -> None:
    x = de["log2fc"].to_numpy(float)
    y = -np.log10(np.clip(de["p_ajustee"].to_numpy(float), 1e-300, None))
    motif = de["motif"].to_numpy(bool)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(x[~motif], y[~motif], s=4, color="#bdbdbd", label="hors motif")
    ax.scatter(x[motif], y[motif], s=6, color="#cb181d",
               label=f"motif ({motif.sum()} sondes)")
    ax.axhline(-np.log10(0.05), color="black", ls="--", lw=0.8)
    for v in (-np.log2(1.5), np.log2(1.5)):
        ax.axvline(v, color="black", ls=":", lw=0.8)
    for sonde, ligne in de[de["motif"]].head(8).iterrows():
        etiquette = ligne["gene"] if isinstance(ligne["gene"], str) and ligne["gene"] else sonde
        ax.annotate(etiquette, (ligne["log2fc"], -np.log10(max(ligne["p_ajustee"], 1e-300))),
                    fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(p-value ajustee BH)")
    ax.set_title(titre)
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(destination, dpi=150)
    plt.close(fig)


def acp(expr: pd.DataFrame, groupes: pd.Series, destination: Path) -> None:
    """ACP par decomposition en valeurs singulieres (1000 sondes les plus variables)."""
    variables = expr.loc[expr.var(axis=1).nlargest(1000).index]
    x = variables.T.to_numpy(float)
    x = x - x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    coord = u[:, :2] * s[:2]
    part = s ** 2 / (s ** 2).sum() * 100
    fig, ax = plt.subplots(figsize=(7, 6))
    for g in ORDRE:
        masque = (groupes.loc[variables.columns] == g).to_numpy()
        if masque.any():
            ax.scatter(coord[masque, 0], coord[masque, 1], s=40, color=COULEURS[g],
                       label=f"{g} (n={masque.sum()})", edgecolors="white")
    ax.set_xlabel(f"CP1 ({part[0]:.1f} %)")
    ax.set_ylabel(f"CP2 ({part[1]:.1f} %)")
    ax.set_title("ACP des echantillons - GSE15605")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(destination, dpi=150)
    plt.close(fig)


def top_biomarqueurs(expr: pd.DataFrame, groupes: pd.Series, de: pd.DataFrame,
                     destination: Path, n: int = 6) -> None:
    top = de[de["motif"]].head(n)
    if top.empty:
        top = de.head(n)
    fig, axes = plt.subplots(2, 3, figsize=(11, 7))
    for ax, (sonde, ligne) in zip(axes.flat, top.iterrows()):
        donnees = [expr.loc[sonde, groupes[groupes == g].index].to_numpy(float) for g in ORDRE]
        boites = ax.boxplot(donnees, patch_artist=True)
        for boite, g in zip(boites["boxes"], ORDRE):
            boite.set_facecolor(COULEURS[g])
        ax.set_xticks([1, 2, 3], ["normale", "primitif", "metastase"], fontsize=8)
        nom = ligne["gene"] if isinstance(ligne["gene"], str) and ligne["gene"] else ""
        ax.set_title(f"{nom} ({sonde})" if nom else sonde, fontsize=9)
        ax.set_ylabel("expression (log2)", fontsize=8)
    for ax in list(axes.flat)[len(top):]:
        ax.axis("off")
    fig.suptitle("Meilleurs biomarqueurs : melanome vs peau normale")
    fig.tight_layout()
    fig.savefig(destination, dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Figures du pipeline GSE15605.")
    parser.add_argument("--expression", required=True, type=Path)
    parser.add_argument("--echantillons", required=True, type=Path)
    parser.add_argument("--tables", required=True, type=Path,
                        help="dossier contenant les CSV de analyse.py")
    parser.add_argument("--sortie", required=True, type=Path,
                        help="dossier des figures PNG")
    args = parser.parse_args(argv)

    fichiers = [args.expression, args.echantillons,
                args.tables / "de_melanome_vs_normale.csv",
                args.tables / "de_metastase_vs_primitif.csv"]
    for chemin in fichiers:
        if not chemin.is_file():
            print(f"ERREUR : fichier manquant : {chemin}", file=sys.stderr)
            return 2
    args.sortie.mkdir(parents=True, exist_ok=True)

    expr = en_log2(charger_expression(args.expression)).dropna()
    groupes = charger_groupes(args.echantillons).reindex(expr.columns)
    de_mn = pd.read_csv(fichiers[2], index_col=0, keep_default_na=False,
                        na_values=[""], dtype={"gene": str})
    de_mp = pd.read_csv(fichiers[3], index_col=0, keep_default_na=False,
                        na_values=[""], dtype={"gene": str})
    for de in (de_mn, de_mp):
        de["gene"] = de["gene"].fillna("")
        de["motif"] = de["motif"].astype(str) == "True"

    volcano(de_mn, "Melanome vs peau normale", args.sortie / "volcano_melanome_vs_normale.png")
    volcano(de_mp, "Metastase vs melanome primitif",
            args.sortie / "volcano_metastase_vs_primitif.png")
    acp(expr, groupes, args.sortie / "acp_echantillons.png")
    top_biomarqueurs(expr, groupes, de_mn, args.sortie / "top_biomarqueurs.png")
    print(f"4 figures ecrites dans {args.sortie}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
