"""analyse.py - Analyse statistique et recherche du motif (GSE15605, melanome).

Question : quelles sondes (genes) distinguent
  (1) le melanome (primitif + metastase) de la peau normale ;
  (2) la metastase du melanome primitif (progression tumorale) ?

Motif recherche : une sonde est un "biomarqueur" si
    p-value ajustee (Benjamini-Hochberg) < ALPHA      (defaut 0.05)
    ET |log2 fold change| >= log2(FC_MIN)             (defaut FC 1.5)
Test : t de Welch (variances inegales) sur les valeurs log2.

Entrees  (produites par run.sh) : expression.tsv, echantillons.tsv, annotation.tsv
Sorties  (dossier --sortie)     : effectifs_groupes.csv,
                                  de_melanome_vs_normale.csv,
                                  de_metastase_vs_primitif.csv,
                                  motif_biomarqueurs.csv, resume.json
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

NORMALE = "peau_normale"
PRIMITIF = "melanome_primitif"
METASTASE = "metastase"

# Effectifs annonces par GEO pour GSE15605 (controle de coherence)
EFFECTIFS_ATTENDUS = {NORMALE: 16, PRIMITIF: 46, METASTASE: 12}

COMPARAISONS = {
    # nom : (groupe(s) teste(s), groupe(s) de reference)
    "melanome_vs_normale": ([PRIMITIF, METASTASE], [NORMALE]),
    "metastase_vs_primitif": ([METASTASE], [PRIMITIF]),
}


# --- Chargement --------------------------------------------------------------

def charger_expression(chemin: Path) -> pd.DataFrame:
    """Matrice sondes x echantillons (valeurs numeriques)."""
    expr = pd.read_csv(chemin, sep="\t", index_col=0)
    expr = expr.apply(pd.to_numeric, errors="coerce")
    expr.index = expr.index.astype(str)
    return expr


def classer_titre(titre: str) -> str:
    """Meme regle que le comptage shell de run.sh (etape 4e)."""
    t = str(titre).lower()
    if re.search(r"normal.*skin", t):
        return NORMALE
    if "metasta" in t:
        return METASTASE
    return PRIMITIF


def charger_groupes(chemin: Path) -> pd.Series:
    """Serie index = GSM, valeur = groupe."""
    ech = pd.read_csv(chemin, sep="\t", dtype=str)
    return pd.Series(ech["titre"].map(classer_titre).to_numpy(),
                     index=ech["gsm"], name="groupe")


def charger_annotation(chemin: Path | None) -> pd.Series:
    """Serie index = sonde, valeur = symbole du gene (vide si absent)."""
    if chemin is None or not chemin.exists():
        return pd.Series(dtype=str)
    annot = pd.read_csv(chemin, sep="\t", dtype=str).dropna()
    return annot.drop_duplicates("sonde").set_index("sonde")["gene"]


# --- Statistiques ------------------------------------------------------------

def en_log2(expr: pd.DataFrame) -> pd.DataFrame:
    """Passe en log2 si les valeurs sont brutes (MAS5 : max >> 100).

    Meme regle que GEO2R : les valeurs < 1 sont ramenees a 1 avant log2.
    """
    if np.nanmax(expr.to_numpy()) > 100:
        return np.log2(expr.clip(lower=1))
    return expr


def correction_bh(p: np.ndarray) -> np.ndarray:
    """Correction de Benjamini-Hochberg (taux de fausses decouvertes)."""
    p = np.asarray(p, dtype=float)
    q = np.ones_like(p)
    ok = np.isfinite(p)
    n = int(ok.sum())
    if n == 0:
        return q
    pv = p[ok]
    ordre = np.argsort(pv)
    q_tri = pv[ordre] * n / np.arange(1, n + 1)
    q_tri = np.minimum.accumulate(q_tri[::-1])[::-1]   # monotonie
    q_ok = np.empty(n)
    q_ok[ordre] = np.clip(q_tri, 0, 1)
    q[ok] = q_ok
    return q


def expression_differentielle(expr: pd.DataFrame, groupes: pd.Series,
                              testes: list[str], reference: list[str],
                              alpha: float, fc_min: float) -> pd.DataFrame:
    """Test t de Welch sonde par sonde + BH + application du motif."""
    a = expr.loc[:, groupes[groupes.isin(testes)].index]
    b = expr.loc[:, groupes[groupes.isin(reference)].index]
    if a.shape[1] < 2 or b.shape[1] < 2:
        raise ValueError(f"Effectifs insuffisants : {testes}={a.shape[1]}, "
                         f"{reference}={b.shape[1]} (minimum 2 par groupe)")
    t, p = stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    res = pd.DataFrame({
        "moyenne_teste": a.mean(axis=1),
        "moyenne_reference": b.mean(axis=1),
        "log2fc": a.mean(axis=1) - b.mean(axis=1),
        "t": np.asarray(t, dtype=float),
        "p_valeur": np.asarray(p, dtype=float),
    }, index=expr.index)
    res["p_ajustee"] = correction_bh(res["p_valeur"].to_numpy())
    res["motif"] = (res["p_ajustee"] < alpha) & (res["log2fc"].abs() >= np.log2(fc_min))
    res["sens"] = np.where(res["log2fc"] > 0, "sur-exprime", "sous-exprime")
    res.index.name = "sonde"
    return res.sort_values("p_ajustee")


# --- Programme principal -----------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Expression differentielle et recherche du motif (GSE15605).")
    parser.add_argument("--expression", required=True, type=Path,
                        help="matrice sondes x echantillons (TSV)")
    parser.add_argument("--echantillons", required=True, type=Path,
                        help="table gsm / titre (TSV)")
    parser.add_argument("--annotation", type=Path, default=None,
                        help="table sonde / gene (TSV, optionnelle)")
    parser.add_argument("--sortie", required=True, type=Path,
                        help="dossier des tableaux de resultats")
    parser.add_argument("--alpha", type=float, default=0.05,
                        help="seuil sur la p-value ajustee (defaut 0.05)")
    parser.add_argument("--fc-min", type=float, default=1.5,
                        help="fold change minimal (defaut 1.5)")
    args = parser.parse_args(argv)

    for chemin in (args.expression, args.echantillons):
        if not chemin.is_file():
            print(f"ERREUR : fichier manquant : {chemin}", file=sys.stderr)
            return 2
    args.sortie.mkdir(parents=True, exist_ok=True)

    expr = en_log2(charger_expression(args.expression))
    groupes = charger_groupes(args.echantillons).reindex(expr.columns)
    if groupes.isna().any():
        print("ERREUR : echantillons sans titre dans echantillons.tsv", file=sys.stderr)
        return 1
    genes = charger_annotation(args.annotation)
    expr = expr.dropna()
    print(f"Matrice : {expr.shape[0]} sondes x {expr.shape[1]} echantillons (log2)")

    # 1. Effectifs
    effectifs = groupes.value_counts().rename_axis("groupe").rename("n")
    effectifs.to_csv(args.sortie / "effectifs_groupes.csv")
    for g, n in effectifs.items():
        attendu = EFFECTIFS_ATTENDUS.get(g)
        note = "" if attendu in (None, n) else f"  (ATTENTION : GEO annonce {attendu})"
        print(f"  {g:18s} {n:3d}{note}")

    # 2. Comparaisons + motif
    resume: dict = {
        "jeu_de_donnees": "GEO GSE15605 (Affymetrix HG-U133 Plus 2.0, GPL570)",
        "motif": {"p_ajustee_max": args.alpha, "fold_change_min": args.fc_min,
                  "test": "t de Welch + Benjamini-Hochberg"},
        "n_sondes": int(expr.shape[0]),
        "effectifs": {str(k): int(v) for k, v in effectifs.items()},
        "comparaisons": {},
    }
    toutes_motif = []
    for nom, (testes, reference) in COMPARAISONS.items():
        res = expression_differentielle(expr, groupes, testes, reference,
                                        args.alpha, args.fc_min)
        res.insert(0, "gene", genes.reindex(res.index).fillna("").to_numpy())
        res.to_csv(args.sortie / f"de_{nom}.csv", float_format="%.6g")
        motif = res[res["motif"]]
        toutes_motif.append(motif.assign(comparaison=nom))
        top = motif.head(10).reset_index()[["sonde", "gene", "log2fc", "p_ajustee"]]
        resume["comparaisons"][nom] = {
            "groupes_testes": testes,
            "groupes_reference": reference,
            "n_motif": int(len(motif)),
            "n_sur_exprimees": int((motif["log2fc"] > 0).sum()),
            "n_sous_exprimees": int((motif["log2fc"] < 0).sum()),
            "top10": top.to_dict(orient="records"),
        }
        print(f"{nom} : {len(motif)} sondes correspondent au motif "
              f"({(motif['log2fc'] > 0).sum()} sur, {(motif['log2fc'] < 0).sum()} sous)")

    pd.concat(toutes_motif).to_csv(args.sortie / "motif_biomarqueurs.csv",
                                   float_format="%.6g")
    (args.sortie / "resume.json").write_text(
        json.dumps(resume, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Resultats ecrits dans {args.sortie}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
