"""Tests automatiques du traitement (lances par run.sh, etape 5).

Les tests utilisent de petites donnees synthetiques dont on connait la
reponse : ils ne dependent ni du reseau ni du vrai jeu de donnees.
"""

import json

import numpy as np
import pandas as pd
import pytest

import analyse
import figures


# --- Donnees synthetiques ----------------------------------------------------

def fabriquer_donnees(dossier, n_sondes=200, graine=0):
    """4 peaux normales, 6 primitifs, 4 metastases.

    SONDE_UP est 8x plus exprimee dans le melanome (motif attendu),
    SONDE_META 4x plus exprimee dans les metastases seulement.
    """
    rng = np.random.default_rng(graine)
    titres = (["Normal_skin N%d" % i for i in range(4)]
              + ["Primary melanoma P%d" % i for i in range(6)]
              + ["Melanoma metastasis M%d" % i for i in range(4)])
    gsm = ["GSM%03d" % i for i in range(len(titres))]
    valeurs = rng.normal(500, 50, size=(n_sondes, len(gsm)))   # echelle MAS5 (brute)
    sondes = ["sonde_%d" % i for i in range(n_sondes)]
    sondes[0], sondes[1] = "SONDE_UP", "SONDE_META"
    valeurs[0, 4:] *= 8
    valeurs[1, 10:] *= 4
    expr = pd.DataFrame(valeurs, index=pd.Index(sondes, name="ID_REF"), columns=gsm)
    expr.to_csv(dossier / "expression.tsv", sep="\t")
    pd.DataFrame({"gsm": gsm, "titre": titres}).to_csv(
        dossier / "echantillons.tsv", sep="\t", index=False)
    pd.DataFrame({"sonde": ["SONDE_UP", "SONDE_META"], "gene": ["GENE_A", "GENE_B"]}).to_csv(
        dossier / "annotation.tsv", sep="\t", index=False)
    return dossier


# --- Tests unitaires ---------------------------------------------------------

@pytest.mark.parametrize("titre, attendu", [
    ("Normal_skin N118", analyse.NORMALE),
    ("normal skin 12", analyse.NORMALE),
    ("Melanoma metastasis M3", analyse.METASTASE),
    ("Primary melanoma P7", analyse.PRIMITIF),
])
def test_classer_titre(titre, attendu):
    assert analyse.classer_titre(titre) == attendu


def test_correction_bh_valeurs_connues():
    # Exemple calcule a la main : p * n / rang, puis minimum cumule par la fin
    p = np.array([0.01, 0.04, 0.03, 0.005])
    q = analyse.correction_bh(p)
    assert np.allclose(q, [0.02, 0.04, 0.04, 0.02])


def test_correction_bh_nan_et_bornes():
    q = analyse.correction_bh(np.array([np.nan, 0.5, 0.9]))
    assert q[0] == 1.0 and np.all((q >= 0) & (q <= 1))


def test_en_log2_seulement_si_brut():
    brut = pd.DataFrame([[1024.0, 0.5]])
    assert analyse.en_log2(brut).iloc[0, 0] == 10        # log2(1024)
    assert analyse.en_log2(brut).iloc[0, 1] == 0         # 0.5 ramene a 1 -> 0
    deja_log = pd.DataFrame([[8.0, 12.0]])
    assert analyse.en_log2(deja_log).equals(deja_log)


def test_motif_retrouve_la_sonde_plantee(tmp_path):
    d = fabriquer_donnees(tmp_path)
    expr = analyse.en_log2(analyse.charger_expression(d / "expression.tsv"))
    groupes = analyse.charger_groupes(d / "echantillons.tsv").reindex(expr.columns)
    res = analyse.expression_differentielle(
        expr, groupes, [analyse.PRIMITIF, analyse.METASTASE], [analyse.NORMALE], 0.05, 1.5)
    assert res.index[0] == "SONDE_UP"
    assert res.loc["SONDE_UP", "motif"]
    assert res.loc["SONDE_UP", "log2fc"] == pytest.approx(3, abs=0.3)   # 8x = 2^3
    assert res["motif"].sum() <= 3                       # pas de faux positifs en masse


def test_effectifs_insuffisants():
    expr = pd.DataFrame(np.ones((3, 3)), columns=["a", "b", "c"])
    groupes = pd.Series([analyse.NORMALE, analyse.PRIMITIF, analyse.PRIMITIF],
                        index=["a", "b", "c"])
    with pytest.raises(ValueError):
        analyse.expression_differentielle(expr, groupes, [analyse.PRIMITIF],
                                          [analyse.NORMALE], 0.05, 1.5)


# --- Tests d'integration (scripts complets) ----------------------------------

def test_analyse_complete(tmp_path):
    d = fabriquer_donnees(tmp_path)
    sortie = tmp_path / "tables"
    code = analyse.main(["--expression", str(d / "expression.tsv"),
                         "--echantillons", str(d / "echantillons.tsv"),
                         "--annotation", str(d / "annotation.tsv"),
                         "--sortie", str(sortie)])
    assert code == 0
    resume = json.loads((sortie / "resume.json").read_text(encoding="utf-8"))
    assert resume["effectifs"] == {"melanome_primitif": 6, "peau_normale": 4, "metastase": 4}
    assert resume["comparaisons"]["melanome_vs_normale"]["top10"][0]["gene"] == "GENE_A"
    assert "SONDE_META" in resume["comparaisons"]["metastase_vs_primitif"]["top10"][0]["sonde"]
    motif = pd.read_csv(sortie / "motif_biomarqueurs.csv")
    assert {"sonde", "gene", "p_ajustee", "comparaison"} <= set(motif.columns)

    figs = tmp_path / "figures"
    assert figures.main(["--expression", str(d / "expression.tsv"),
                         "--echantillons", str(d / "echantillons.tsv"),
                         "--tables", str(sortie), "--sortie", str(figs)]) == 0
    assert len(list(figs.glob("*.png"))) == 4


def test_fichier_manquant_code_2(tmp_path, capsys):
    code = analyse.main(["--expression", str(tmp_path / "absent.tsv"),
                         "--echantillons", str(tmp_path / "absent2.tsv"),
                         "--sortie", str(tmp_path)])
    assert code == 2
    assert "fichier manquant" in capsys.readouterr().err
