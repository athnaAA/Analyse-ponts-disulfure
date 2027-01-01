# Analyse des ponts disulfures dans les structures PDB

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/athnaAA/Analyse-ponts-disulfure/blob/main/projet.ipynb)

Outil Python et notebook interactif pour étudier les ponts disulfures de protéines enregistrées dans la PDB (*Protein Data Bank*).

À partir d'un identifiant PDB, d'un nom de molécule ou d'un fichier `.pdb` local, le programme récupère la structure, lit sa fiche d'identité, extrait les ponts disulfures, recalcule les distances entre atomes de soufre (SG–SG) et affiche une vue 3D. Il permet aussi de comparer plusieurs toxines entre elles.

## Fonctionnalités

- **Chargement simple** : identifiant PDB (ex. `1MII`), nom de molécule (ex. `insulin`, `conotoxin`) ou fichier `.pdb` local.
- **Fiche d'identité** : titre, organisme, méthode expérimentale, résolution, date de dépôt.
- **Ponts disulfures** : extraction des lignes `SSBOND` du fichier PDB (ponts intra- et inter-chaînes).
- **Vérification des distances** : calcul de la distance SG–SG de chaque pont et comparaison avec l'intervalle attendu (1,9 à 2,2 Å).
- **Vue 3D interactive** avec py3Dmol : cystéines libres en jaune, cystéines engagées dans un pont en orange, ponts en rouge.
- **Analyse comparative** : tableau récapitulatif (chaînes, résidus, ponts intra et inter), export `resultats.csv` et graphique du nombre de ponts en fonction de la taille.
- **Recherche RCSB** par mot-clé pour trouver des structures avec au moins un pont disulfure et enrichir la liste comparative.

## Utilisation

### Google Colab

Cliquez sur le badge **Open in Colab** en haut de cette page, puis exécutez toutes les cellules dans l'ordre. Le notebook télécharge automatiquement `projet.py` et `liste_pdb.txt` depuis ce dépôt.

### Jupyter (en local)

```bash
git clone https://github.com/athnaAA/Analyse-ponts-disulfure
cd Analyse-ponts-disulfure
pip install -r requirements.txt
jupyter notebook projet.ipynb
```

Exécutez toutes les cellules dans l'ordre, puis utilisez les panneaux :

1. **Analyser une structure** : saisissez un identifiant PDB, un nom de molécule ou le chemin d'un fichier `.pdb`.
2. **Analyse comparative** : ajoutez des identifiants, lancez l'analyse et consultez le tableau, le fichier CSV et le graphique.

Le code des cellules est masqué par défaut pour garder une interface lisible. Pour l'afficher : menu *View ▸ Show Hidden Inputs* (JupyterLab / Jupyter Notebook 7) ou flèche du formulaire (Google Colab).

## Fichiers du dépôt

| Fichier | Rôle |
|---|---|
| `projet.ipynb` | Interface interactive (notebook) |
| `projet.py` | Code du projet, organisé en 7 parties |
| `liste_pdb.txt` | Liste des 14 toxines pour l'analyse comparative |
| `requirements.txt` | Dépendances Python (`matplotlib`, `ipywidgets`, `py3Dmol`) |

## Limites

- Seul le format `.pdb` est pris en charge (le format mmCIF `.cif` n'est pas lu).
- Une connexion Internet est nécessaire pour télécharger les structures et interroger le site RCSB.
- Pour les structures NMR, seul le premier modèle est analysé.

## Technologies

Python 3, Jupyter Notebook, ipywidgets, py3Dmol, matplotlib. Les données proviennent de RCSB PDB ; aucune clé API n'est nécessaire.
