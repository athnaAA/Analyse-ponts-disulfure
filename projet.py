# Projet : étude des ponts disulfures dans les structures PDB
#
# Organisation du fichier :
#   - chaque PARTIE regroupe les fonctions d'une même étape du projet ;
#   - une fonction peut appeler des fonctions d'autres parties (indiqué dans « Utilise ») ;
#   - chaque fonction commence par un commentaire standard :
#       But        : ce que fait la fonction
#       Entrée(s)  : nature et format des données attendues
#       Sortie(s)  : nature et format du résultat renvoyé
#       Utilise    : fonctions d'autres parties appelées

import csv
import json
import math
import os
import re
import urllib.error
import urllib.request


# PARTIE 1 : vérification de l'identifiant et récupération du fichier PDB

URL_PDB = "https://files.rcsb.org/download/"


# But : vérifier qu'un identifiant PDB est valide (1 chiffre de 1 à 9, puis 3 lettres ou chiffres).
# Entrée(s) : id_pdb (str) - identifiant PDB à tester.
# Sortie(s) : bool - True si l'identifiant est valide, False sinon.
# Utilise : rien (partie 1)

def id_valide(id_pdb):
    return isinstance(id_pdb, str) and re.match(r"^[1-9][A-Za-z0-9]{3}$", id_pdb) is not None


# But : télécharger le fichier .pdb d'une structure (sans le re-télécharger s'il existe déjà).
# Entrée(s) : id_pdb (str) - identifiant PDB valide.
# Sortie(s) : str ou None - chemin du fichier .pdb, ou None si le téléchargement échoue.
# Utilise : id_valide (partie 1)

def telecharger_pdb(id_pdb):
    if not isinstance(id_pdb, str) or not id_valide(id_pdb.strip()):
        print("Identifiant PDB invalide :", id_pdb)
        return None

    id_pdb = id_pdb.strip().upper()  # 6tav et 6TAV désignent la même structure
    fichier = id_pdb + ".pdb"

    if os.path.isfile(fichier):
        print("Le fichier PDB existe déjà :", fichier)
        return fichier

    try:
        urllib.request.urlretrieve(URL_PDB + fichier, fichier)
    except urllib.error.HTTPError as erreur:
        if os.path.exists(fichier):  # on ne garde pas un fichier à moitié téléchargé
            os.remove(fichier)
        if erreur.code == 404:
            print("Structure introuvable sur le site RCSB : identifiant inconnu ou structure disponible seulement au format mmCIF.")
        else:
            print("Erreur HTTP lors du téléchargement (code", erreur.code, ").")
        return None
    except urllib.error.URLError:
        if os.path.exists(fichier):
            os.remove(fichier)
        print("Pas de connexion Internet : impossible de télécharger la structure.")
        return None
    except OSError:
        if os.path.exists(fichier):
            os.remove(fichier)
        print("Erreur lors de l'enregistrement du fichier PDB.")
        return None

    print("Le fichier PDB a été téléchargé avec succès :", fichier)
    return fichier


# But : accepter un fichier local ou un identifiant PDB et renvoyer le chemin du fichier.
# Entrée(s) : entree (str) - chemin d'un fichier .pdb local ou identifiant PDB.
# Sortie(s) : str ou None - chemin du fichier .pdb, ou None si l'entrée est invalide ou introuvable.
# Utilise : id_valide et telecharger_pdb (partie 1)

def obtenir_fichier(entree):
    if not isinstance(entree, str) or entree.strip() == "":
        print("Aucune entrée fournie : donnez un identifiant PDB ou le chemin d'un fichier .pdb.")
        return None

    entree = entree.strip().strip('"').strip("'")  # enlève les espaces et les guillemets éventuels

    if os.path.isfile(entree):  # fichier local
        if entree.lower().endswith(".cif"):
            print("Le format mmCIF n'est pas pris en charge : utilisez un fichier .pdb.")
            return None
        return entree

    if id_valide(entree):  # identifiant PDB
        return telecharger_pdb(entree)

    # l'entrée ressemble à un chemin de fichier mais le fichier n'existe pas
    if entree.lower().endswith((".pdb", ".ent", ".cif")) or "/" in entree or "\\" in entree:
        if entree.lower().endswith(".cif"):
            print("Fichier introuvable :", entree, "(le format mmCIF n'est pas pris en charge)")
        else:
            print("Fichier introuvable :", entree, "- vérifiez le chemin.")
        return None

    print("Identifiant PDB invalide :", entree)
    print("Format attendu : 1 chiffre (1-9) puis 3 lettres ou chiffres, par exemple 1CRN.")
    return None


# But : lire un fichier local et renvoyer la liste de ses lignes.
# Entrée(s) : fichier (str ou None) - chemin du fichier à lire.
# Sortie(s) : list de str - lignes du fichier (liste vide si le fichier est illisible).
# Utilise : rien (partie 1)

def lire_lignes(fichier):
    if not fichier:
        return []

    try:
        with open(fichier, "r") as f:
            return f.readlines()
    except OSError:
        print("Impossible de lire le fichier :", fichier)
        return []


# PARTIE 2 : fiche d'identité de la structure

# But : extraire les informations principales d'une structure (HEADER, TITLE, SOURCE, EXPDTA, REMARK 2).
# Entrée(s) : fichier (list de str) - lignes du fichier .pdb, obtenues avec lire_lignes.
# Sortie(s) : dict - fiche d'identité : classification, date, identifiant, TITLE, SOURCE, methode, REMARK 2.
# Utilise : rien (partie 2)

def id_protein(fichier):
    fiche = {
        "classification": "",
        "date": "",
        "identifiant": "",
        "TITLE": "",
        "SOURCE": "",
        "methode": "",
        "REMARK 2": None,  # résolution : une valeur s'il y en a une, sinon None
    }
    titres, sources, methodes = [], [], []

    for ligne in fichier:
        if ligne.startswith("HEADER"):
            fiche["classification"] = ligne[10:50].strip()
            fiche["date"] = ligne[50:60].strip()
            fiche["identifiant"] = ligne[60:72].strip()

        elif ligne.startswith("TITLE"):
            # le titre peut être sur plusieurs lignes : on empile les morceaux
            titres.append(ligne[10:80].strip())

        elif ligne.startswith("SOURCE"):
            sources.append(ligne[10:80].strip())

        elif ligne.startswith("EXPDTA"):
            methodes.append(ligne[10:80].strip())

        elif ligne.startswith("REMARK   2 RESOLUTION"):
            mots = ligne.split()
            try:
                if mots[3] != "NOT":
                    fiche["REMARK 2"] = float(mots[3])
            except (IndexError, ValueError):
                pass  # on laisse la valeur à None

    # un champ écrit sur plusieurs lignes : on recolle les morceaux avec un espace
    fiche["TITLE"] = " ".join(titres)
    fiche["SOURCE"] = " ".join(sources)
    fiche["methode"] = " ".join(methodes)

    # on ne garde que l'organisme dans SOURCE
    if "ORGANISM_SCIENTIFIC:" in fiche["SOURCE"]:
        morceaux = fiche["SOURCE"].split("ORGANISM_SCIENTIFIC:")
        fiche["SOURCE"] = morceaux[1].split(";")[0].strip()

    return fiche


# PARTIE 3 : extraction des ponts disulfures (lignes SSBOND)

# expression régulière donnée dans le sujet
ER_SSBOND = r"^SSBOND\s+(\d+)\s+CYS\s+(\S)\s+(-?\d+)([A-Z]?)\s+CYS\s+(\S)\s+(-?\d+)([A-Z]?)"

# récupérer la longueur du pont avec une deuxième expression régulière
ER_LONGUEUR = r"(\d+\.\d+)\s*$"


# But : extraire tous les ponts disulfures déclarés dans les lignes SSBOND.
# Entrée(s) : lignes (list de str) - lignes du fichier .pdb, obtenues avec lire_lignes.
# Sortie(s) : list de dict - un dictionnaire par pont : numero, chaine1, position1, insertion1,
#             chaine2, position2, insertion2, type ("intra" ou "inter"), longueur (float ou None).
# Utilise : rien (partie 3)

def extraire_ponts(lignes):
    ponts = []

    for ligne in lignes:
        resultat = re.search(ER_SSBOND, ligne)
        if resultat is None:
            continue

        chaine1 = resultat.group(2)
        chaine2 = resultat.group(5)
        type_pont = "intra" if chaine1 == chaine2 else "inter"

        resultat_longueur = re.search(ER_LONGUEUR, ligne)
        longueur = float(resultat_longueur.group(1)) if resultat_longueur else None

        ponts.append({
            "numero": int(resultat.group(1)),
            "chaine1": chaine1,
            "position1": int(resultat.group(3)),
            "insertion1": resultat.group(4),
            "chaine2": chaine2,
            "position2": int(resultat.group(6)),
            "insertion2": resultat.group(7),
            "type": type_pont,
            "longueur": longueur,
        })

    return ponts


# But : afficher les ponts disulfures de façon alignée (et renvoyer le texte affiché).
# Entrée(s) : ponts (list de dict) - ponts obtenus avec extraire_ponts ;
#             nom_structure (str) - nom du fichier à afficher (facultatif) ;
#             nb_lignes (int) - nombre de lignes du fichier (facultatif).
# Sortie(s) : str - texte affiché.
# Utilise : extraire_ponts (partie 3)

def afficher_ponts(ponts, nom_structure="", nb_lignes=0):
    sortie = []

    if nom_structure != "":
        sortie.append(f"Structure {nom_structure} :")
        sortie.append(f" {nb_lignes} lignes, {len(ponts)} ponts disulfures.")
    else:
        sortie.append(f"Nombre de ponts disulfures : {len(ponts)}")

    if len(ponts) == 0:
        sortie.append("Il n'y a pas de ponts disulfures !")
    else:
        sortie.append("Position des cystéines impliquées dans ces ponts :")
        for pont in ponts:
            pos1 = str(pont["position1"]) + pont["insertion1"]
            pos2 = str(pont["position2"]) + pont["insertion2"]
            sortie.append(
                f"pont {pont['numero']:>3} ({pont['type']:<5}) "
                f"chaîne {pont['chaine1']} pos. {pos1:>6} "
                f"chaîne {pont['chaine2']} pos. {pos2:>6}"
            )

    texte = "\n".join(sortie)
    print(texte)
    return texte


# PARTIE 4 : lecture des coordonnées atomiques (lignes ATOM)

# But : récupérer les coordonnées de l'atome SG de chaque cystéine.
# Entrée(s) : fichier (str ou None) - chemin du fichier .pdb.
# Sortie(s) : dict - clé (chaine, position, insertion) -> valeur (x, y, z) en Å.
#             Pour les structures NMR, on garde le premier modèle seulement.
# Utilise : rien (partie 4)

def lire_atomes_sg(fichier):
    if not fichier:
        return {}

    atomes_soufre = {}
    try:
        with open(fichier, "r") as f:
            for ligne in f:
                if not ligne.startswith("ATOM"):
                    continue

                nom_atome = ligne[12:16].strip()
                nom_residu = ligne[17:20].strip()
                if nom_atome != "SG" or nom_residu != "CYS":
                    continue

                try:
                    chaine = ligne[21]
                    numero_residu = int(ligne[22:26])
                    insertion = ligne[26:27].strip()
                    x = float(ligne[30:38])
                    y = float(ligne[38:46])
                    z = float(ligne[46:54])
                except ValueError:
                    continue  # ligne mal formée : on l'ignore

                cle = (chaine, numero_residu, insertion)
                if cle not in atomes_soufre:  # NMR : on garde le 1er modèle seulement
                    atomes_soufre[cle] = (x, y, z)
    except OSError:
        print("Impossible de lire le fichier :", fichier)

    return atomes_soufre


# PARTIE 5 : distance euclidienne et vérification des ponts

# une liaison S-S mesure environ 2,05 Å : on tolère cet intervalle :
DISTANCE_MIN = 1.9
DISTANCE_MAX = 2.2


# But : calculer la distance euclidienne entre deux atomes.
# Entrée(s) : a (tuple de 3 float) - coordonnées (x1, y1, z1) ; b (tuple de 3 float) - coordonnées (x2, y2, z2).
# Sortie(s) : float - distance en Å.
# Utilise : rien (partie 5)

def distance(a, b):
    return math.sqrt((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2 + (b[2] - a[2]) ** 2)


# But : recalculer la distance SG-SG de chaque pont et la comparer à l'intervalle attendu.
# Entrée(s) : ponts (list de dict) - ponts obtenus avec extraire_ponts ;
#             atomes (dict) - coordonnées des atomes SG obtenues avec lire_atomes_sg.
# Sortie(s) : list de dict - un dictionnaire par pont : numero, recalculee (float ou None),
#             annoncee (float ou None), statut ("OK", "hors intervalle" ou "sg introuvable").
# Utilise : extraire_ponts (partie 3), lire_atomes_sg (partie 4) et distance (partie 5)

def verifier_ponts(ponts, atomes):
    resultats = []

    for pont in ponts:
        cle1 = (pont["chaine1"], pont["position1"], pont["insertion1"])
        cle2 = (pont["chaine2"], pont["position2"], pont["insertion2"])

        if cle1 not in atomes or cle2 not in atomes:
            recalculee = None
            statut = "sg introuvable"
        else:
            recalculee = round(distance(atomes[cle1], atomes[cle2]), 2)
            if DISTANCE_MIN <= recalculee <= DISTANCE_MAX:
                statut = "OK"
            else:
                statut = "hors intervalle"

        resultats.append({
            "numero": pont["numero"],
            "recalculee": recalculee,
            "annoncee": pont["longueur"],
            "statut": statut,
        })

    return resultats


# But : afficher le résultat de verifier_ponts (et renvoyer le texte affiché).
# Entrée(s) : resultats (list de dict) - résultats obtenus avec verifier_ponts.
# Sortie(s) : str - texte affiché.
# Utilise : verifier_ponts (partie 5)

def afficher_verification(resultats):
    if len(resultats) == 0:
        texte = "Aucun pont à vérifier."
        print(texte)
        return texte

    lignes = [
        f"pont {r['numero']} : recalculée {r['recalculee']} Å, "
        f"annoncée {r['annoncee']} Å -> {r['statut']}"
        for r in resultats
    ]
    texte = "\n".join(lignes)
    print(texte)
    return texte + "\n"


# PARTIE 6 : analyse comparative

URL_RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"


# But : lire liste_pdb.txt et renvoyer la liste des identifiants valides, en majuscule.
# Entrée(s) : chemin (str) - chemin du fichier liste (par défaut "liste_pdb.txt").
# Sortie(s) : list de str - identifiants PDB valides (liste vide si le fichier est illisible).
# Utilise : id_valide (partie 1)

def lire_fichier_liste(chemin="liste_pdb.txt"):
    identifiants = []

    try:
        with open(chemin, "r", encoding="utf-8") as f:
            for ligne in f:
                ligne = ligne.strip()
                if ligne == "" or ligne.startswith("#"):
                    continue
                id_pdb = ligne.split()[0]
                if id_valide(id_pdb):
                    identifiants.append(id_pdb.upper())
                else:
                    print("Identifiant ignoré (invalide) :", id_pdb)
    except OSError:
        print("Impossible de lire la liste :", chemin)

    return identifiants


# But : construire un tableau récapitulatif à partir d'une liste d'identifiants PDB.
# Entrée(s) : liste_ids (list de str) - identifiants PDB à analyser.
# Sortie(s) : list de dict - un dictionnaire par structure : Identifiant, Titre, Organisme, Methode,
#             Chaines, Residus, Ponts intra, Ponts inter (les structures introuvables sont ignorées).
# Utilise : telecharger_pdb et lire_lignes (partie 1), id_protein (partie 2), extraire_ponts (partie 3)

def analyser_liste_pdb(liste_ids):
    resultats = []

    for proteine in liste_ids:
        fichier = telecharger_pdb(proteine)
        if fichier is None:
            print("Structure ignorée :", proteine)
            continue

        lignes = lire_lignes(fichier)
        if not lignes:
            print("Structure ignorée (fichier illisible) :", proteine)
            continue

        fiche = id_protein(lignes)
        ponts = extraire_ponts(lignes)

        chaines = set()
        residus = set()
        for ligne in lignes:
            # le nombre de résidus = nombre d'atomes CA
            if ligne.startswith("ATOM") and ligne[12:16].strip() == "CA":
                chaine = ligne[21].strip()
                numero = ligne[22:27].strip()
                chaines.add(chaine)
                residus.add((chaine, numero))

        ponts_intra = sum(1 for pont in ponts if pont["type"] == "intra")
        ponts_inter = len(ponts) - ponts_intra

        resultats.append({
            "Identifiant": proteine,
            "Titre": fiche["TITLE"],
            "Organisme": fiche["SOURCE"],
            "Methode": fiche["methode"],
            "Chaines": len(chaines),
            "Residus": len(residus),
            "Ponts intra": ponts_intra,
            "Ponts inter": ponts_inter,
        })

    return resultats


# But : exporter un tableau récapitulatif au format CSV (et renvoyer le chemin absolu du fichier).
# Entrée(s) : resultats (list de dict) - résultat de analyser_liste_pdb ;
#             chemin (str) - chemin du fichier CSV à écrire (par défaut "resultats.csv").
# Sortie(s) : str ou None - chemin absolu du fichier CSV écrit, ou None si l'export échoue.
# Utilise : analyser_liste_pdb (partie 6)

def exporter_csv(resultats, chemin="resultats.csv"):
    if len(resultats) == 0:
        print("Aucun résultat à exporter.")
        return None

    try:
        with open(chemin, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(resultats[0].keys()), delimiter=",")
            writer.writeheader()
            writer.writerows(resultats)
    except OSError:
        print("Impossible d'écrire le fichier :", chemin)
        return None

    chemin_complet = os.path.abspath(chemin)

    print("Export CSV réussi :", os.path.basename(chemin))
    print("Chemin du fichier :", chemin_complet)

    return chemin_complet


# But : représenter graphiquement le nombre de ponts disulfures en fonction de la taille de la protéine.
# Entrée(s) : resultats (list de dict) - résultat de analyser_liste_pdb ;
#             chemin_image (str ou None) - si fourni, enregistre le graphique dans ce fichier image.
# Sortie(s) : figure matplotlib ou None - figure créée (None si aucun résultat ou sans matplotlib).
# Utilise : analyser_liste_pdb (partie 6)

def tracer_ponts_vs_taille(resultats, chemin_image=None):
    if len(resultats) == 0:
        print("Aucun résultat à tracer.")
        return None

    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib n'est pas installé : exécutez %pip install matplotlib")
        return None

    tailles = [r["Residus"] for r in resultats]
    nbr_ponts = [r["Ponts intra"] + r["Ponts inter"] for r in resultats]
    noms = [r["Identifiant"] for r in resultats]

    fig, ax = plt.subplots(figsize=(8, 6))  # fig = la feuille, ax = le graphique
    ax.scatter(tailles, nbr_ponts, color="#2563eb", s=45, zorder=3)

    for nom, x, y in zip(noms, tailles, nbr_ponts):  # identifiant à côté de chaque point
        ax.annotate(nom, (x, y), textcoords="offset points", xytext=(5, 5), fontsize=8)

    ax.set_xlabel("Taille de la protéine (nombre de résidus)")
    ax.set_ylabel("Nombre de ponts disulfures")
    ax.set_title("Ponts disulfures en fonction de la taille")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()

    if chemin_image:
        fig.savefig(chemin_image, dpi=150)

    return fig


# But : afficher un tableau récapitulatif en texte aligné (utilisé si pandas n'est pas disponible).
# Entrée(s) : resultats (list de dict) - résultat de analyser_liste_pdb.
# Sortie(s) : rien - le tableau est affiché dans la console.
# Utilise : analyser_liste_pdb (partie 6)

def afficher_tableau_texte(resultats):
    if len(resultats) == 0:
        print("Aucun résultat à afficher.")
        return

    colonnes = list(resultats[0].keys())
    largeurs = {}
    for colonne in colonnes:
        largeurs[colonne] = max(len(colonne), max(len(str(r[colonne])) for r in resultats))

    ligne_titres = " | ".join(colonne.ljust(largeurs[colonne]) for colonne in colonnes)
    print(ligne_titres)
    print("-" * len(ligne_titres))
    for resultat in resultats:
        print(" | ".join(str(resultat[colonne]).ljust(largeurs[colonne]) for colonne in colonnes))


# But : ajouter un identifiant PDB dans liste_pdb.txt (sans doublon et sans effacer la liste existante).
# Entrée(s) : id_pdb (str) - identifiant PDB à ajouter ; chemin (str) - fichier liste (par défaut "liste_pdb.txt").
# Sortie(s) : bool - True si l'identifiant a été ajouté, False sinon (invalide, déjà présent ou erreur).
# Utilise : id_valide (partie 1) et lire_fichier_liste (partie 6)

def ajouter_id_liste(id_pdb, chemin="liste_pdb.txt"):
    if not isinstance(id_pdb, str) or not id_valide(id_pdb.strip()):
        print("Identifiant PDB invalide :", id_pdb)
        return False

    id_pdb = id_pdb.strip().upper()

    identifiants = lire_fichier_liste(chemin) if os.path.isfile(chemin) else []
    if id_pdb in identifiants:
        print(id_pdb, "est déjà présent dans", chemin)
        return False

    # ajoute un retour à la ligne si le fichier n'en finit pas par un
    separateur = ""
    try:
        if os.path.isfile(chemin):
            with open(chemin, "r", encoding="utf-8") as f:
                contenu = f.read()
            if contenu != "" and not contenu.endswith("\n"):
                separateur = "\n"

        # le mode "a" ouvre le fichier en écriture à la fin : on ne touche pas au contenu existant
        with open(chemin, "a", encoding="utf-8") as f:
            f.write(separateur + id_pdb + "\n")
    except OSError:
        print("Impossible de modifier la liste :", chemin)
        return False

    print(id_pdb, "a été ajouté à", chemin)
    return True


# But : rechercher sur le site RCSB des structures à partir d'un mot-clé (avec au moins un pont disulfure).
# Entrée(s) : mot_cle (str) - mot-clé, en anglais de préférence (ex. "conotoxin") ;
#             nombre_max (int) - nombre maximum de résultats (10 par défaut).
# Sortie(s) : list de str - identifiants PDB trouvés (liste vide si aucun résultat ou en cas d'erreur).
# Utilise : id_valide (partie 1)

def rechercher_structures_rcsb(mot_cle, nombre_max=10):
    if not isinstance(mot_cle, str) or mot_cle.strip() == "":
        print("Aucun mot-clé fourni pour la recherche.")
        return []
    if not isinstance(nombre_max, int) or nombre_max < 1:
        nombre_max = 10

    requete = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "full_text", "parameters": {"value": mot_cle.strip()}},
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.disulfide_bond_count",
                        "operator": "greater_or_equal",
                        "value": 1,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": nombre_max}},
    }
    requete_http = urllib.request.Request(
        URL_RCSB_SEARCH,
        data=json.dumps(requete).encode("utf-8"),
        headers={"Content-Type": "application/json"},
    )

    try:
        with urllib.request.urlopen(requete_http, timeout=20) as reponse:
            texte = reponse.read().decode("utf-8")
    except urllib.error.HTTPError as erreur:
        if erreur.code == 204:  # aucun résultat
            print("Aucune structure trouvée pour :", mot_cle)
        else:
            print("Erreur du serveur RCSB (code", erreur.code, ").")
        return []
    except urllib.error.URLError:
        print("Pas de connexion Internet : recherche impossible.")
        return []
    except OSError:
        print("Erreur lors de la recherche sur le site RCSB.")
        return []

    if texte.strip() == "":
        print("Aucune structure trouvée pour :", mot_cle)
        return []
    try:
        reponse_json = json.loads(texte)
    except ValueError:
        print("Réponse du site RCSB illisible.")
        return []

    identifiants = []
    for resultat in reponse_json.get("result_set", []):
        identifiant = resultat.get("identifier", "")
        if id_valide(identifiant):
            identifiants.append(identifiant.upper())

    if len(identifiants) == 0:
        print("Aucune structure trouvée pour :", mot_cle)
    return identifiants


# PARTIE 7 : fonctions pour l'interface du notebook

# But : charger une structure PDB (fichier local ou identifiant) et afficher les informations de chargement.
#       L'identifiant n'est PAS ajouté automatiquement à liste_pdb.txt : utiliser ajouter_id_liste (partie 6).
# Entrée(s) : entree (str) - identifiant PDB ou chemin d'un fichier .pdb local.
# Sortie(s) : str ou None - chemin du fichier .pdb chargé, ou None si le chargement échoue.
# Utilise : obtenir_fichier et lire_lignes (partie 1)

def charger_structure(entree):
    fichier = obtenir_fichier(entree)  # partie 1

    if fichier is None:
        print("La structure n'a pas pu être chargée.")
        return None

    print("Structure chargée :", fichier)

    lignes = lire_lignes(fichier)  # partie 1
    if not lignes:
        print("Le fichier est vide ou illisible.")
        return None

    print("Nombre de lignes :", len(lignes))
    return fichier


# But : afficher la fiche d'identité d'une structure (et renvoyer le dictionnaire).
# Entrée(s) : fichier (str) - chemin du fichier .pdb.
# Sortie(s) : dict ou None - fiche d'identité obtenue avec id_protein, ou None si le fichier est illisible.
# Utilise : lire_lignes (partie 1) et id_protein (partie 2)

def afficher_fiche_structure(fichier):
    lignes = lire_lignes(fichier)
    if not lignes:
        print("Impossible de lire la structure.")
        return None

    fiche = id_protein(lignes)

    print("FICHE D'IDENTITÉ DE LA STRUCTURE")
    print("--------------------------------")
    print("Identifiant :", fiche["identifiant"])
    print("Classification :", fiche["classification"])
    print("Date de dépôt :", fiche["date"])
    print("Titre :", fiche["TITLE"])
    print("Organisme :", fiche["SOURCE"])
    print("Méthode expérimentale :", fiche["methode"])

    if fiche["REMARK 2"] is None:
        print("Résolution : non renseignée")
    else:
        print("Résolution :", fiche["REMARK 2"], "Å")

    return fiche


# But : afficher les ponts disulfures et vérifier leurs distances SG-SG.
# Entrée(s) : fichier (str) - chemin du fichier .pdb.
# Sortie(s) : list de dict ou None - résultats de verifier_ponts (liste vide s'il n'y a pas de pont),
#             ou None si le fichier est illisible.
# Utilise : lire_lignes (partie 1), extraire_ponts et afficher_ponts (partie 3),
#           lire_atomes_sg (partie 4), verifier_ponts et afficher_verification (partie 5)

def afficher_ponts_et_distances(fichier):
    lignes = lire_lignes(fichier)
    if not lignes:
        print("Impossible de lire la structure.")
        return None

    ponts = extraire_ponts(lignes)  # partie 3

    afficher_ponts(
        ponts,
        nom_structure=os.path.basename(fichier),  # nom du fichier sans son chemin
        nb_lignes=len(lignes),
    )

    atomes_sg = lire_atomes_sg(fichier)  # partie 4

    print("\nNombre d'atomes SG récupérés :", len(atomes_sg))
    print("\nCALCUL DES DISTANCES EUCLIDIENNES :")

    resultats = verifier_ponts(ponts, atomes_sg)  # partie 5

    print("\nRÉSULTATS DE LA VÉRIFICATION :")
    print("----------------------------")
    afficher_verification(resultats)

    return resultats


# But : lancer l'analyse comparative (tableau récapitulatif, export CSV et graphique).
# Entrée(s) : chemin_liste (str) - fichier contenant les identifiants PDB ;
#             chemin_csv (str) - fichier CSV à créer.
# Sortie(s) : list de dict - résultats de analyser_liste_pdb (liste vide si aucun résultat).
# Utilise : lire_fichier_liste, analyser_liste_pdb, exporter_csv, afficher_tableau_texte
#           et tracer_ponts_vs_taille (partie 6)

def afficher_analyse_comparative(chemin_liste="liste_pdb.txt", chemin_csv="resultats.csv"):
    identifiants = lire_fichier_liste(chemin_liste)  # partie 6

    print("Identifiants lus dans", chemin_liste, ":", identifiants)
    print("Nombre de structures à analyser :", len(identifiants))

    resultats = analyser_liste_pdb(identifiants)  # partie 6

    if len(resultats) == 0:
        print("Aucun résultat à afficher.")
        return []

    # tableau créé avec pandas et affiché avec IPython si les modules sont disponibles
    print("\nTABLEAU RÉCAPITULATIF :")
    try:
        import pandas as pd
        from IPython.display import display
        display(pd.DataFrame(resultats))
    except ImportError:
        afficher_tableau_texte(resultats)

    exporter_csv(resultats, chemin_csv)  # partie 6

    print("\nGRAPHIQUE :")
    figure = tracer_ponts_vs_taille(resultats)  # partie 6
    if figure is not None:
        import matplotlib.pyplot as plt
        plt.show()

    return resultats


# But : visualiser la structure en 3D (py3Dmol) et mettre en évidence les cystéines et les ponts détectés.
# Entrée(s) : fichier_pdb (str) - chemin du fichier .pdb.
# Sortie(s) : vue py3Dmol ou None - vue créée (None si le fichier est introuvable ou sans py3Dmol).
# Utilise : lire_atomes_sg (partie 4) et distance (partie 5)

def visualiser_proteine_3D(fichier_pdb):
    if not fichier_pdb or not os.path.isfile(fichier_pdb):
        print("Fichier PDB introuvable :", fichier_pdb)
        return None

    try:
        import py3Dmol
    except ImportError:
        print("py3Dmol n'est pas installé : exécutez %pip install py3Dmol")
        return None

    try:
        with open(fichier_pdb, "r", encoding="utf-8", errors="ignore") as f:
            pdb = f.read()
    except OSError:
        print("Impossible de lire le fichier :", fichier_pdb)
        return None

    # atomes SG des cystéines : liste de dictionnaires pour py3Dmol
    sg = [
        {"chain": cle[0], "resi": cle[1], "insertion": cle[2], "xyz": xyz}
        for cle, xyz in lire_atomes_sg(fichier_pdb).items()  # partie 4
    ]

    # ponts détectés par la distance entre atomes SG (seuil de 2,5 Å)
    ponts = []
    for i, atome_a in enumerate(sg):
        for atome_b in sg[i + 1:]:
            meme_residu = (
                atome_a["chain"] == atome_b["chain"]
                and atome_a["resi"] == atome_b["resi"]
                and atome_a["insertion"] == atome_b["insertion"]
            )
            if not meme_residu and distance(atome_a["xyz"], atome_b["xyz"]) < 2.5:
                ponts.append((atome_a, atome_b))

    # set : évite les doublons quand une cystéine est dans plusieurs ponts
    cysteines_engagees = {
        (atome["chain"], atome["resi"], atome["insertion"])
        for paire in ponts
        for atome in paire
    }
    print(len(ponts), "pont(s) disulfure détecté(s) par distance.")

    vue = py3Dmol.view(width=900, height=650)
    vue.addModel(pdb, "pdb")
    # cartoon : la protéine sous forme de ruban, lightgray : couleur grise
    vue.setStyle({"cartoon": {"color": "lightgray"}})

    for atome in sg:
        cle = (atome["chain"], atome["resi"], atome["insertion"])
        selection = {"chain": atome["chain"], "resi": str(atome["resi"]) + atome["insertion"]}
        if cle not in cysteines_engagees:
            # cystéine libre : bâtonnets jaunes, radius = épaisseur des bâtonnets
            vue.addStyle(selection, {"stick": {"color": "yellow", "radius": 0.2}})

    for chaine, resi, insertion in cysteines_engagees:
        selection = {"chain": chaine, "resi": str(resi) + insertion}
        # cystéine impliquée dans un pont : bâtonnets orange
        vue.addStyle(selection, {"stick": {"color": "orange", "radius": 0.3}})
        vue.addStyle({**selection, "atom": "SG"}, {"sphere": {"color": "red", "scale": 0.5}})

    for atome_a, atome_b in ponts:
        # cylindre représentant le pont disulfure
        vue.addCylinder({
            "start": {"x": atome_a["xyz"][0], "y": atome_a["xyz"][1], "z": atome_a["xyz"][2]},
            "end": {"x": atome_b["xyz"][0], "y": atome_b["xyz"][1], "z": atome_b["xyz"][2]},
            "radius": 0.2,
            "color": "red",
            "fromCap": 1,
            "toCap": 1,
        })

    vue.zoomTo()  # centre la protéine dans la fenêtre
    vue.show()
    return vue
