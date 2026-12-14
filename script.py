#!/usr/bin/python3
#-*- coding : utf-8 -*-

############### IMPORT MODULES ###############

import os
import sys
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

############### FUNCTIONS TO :

## fonction1 : Vérifier que le fichier existe et l'ouvrir

def openFile(fileName):

    if os.path.exists(fileName):
        print("Le fichier existe.")

        file = open(fileName, "r")
        print("Le fichier est ouvert.")

        return file

    else:
        print("Erreur : le fichier est introuvable.")
        return None


def lectureDuFichier(file):

    # Initialiser une liste pour stocker les alignements
    alignements = []

    for line in file:
        if line.startswith("@"):
            continue
        if line.strip() == "":
            continue
        alignements.append(line)

    return alignements


## 3/ Store,

def extraireColonnes(alignements):

    informations = []
    for line in alignements:
        colonnes = line.strip().split("\t")
        informations.append(colonnes)

    return informations


## 4/ Analyse

####Fonction 4 repartition des FLAGS

def analyserFLAG(informations):
    flags = {}
    for colonnes in informations:
        flag = int(colonnes[1])
        if flag in flags:
            flags[flag] += 1
        else:
            flags[flag] = 1

    return flags


#### Convert the flag into binary ####

def flagBinary(flag):

    flagB = bin(int(flag))
    flagB = flagB[2:]
    flagB = list(flagB)
    if len(flagB) < 12:
        add = 12 - len(flagB)
        for t in range(add):
            flagB.insert(0,'0')

    return flagB


def categorieRead(flag, cigar):

    # Read non mappé
    if int(flag[-3]) == 1:
        return "non_mappe"

    # Paire correctement alignée et CIGAR différent de 100M
    elif int(flag[-2]) == 1 and cigar != "100M":
        return "partiellement_mappe"

    else:
        return "entierement_mappe"


#### Classification des reads (not paired) ####

def classerReads(informations):

    # Initialiser les compteurs
    readsEntierementMappes = 0
    readsPartiellementMappes = 0
    readsNonMappes = 0

    # Ouvrir les trois fichiers de sortie
    fichierEntiers = open("reads_entierement_mappes.fasta", "w")
    fichierPartiels = open("reads_partiellement_mappes.fasta", "w")
    fichierNonMappes = open("reads_non_mappes.fasta", "w")

    # Parcourir chaque alignement
    for colonnes in informations:

        # Récupérer le FLAG et le convertir en binaire
        flag = flagBinary(colonnes[1])
        cigar = colonnes[5]
        nomRead = colonnes[0]
        sequence = colonnes[9]

        categorie = categorieRead(flag, cigar)

        if categorie == "non_mappe":
            readsNonMappes += 1
            fichierNonMappes.write(">" + nomRead + "\n")
            fichierNonMappes.write(sequence + "\n")

        elif categorie == "partiellement_mappe":
            readsPartiellementMappes += 1
            fichierPartiels.write(">" + nomRead + "\n")
            fichierPartiels.write(sequence + "\n")
        else:
            readsEntierementMappes += 1
            fichierEntiers.write(">" + nomRead + "\n")
            fichierEntiers.write(sequence + "\n")

    fichierResume = open("resume_reads.txt", "w")
    fichierResume.write("Total des reads non mappés : " + str(readsNonMappes) + "\n")
    fichierResume.write("Total des reads partiellement mappés : " + str(readsPartiellementMappes) + "\n")
    fichierResume.close()

    fichierEntiers.close()
    fichierPartiels.close()
    fichierNonMappes.close()

    # Retourner les trois compteurs
    return readsEntierementMappes, readsPartiellementMappes, readsNonMappes


####Analyse des paires de Reads

def analyserPaires(informations):

    # Initialiser un dictionnaire pour stocker les paires
    paires = {}

    # Parcourir chaque alignement
    for colonnes in informations:

        # Récupérer le nom du read
        nomRead = colonnes[0]

        # Convertir le FLAG en binaire
        flag = flagBinary(colonnes[1])

        # Récupérer le CIGAR
        cigar = colonnes[5]

        flagEntier = int(colonnes[1])

        if flagEntier & 256 or flagEntier & 2048:
            continue

        # Déterminer la catégorie du read
        categorie = categorieRead(flag, cigar)

        # Identifier le premier read de la paire
        if int(flag[-7]) == 1:

            if nomRead not in paires:
                paires[nomRead] = [None, None]

            paires[nomRead][0] = categorie

        # Identifier le deuxième read de la paire
        elif int(flag[-8]) == 1:

            if nomRead not in paires:
                paires[nomRead] = [None, None]

            paires[nomRead][1] = categorie

    # Initialiser les compteurs
    entierEntier = 0
    entierPartiel = 0
    entierNonMappe = 0
    nbPairesCompletes = 0

    # Parcourir les paires enregistrées
    for nomRead in paires:

        premierRead = paires[nomRead][0]
        deuxiemeRead = paires[nomRead][1]

        # Vérifier que les deux reads sont présents
        if premierRead is not None and deuxiemeRead is not None:

            nbPairesCompletes += 1

            if premierRead == "entierement_mappe" and deuxiemeRead == "entierement_mappe":
                entierEntier += 1

            elif premierRead == "entierement_mappe" and deuxiemeRead == "partiellement_mappe":
                entierPartiel += 1

            elif premierRead == "entierement_mappe" and deuxiemeRead == "non_mappe":
                entierNonMappe += 1

            elif deuxiemeRead == "entierement_mappe" and premierRead == "partiellement_mappe":
                entierPartiel += 1

            elif deuxiemeRead == "entierement_mappe" and premierRead == "non_mappe":
                entierNonMappe += 1

    return entierEntier, entierPartiel, entierNonMappe, nbPairesCompletes


####Analyse de la confiance du mapping

def analyserMAPQ(informations):

    # Initialiser les compteurs
    mapqFaible = 0
    mapqEleve = 0
    mapqIntermediaire = 0
    mapqIndisponible = 0

    # Parcourir chaque alignement
    for colonnes in informations:

        # Récupérer la valeur MAPQ
        mapq = int(colonnes[4])

        # Classer les valeurs MAPQ
        if mapq >= 0 and mapq <= 30:
            mapqFaible += 1

        elif mapq >= 31 and mapq <= 60:
            mapqEleve += 1

        elif mapq >= 61 and mapq <= 254:
            mapqIntermediaire += 1

        elif mapq == 255:
            mapqIndisponible += 1

    # Retourner les trois compteurs
    return mapqFaible, mapqEleve, mapqIntermediaire, mapqIndisponible


##################### Analyse CIGAR

def readCigar(cigar):

    dico = {}

    elements = re.findall(r'([0-9]+)([MIDNSHP=X])', cigar)

    for element in elements:

        valeur = int(element[0])
        operation = element[1]

        if operation in dico:
            dico[operation] += valeur
        else:
            dico[operation] = valeur

    return dico


##########

def percentMutation(dico):

    totalValue = 0

    for operation in dico:
        totalValue += dico[operation]

    mutList = ['M', 'I', 'D', 'S', 'H', 'N', 'P', 'X', '=']

    res = ""

    if totalValue == 0:
        for mut in mutList:
            res += "0.00;"
        return res

    for mut in mutList:

        if mut in dico:
            pourcentage = (dico[mut] * 100) / totalValue
            res += str(round(pourcentage, 2)) + ";"

        else:
            res += "0.00;"

    return res


###########

def creerTableCigar(informations):

    fichier = open("outpuTable_cigar.txt", "w")

    for colonnes in informations:

        nomRead = colonnes[0]
        cigar = colonnes[5]

        if cigar != "*":

            dico = readCigar(cigar)
            pourcentages = percentMutation(dico)

            fichier.write(nomRead + ";" + pourcentages + "\n")

    fichier.close()


############

def globalPercentCigar():

    fichier = open("outpuTable_cigar.txt", "r")
    fichierFinal = open("Final_Cigar_table.txt", "w")

    operations = ['M', 'I', 'D', 'S', 'H', 'N', 'P', 'X', '=']

    noms = [
        "Alignement (M)",
        "Insertion (I)",
        "Deletion (D)",
        "Soft clipping (S)",
        "Hard clipping (H)",
        "Region sautee (N)",
        "Padding (P)",
        "Mismatch de sequence (X)",
        "Match de sequence (=)"
    ]

    totaux = [0, 0, 0, 0, 0, 0, 0, 0, 0]

    nbReads = 0

    for line in fichier:

        valeurs = line.split(";")

        nbReads += 1

        for i in range(9):
            totaux[i] += float(valeurs[i + 1])

    fichier.close()

    fichierFinal.write("Pourcentages moyens des operations CIGAR :\n")

    if nbReads > 0:

        for i in range(9):

            moyenne = totaux[i] / nbReads

            fichierFinal.write(
                noms[i] + " : " + str(round(moyenne, 6)) + "%\n"
            )

    else:
        fichierFinal.write("Aucun read avec CIGAR exploitable.\n")

    fichierFinal.close()


##########

def afficherResultatsCigar():

    fichier = open("Final_Cigar_table.txt", "r")

    print("\n--- Analyse globale du CIGAR ---")

    for line in fichier:
        print(line, end="")

    fichier.close()


####Calculs des statistiques

def calculerPourcentage(nombre, total):

    if total > 0:
        pourcentage = (nombre / total) * 100

    else:
        pourcentage = 0

    return pourcentage


####Chromosome de reference

def compterChromosomes(informations):
    chromosomes = {}

    for colonnes in informations:
        chromosome = colonnes[2]
        flag = flagBinary(colonnes[1])

        if chromosome != "*" and int(flag[-3]) == 0:
            if chromosome in chromosomes:
                chromosomes[chromosome] += 1
            else:
                chromosomes[chromosome] = 1

    return chromosomes


####affichage de résultats

def afficherResultats(entiers, partiels, nonMappes, paires, mapq, chromosomes, totalReads):

    # Afficher le titre
    print("\n========== RESULTATS DE L'ANALYSE SAM ==========")

    # Afficher les statistiques générales
    print("\n1. STATISTIQUES GENERALES")
    print("Nombre total d'alignements :", totalReads)

    # Afficher la classification des reads
    print("\n2. CLASSIFICATION DES READS")
    print("Reads entièrement mappés :", entiers)
    print("Reads partiellement mappés :", partiels)
    print("Reads non mappés :", nonMappes)

    # Afficher les pourcentages
    print("\n3. POURCENTAGES")
    print("Entièrement mappés :", calculerPourcentage(entiers, totalReads), "%")
    print("Partiellement mappés :", calculerPourcentage(partiels, totalReads), "%")
    print("Non mappés :", calculerPourcentage(nonMappes, totalReads), "%")

    # Afficher l'analyse des paires
    print("\n4. ANALYSE DES PAIRES")
    print("Entièrement - entièrement :", paires[0])
    print("Entièrement - partiellement :", paires[1])
    print("Entièrement - non mappé :", paires[2])
    print("Nombre total de paires complètes :", paires[3])

    # Afficher la qualité MAPQ
    print("\n5. QUALITE DU MAPPING")
    print("MAPQ de 0 à 30 :", mapq[0])
    print("MAPQ de 31 à 60 :", mapq[1])
    print("MAPQ de 61 à 254 :", mapq[2])
    print("MAPQ indisponible :", mapq[3])

    # Afficher les chromosomes
    print("\n6. REPARTITION PAR CHROMOSOME")
    for chromosome in chromosomes:
        print(chromosome, ":", chromosomes[chromosome])

    print("\n===============================================")


#Graphiques repartition reads

def graphiqueReads(entiers, partiels, nonMappes):

    valeurs = [entiers, partiels, nonMappes]

    total = entiers + partiels + nonMappes

    etiquettes = [
        "Entierement mappes",
        "Partiellement mappes",
        "Non mappes"
    ]

    pourcentages = []

    for valeur in valeurs:
        pourcentages.append(calculerPourcentage(valeur, total))

    plt.figure(figsize=(9, 7))

    plt.pie(valeurs, startangle=90)

    legendes = []

    for i in range(3):
        legendes.append(
            etiquettes[i] + " : " + str(valeurs[i]) +
            " (" + str(round(pourcentages[i], 3)) + "%)"
        )

    plt.legend(legendes, loc="best")
    plt.title("Repartition des reads selon leur alignement")

    plt.savefig("graphique_reads.png", bbox_inches="tight")
    plt.close()


####graphique confiance mapping

def graphiqueMAPQ(mapq):

    plt.figure()
    categories = ["MAPQ 0-30", "MAPQ 31-60", "MAPQ 61-254", "MAPQ indisponible"]

    valeurs = [mapq[0], mapq[1], mapq[2], mapq[3]]

    plt.figure(figsize=(8, 6))

    plt.bar(categories, valeurs)

    plt.title("Qualite du mapping")
    plt.xlabel("Categories MAPQ")
    plt.ylabel("Nombre de reads")

    plt.savefig("graphique_mapq.png", bbox_inches="tight")
    plt.close()


####graphique repartition chromosomes

def graphiqueChromosomes(chromosomes):

    plt.figure()
    categories = list(chromosomes.keys())

    valeurs = list(chromosomes.values())

    plt.figure(figsize=(8, 6))

    plt.bar(categories, valeurs)

    plt.title("Repartition des alignements par chromosome")
    plt.xlabel("Chromosomes")
    plt.ylabel("Nombre d'alignements")

    plt.savefig("graphique_chromosomes.png", bbox_inches="tight")
    plt.close()


#####MAIN

def analyserSAM(nomFichier):

    file = openFile(nomFichier)

    if file is None:
        return

    alignements = lectureDuFichier(file)
    file.close()
    print("Le nombre d'alignements est de :", len(alignements))

    informations = extraireColonnes(alignements)
    totalReads = len(informations)

    chromosomes = compterChromosomes(informations)
    print("Nombre d'alignements par chromosome :", chromosomes)

    flags = analyserFLAG(informations)
    print("Répartition des FLAG :", flags)

    entiers, partiels, nonMappes = classerReads(informations)

    if totalReads == entiers + partiels + nonMappes:
        print("\nContrôle de cohérence des reads : OK")
    else:
        print("\nAttention : les catégories de reads ne correspondent pas au nombre total d'alignements.")

    paires = analyserPaires(informations)

    pairesClassees = paires[0] + paires[1] + paires[2]
    pairesNonClassees = paires[3] - pairesClassees

    if pairesClassees <= paires[3]:
        print("\nContrôle de cohérence des paires : OK")
        print("Paires complètes non classées dans les trois catégories :", pairesNonClassees)
    else:
        print("\nAttention : incohérence dans le comptage des paires.")

    mapq = analyserMAPQ(informations)

    afficherResultats(entiers, partiels, nonMappes, paires, mapq, chromosomes, totalReads)

    creerTableCigar(informations)
    globalPercentCigar()
    afficherResultatsCigar()

    graphiqueReads(entiers, partiels, nonMappes)
    graphiqueMAPQ(mapq)
    graphiqueChromosomes(chromosomes)


def afficherAide():

    print("Utilisation :")
    print("  SamReader.py -h ou --help             : affiche l'aide")
    print("  SamReader.py -i ou --input <fichier>  : analyse le fichier .sam et affiche le résultat dans le terminal")
    print("  SamReader.py -i <fichier> -o <nom>    : idem, mais écrit le résultat dans le fichier <nom>")


def main(argv):

    entree = None
    sortie = None

    if len(argv) == 0 or "-h" in argv or "--help" in argv:
        afficherAide()
        return

    i = 0
    while i < len(argv):

        if argv[i] in ("-i", "--input"):
            if i + 1 < len(argv):
                entree = argv[i + 1]
                i += 2
            else:
                print("Erreur : il manque le nom du fichier après", argv[i])
                return

        elif argv[i] in ("-o", "--output"):
            if i + 1 < len(argv):
                sortie = argv[i + 1]
                i += 2
            else:
                print("Erreur : il manque le nom du fichier après", argv[i])
                return

        else:
            print("Erreur : option inconnue :", argv[i])
            afficherAide()
            return

    if entree is None:
        print("Erreur : le fichier d'entrée (-i) est obligatoire.")
        afficherAide()
        return

    if sortie is not None:
        ancienneSortie = sys.stdout
        fichierSortie = open(sortie, "w")

        try:
            sys.stdout = fichierSortie
            analyserSAM(entree)

        finally:
            sys.stdout = ancienneSortie
            fichierSortie.close()

    else:
        analyserSAM(entree)


if __name__ == "__main__":
    main(sys.argv[1:])