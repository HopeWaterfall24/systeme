#!/usr/bin/python3
#-*- coding : utf-8 -*-

############### IMPORT MODULES ###############

import os
import sys
import re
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
        else:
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
def flagBinary(flag) :

    flagB = bin(int(flag)) 
    flagB = flagB[2:] 
    flagB = list(flagB) 
    if len(flagB) < 12: 
        add = 12 - len(flagB) 
        for t in range(add):
            flagB.insert(0,'0') 
    return flagB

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

        # Récupérer le CIGAR
        cigar = colonnes[5]

        # Récupérer le nom et la séquence du read
        nomRead = colonnes[0]
        sequence = colonnes[9]

        # Vérifier si le read est non mappé
        if int(flag[-3]) == 1:

            readsNonMappes += 1

            fichierNonMappes.write(">" + nomRead + "\n")
            fichierNonMappes.write(sequence + "\n")

        # Vérifier si le read est partiellement mappé
        elif "S" in cigar or "H" in cigar:

            readsPartiellementMappes += 1

            fichierPartiels.write(">" + nomRead + "\n")
            fichierPartiels.write(sequence + "\n")

        # Sinon, le read est entièrement mappé
        else:

            readsEntierementMappes += 1

            fichierEntiers.write(">" + nomRead + "\n")
            fichierEntiers.write(sequence + "\n")

    # Fermer les fichiers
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

        # Déterminer la catégorie du read
        if int(flag[-3]) == 1:
            categorie = "non_mappe"

        elif "S" in cigar or "H" in cigar:
            categorie = "partiellement_mappe"

        else:
            categorie = "entierement_mappe"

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

    # Parcourir les paires enregistrées
    for nomRead in paires:

        premierRead = paires[nomRead][0]
        deuxiemeRead = paires[nomRead][1]

        # Vérifier que les deux reads sont présents
        if premierRead is not None and deuxiemeRead is not None:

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

    return entierEntier, entierPartiel, entierNonMappe


####Analyse de la confiance du mapping

def analyserMAPQ(informations):

    # Initialiser les compteurs
    mapqFaible = 0
    mapqEleve = 0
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

        elif mapq == 255:
            mapqIndisponible += 1

    # Retourner les trois compteurs
    return mapqFaible, mapqEleve, mapqIndisponible

##################### Analyse CIGAR

def readCigar(cigar):

    dico = {}

    # Extraire les nombres et les opérations du CIGAR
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

        # Ignorer les reads sans information CIGAR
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
    totaux = [0, 0, 0, 0, 0, 0, 0, 0, 0]

    nbReads = 0

    for line in fichier:

        valeurs = line.split(";")

        nbReads += 1

        for i in range(9):
            totaux[i] += float(valeurs[i + 1])

    fichier.close()

    fichierFinal.write("Pourcentages moyens des opérations CIGAR :\n")

    if nbReads > 0:

        for i in range(9):

            moyenne = totaux[i] / nbReads

            fichierFinal.write(
                operations[i] + " : " + str(round(moyenne, 2)) + "%\n"
            )

    fichierFinal.close()

##########

def afficherResultatsCigar():

    fichier = open("Final_Cigar_table.txt", "r")

    print("\n--- Analyse globale du CIGAR ---")

    for line in fichier:
        print(line)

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

    # Initialiser un dictionnaire pour stocker les chromosomes
    chromosomes = {}

    # Parcourir chaque alignement
    for colonnes in informations:

        # Récupérer le nom du chromosome
        chromosome = colonnes[2]

        # Vérifier que le read est associé à un chromosome
        if chromosome != "*":

            # Vérifier si le chromosome existe déjà
            if chromosome in chromosomes:
                chromosomes[chromosome] += 1

            # Sinon, initialiser son compteur à 1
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

    # Afficher la qualité MAPQ
    print("\n5. QUALITE DU MAPPING")
    print("MAPQ de 0 à 30 :", mapq[0])
    print("MAPQ de 31 à 60 :", mapq[1])
    print("MAPQ indisponible :", mapq[2])

    # Afficher les chromosomes
    print("\n6. REPARTITION PAR CHROMOSOME")
    for chromosome in chromosomes:
        print(chromosome, ":", chromosomes[chromosome])

    print("\n===============================================")


#Graphiques repartition reads

def graphiqueReads(entiers, partiels, nonMappes):

    # Définir les catégories
    categories = ["Entierement mappes", "Partiellement mappes", "Non mappes"]

    # Définir les nombres de reads
    valeurs = [entiers, partiels, nonMappes]

    # Créer le diagramme circulaire
    plt.pie(valeurs, labels=categories, autopct="%1.1f%%")

    # Ajouter un titre
    plt.title("Repartition des reads")

    # Afficher le graphique
    plt.show()


####graphique confiance mapping
def graphiqueMAPQ(mapq):

    # Définir les catégories MAPQ
    categories = ["MAPQ 0-30", "MAPQ 31-60", "MAPQ indisponible"]

    # Récupérer les effectifs
    valeurs = [mapq[0], mapq[1], mapq[2]]

    # Créer le diagramme en barres
    plt.bar(categories, valeurs)

    # Ajouter un titre
    plt.title("Qualite du mapping")

    # Nommer les axes
    plt.xlabel("Categories MAPQ")
    plt.ylabel("Nombre de reads")

    # Afficher le graphique
    plt.show()

####graphique repartition chromosomes
def graphiqueChromosomes(chromosomes):

    # Récupérer les noms des chromosomes
    categories = list(chromosomes.keys())

    # Récupérer les nombres d'alignements
    valeurs = list(chromosomes.values())

    # Créer le diagramme en barres
    plt.bar(categories, valeurs)

    # Ajouter un titre
    plt.title("Repartition des alignements par chromosome")

    # Nommer les axes
    plt.xlabel("Chromosomes")
    plt.ylabel("Nombre d'alignements")

    # Afficher le graphique
    plt.show()


    
   
#####MAIN

def main(argv):

    # Récupérer le nom du fichier
    fileName = argv[0]

    # Ouvrir le fichier
    file = openFile(fileName)

    if file is not None:

        # Lire le fichier et récupérer les alignements
        alignements = lectureDuFichier(file)
        file.close()
        print("Le nombre d'alignements est de :", len(alignements))
        
        # Extraire les colonnes
        informations = extraireColonnes(alignements)
        print("Nombre de lignes analysées :", len(informations))

        # Compter les alignements par chromosome
        chromosomes = compterChromosomes(informations)
        print("Nombre d'alignements par chromosome :", chromosomes)

        # Analyser les valeurs FLAG
        flags = analyserFLAG(informations)
        print("Répartition des FLAG :", flags)

        # Classer les reads
        entiers, partiels, nonMappes = classerReads(informations)

        print("\nClassification des reads :")
        print("Reads entièrement mappés :", entiers)
        print("Reads partiellement mappés :", partiels)
        print("Reads non mappés :", nonMappes)

        # Analyser les paires de reads
        paires = analyserPaires(informations)

        print("\nAnalyse des paires de reads :")
        print("Entièrement mappé - entièrement mappé :", paires[0])
        print("Entièrement mappé - partiellement mappé :", paires[1])
        print("Entièrement mappé - non mappé :", paires[2])

        # Analyser la qualité du mapping
        mapq = analyserMAPQ(informations)

        print("\nQualité du mapping (MAPQ) :")
        print("MAPQ de 0 à 30 :", mapq[0])
        print("MAPQ de 31 à 60 :", mapq[1])
        print("MAPQ indisponible (255) :", mapq[2])

        # Calculer le nombre total de reads
        totalReads = len(informations)

        # Calculer les pourcentages de chaque catégorie
        pourcentageEntiers = calculerPourcentage(entiers, totalReads)
        pourcentagePartiels = calculerPourcentage(partiels, totalReads)
        pourcentageNonMappes = calculerPourcentage(nonMappes, totalReads)

        # Afficher les statistiques
        print("\nStatistiques générales :")
        print("Total des reads :", totalReads)

        print("Pourcentage de reads entièrement mappés :", pourcentageEntiers, "%")
        print("Pourcentage de reads partiellement mappés :", pourcentagePartiels, "%")
        print("Pourcentage de reads non mappés :", pourcentageNonMappes, "%")

        # Calculer le nombre total de reads
        totalReads = len(informations)

        # Afficher tous les résultats
        afficherResultats(entiers, partiels, nonMappes, paires, mapq, chromosomes, totalReads)
        
        informations = extraireColonnes(alignements)
        print("Nombre de lignes analysées :", len(informations))
        
        creerTableCigar(informations)
        globalPercentCigar()
        afficherResultatsCigar()


        # Generer les graphiques
        graphiqueReads(entiers, partiels, nonMappes)

        graphiqueMAPQ(mapq)

        graphiqueChromosomes(chromosomes)

############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:])


