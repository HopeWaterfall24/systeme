#!/usr/bin/python3
#-*- coding : utf-8 -*-

############### IMPORT MODULES ###############

import os
import sys
import re
import matplotlib.pyplot as plt

############ INTENDED FUNCTIONS

def openFile(fileName):

    if os.path.exists(fileName):
        file = open(fileName, "r")
        return file
    else:
        print("Error: file not found.")
        return None

def readFile(file):
    alignments = []
    for line in file:
        if line.startswith("@"):
            continue
        if line.strip() == "":
            continue
        alignments.append(line)
    return alignments

def extractColumns(alignments):
    information = []
    for line in alignments:
        columns = line.strip().split("\t")
        information.append(columns)
    return information

############ FLAGS REPARTITION

def analyzeFLAG(information):
    flags = {}
    for columns in information:
        flag = int(columns[1])
        if flag in flags:
            flags[flag] += 1
        else:
            flags[flag] = 1
    return flags

def displayFLAGPairs(flags):

    flagPairs = [
        (99, 147),
        (83, 163),
        (97, 145),
        (77, 141),
        (69, 137),
        (73, 133),
        (121, 181),
        (117, 185)
    ]
    print("\nFLAG distribution by read pairs:")
    for flag1, flag2 in flagPairs:
        if flag1 in flags or flag2 in flags:
            print(
                str(flag1) + " - " + str(flag2) + " :",
                flags.get(flag1, 0), "/", flags.get(flag2, 0)
            )

############ FUNCTIONS FOR FLAGS ANALYSIS

def flagBinary(flag):
    flagB = bin(int(flag))
    flagB = flagB[2:]
    flagB = list(flagB)
    if len(flagB) < 12:
        add = 12 - len(flagB)
        for t in range(add):
            flagB.insert(0,'0')
    return flagB

def readCategory(flag, cigar):

    if int(flag[-3]) == 1:
        return "unmapped"
    elif "S" in cigar or "H" in cigar:
        return "partially_mapped"
    else:
        return "fully_mapped"

def classifyReads(information):

    fullyMappedReads = 0
    partiallyMappedReads = 0
    unmappedReads = 0
    secondaryReads = 0
    supplementaryReads = 0

    fullyMappedFile = open("fully_mapped_reads.fasta", "w")
    partiallyMappedFile = open("partially_mapped_reads.fasta", "w")
    unmappedFile = open("unmapped_reads.fasta", "w")
    secondaryFile = open("secondary_alignments.fasta", "w")
    supplementaryFile = open("supplementary_alignments.fasta", "w")

    for columns in information:
        flagValue = int(columns[1])
        flag = flagBinary(columns[1])
        cigar = columns[5]
        readName = columns[0]
        sequence = columns[9]
        if flagValue & 256:
            secondaryReads += 1
            secondaryFile.write(">" + readName + "\n")
            secondaryFile.write(sequence + "\n")
        elif flagValue & 2048:
            supplementaryReads += 1
            supplementaryFile.write(">" + readName + "\n")
            supplementaryFile.write(sequence + "\n")
        else:
            category = readCategory(flag, cigar)
            if category == "fully_mapped":
                fullyMappedReads += 1
                fullyMappedFile.write(">" + readName + "\n")
                fullyMappedFile.write(sequence + "\n")
            elif category == "partially_mapped":
                partiallyMappedReads += 1
                partiallyMappedFile.write(">" + readName + "\n")
                partiallyMappedFile.write(sequence + "\n")
            elif category == "unmapped":
                unmappedReads += 1
                unmappedFile.write(">" + readName + "\n")
                unmappedFile.write(sequence + "\n")
    fullyMappedFile.close()
    partiallyMappedFile.close()
    unmappedFile.close()
    secondaryFile.close()
    supplementaryFile.close()

    summaryFile = open("reads_summary.txt", "w")
    summaryFile.write("Total fully mapped reads: " + str(fullyMappedReads) + "\n")
    summaryFile.write("Total partially mapped reads: " + str(partiallyMappedReads) + "\n")
    summaryFile.write("Total unmapped reads: " + str(unmappedReads) + "\n")
    summaryFile.write("Total secondary alignments: " + str(secondaryReads) + "\n")
    summaryFile.write("Total supplementary alignments: " + str(supplementaryReads) + "\n")
    summaryFile.close()
   
    return fullyMappedReads, partiallyMappedReads, unmappedReads, secondaryReads, supplementaryReads


############  FUNCTIONS FOR ANALYZE READS PAIRS

def analyzePairs(information):

    pairs = {}

    for columns in information:
        readName = columns[0]
        flag = flagBinary(columns[1])
        cigar = columns[5]
        flagValue = int(columns[1])

        if flagValue & 256 or flagValue & 2048:
            continue
        category = readCategory(flag, cigar)

        if int(flag[-7]) == 1:
            if readName not in pairs:
                pairs[readName] = [None, None]
            pairs[readName][0] = category
        elif int(flag[-8]) == 1:
            if readName not in pairs:
                pairs[readName] = [None, None]

            pairs[readName][1] = category

    fully_Fully = 0
    fully_Partially = 0
    fully_Unmapped = 0
    completePairs = 0

    for readName in pairs:
        firstRead = pairs[readName][0]
        secondRead = pairs[readName][1]

        if firstRead is not None and secondRead is not None:
            completePairs += 1
            if firstRead == "fully_mapped" and secondRead == "fully_mapped":
                fully_Fully += 1
            elif firstRead == "fully_mapped" and secondRead == "partially_mapped":
                fully_Partially += 1
            elif firstRead == "fully_mapped" and secondRead == "unmapped":
                fully_Unmapped += 1
            elif secondRead == "fully_mapped" and firstRead == "partially_mapped":
                fully_Partially += 1
            elif secondRead == "fully_mapped" and firstRead == "unmapped":
                fully_Unmapped += 1
    return fully_Fully, fully_Partially, fully_Unmapped, completePairs


############ FUNCTION FOR MAPPING QUALITY (MAPQ)

def analyzeMAPQ(information):

    mapqCategories = [0, 0, 0, 0, 0, 0, 0]
    unavailableMAPQ = 0

    for columns in information:
        mapq = int(columns[4])
        if mapq >= 0 and mapq < 60:
            index = mapq // 10
            mapqCategories[index] += 1
        elif mapq >= 60 and mapq <= 254:
            mapqCategories[6] += 1
        elif mapq == 255:
            unavailableMAPQ += 1
    return mapqCategories, unavailableMAPQ

############ FUNCTIONS FOR CIGAR ANALYSIS

def readCigar(cigar):

    dico = {}

    elements = re.findall(r'([0-9]+)([MIDNSHP=X])', cigar)

    for element in elements:
        value = int(element[0])
        operation = element[1]
        if operation in dico:
            dico[operation] += value
        else:
            dico[operation] = value
    return dico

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
            percentage = (dico[mut] * 100) / totalValue
            res += str(round(percentage, 2)) + ";"
        else:
            res += "0.00;"
    return res

def createCigarTable(information):

    file = open("outputTable_cigar.txt", "w")

    for columns in information:
        readName = columns[0]
        cigar = columns[5]
        if cigar != "*":
            dico = readCigar(cigar)
            percentages = percentMutation(dico)
            file.write(readName + ";" + percentages + "\n")
    file.close()

def globalPercentCigar():

    file = open("outputTable_cigar.txt", "r")
    finalFile = open("Final_Cigar_table.txt", "w")
    operations = ['M', 'I', 'D', 'S', 'H', 'N', 'P', 'X', '=']
    names = [
        "Alignment (M)",
        "Insertion (I)",
        "Deletion (D)",
        "Soft clipping (S)",
        "Hard clipping (H)",
        "Skipped region (N)",
        "Padding (P)",
        "Sequence mismatch (X)",
        "Sequence match (=)"
    ]
    totals = [0, 0, 0, 0, 0, 0, 0, 0, 0]

    readCount = 0

    for line in file:
        values = line.split(";")
        readCount += 1
        for i in range(9):
            totals[i] += float(values[i + 1])
    file.close()

    finalFile.write("Average percentages of CIGAR operations:\n")
    if readCount > 0:
        for i in range(9):
            average = totals[i] / readCount
            finalFile.write(
                names[i] + " : " + str(round(average, 6)) + "%\n"
            )
    else:
        finalFile.write("No usable CIGAR reads found.\n")

    finalFile.close()

def displayCigarResults():

    file = open("Final_Cigar_table.txt", "r")
    print("\n--- Global CIGAR analysis: ---")
    for line in file:
        print(line, end="")
    file.close()


############ FUNCTION FOR STATISTICS

def calculatePercentage(number, total):

    if total > 0:
        percentage = round((number / total) * 100, 2)
    else:
        percentage = 0
    return percentage


############ FUNCTION FOR CHROMOSOMES

def countChromosomes(information):

    chromosomes = {}

    for columns in information:
        chromosome = columns[2]
        flag = flagBinary(columns[1])
        if chromosome != "*" and int(flag[-3]) == 0:
            if chromosome in chromosomes:
                chromosomes[chromosome] += 1
            else:
                chromosomes[chromosome] = 1
    return chromosomes

def countReadsByPosition(information):

    chromosomePositions = {}

    for columns in information:
        chromosome = columns[2]
        position = int(columns[3])
        flagValue = int(columns[1])

        if flagValue & 4 or flagValue & 256 or flagValue & 2048:
            continue
        if chromosome == "*" or position == 0:
            continue
        if chromosome not in chromosomePositions:
            chromosomePositions[chromosome] = {}
        window = (position - 1) // 100000
        if window not in chromosomePositions[chromosome]:
            chromosomePositions[chromosome][window] = 0
        chromosomePositions[chromosome][window] += 1
    return chromosomePositions


############ DISPLAY THE RESULTS

def displayResults(fullyMapped, partiallyMapped, unmapped, secondary, supplementary, pairs, mapq, chromosomes, chromosomePositions, totalReads):

    print("\n========== SAM ANALYSIS RESULTS ==========")

    # General statistics
    print("\n1. GENERAL STATISTICS")
    print("Total number of alignments:", totalReads)

    # Read classification
    print("\n2. READ CLASSIFICATION")
    print("Fully mapped reads:", fullyMapped)
    print("Partially mapped reads:", partiallyMapped)
    print("Unmapped reads:", unmapped)
    print("Secondary alignments:", secondary)
    print("Supplementary alignments:", supplementary)

    # Percentages
        # Percentages
    primaryAlignments = fullyMapped + partiallyMapped + unmapped
    print("\n3. PERCENTAGES")
    print("Fully mapped:", calculatePercentage(fullyMapped, primaryAlignments), "%")
    print("Partially mapped:", calculatePercentage(partiallyMapped, primaryAlignments), "%")
    print("Unmapped:", calculatePercentage(unmapped, primaryAlignments), "%")
   
    # Pair analysis
    print("\n4. PAIR ANALYSIS")
    print("Fully mapped - fully mapped:", pairs[0])
    print("Fully mapped - partially mapped:", pairs[1])
    print("Fully mapped - unmapped:", pairs[2])
    print("Total number of complete pairs:", pairs[3])

    # MAPQ analysis
    print("\n5. MAPPING QUALITY")
    categories = ["0-9", "10-19", "20-29", "30-39",
                  "40-49", "50-59", "60-254"]
    for i in range(7):
        print("MAPQ", categories[i] + ":", mapq[0][i])
    print("MAPQ unavailable (255):", mapq[1])

    # Chromosome distribution
    print("\n6. CHROMOSOME DISTRIBUTION")
    for chromosome in chromosomes:
        print(chromosome, ":", chromosomes[chromosome])

    # Read distribution along chromosomes
    print("\n7. READ DISTRIBUTION ALONG CHROMOSOMES")

    for chromosome in chromosomePositions:
        print("\n", chromosome)
        for window in sorted(chromosomePositions[chromosome]):
            start = window * 100000 + 1
            end = (window + 1) * 100000
            print(start, "-", end, ":", chromosomePositions[chromosome][window], "reads")

    print("\n==========================================")

#########  GRAPHICS

def plotReads(fullyMapped, partiallyMapped, unmapped):

    values = [fullyMapped, partiallyMapped, unmapped]
    total = fullyMapped + partiallyMapped + unmapped
    labels = [
        "Fully mapped",
        "Partially mapped",
        "Unmapped"
    ]
    percentages = []

    for value in values:
        percentages.append(calculatePercentage(value, total))
    plt.figure(figsize=(9, 7))
    if total == 0:
        print("No reads available to generate the graph.")
        plt.close()
        return
    plt.pie(values, startangle=90)
    legends = []
    for i in range(3):
        legends.append(
            labels[i] + " : " + str(values[i]) +
            " (" + str(round(percentages[i], 3)) + "%)"
        )
    plt.legend(legends, loc="best")
    plt.title("Read distribution by mapping status")
    plt.savefig("reads_graph.png", bbox_inches="tight")
    plt.close()

def plotMAPQ(mapq):

    categories = [
        "0-9", "10-19", "20-29",
        "30-39", "40-49", "50-59", "60-254",
        "Unavailable"
    ]
    values = mapq[0] + [mapq[1]]

    plt.figure(figsize=(10, 6))
    plt.bar(categories, values)
    plt.title("Mapping quality distribution")
    plt.xlabel("MAPQ categories")
    plt.ylabel("Number of reads")
    plt.savefig("mapq_graph.png", bbox_inches="tight")
    plt.close()

def plotChromosomes(chromosomes):

    categories = list(chromosomes.keys())
    values = list(chromosomes.values())

    plt.figure(figsize=(8, 6))
    plt.bar(categories, values)
    plt.title("Alignment distribution by chromosome")
    plt.xlabel("Chromosomes")
    plt.ylabel("Number of alignments")
    plt.savefig("chromosomes_graph.png", bbox_inches="tight")
    plt.close()

def plotReadDistribution(chromosomePositions):

    for chromosome, windows in chromosomePositions.items():
        positions = []
        values = []
        for window in sorted(windows):
            positions.append((window * 100000 + 50000) / 1000000)
            values.append(windows[window])
        plt.figure(figsize=(10, 6))
        plt.bar(positions, values, width=0.1)
        plt.title("Read distribution along " + chromosome)
        plt.xlabel("Position on chromosome (Mb)")
        plt.ylabel("Number of reads")
        plt.savefig(
            "read_distribution" + chromosome + ".png",
            bbox_inches="tight"
        )
        plt.close()


############### FUNCTIONS FOR MAIN ANALYSIS

def analyzeSAM(fileName):

    file = openFile(fileName)

    if file is None:
        return
    alignments = readFile(file)
    file.close()
    print("Number of alignments:", len(alignments))

    information = extractColumns(alignments)
    totalReads = len(information)

    chromosomes = countChromosomes(information)
    print("Number of alignments per chromosome:", chromosomes)

    chromosomePositions = countReadsByPosition(information)

    flags = analyzeFLAG(information)
    print("FLAG distribution:", flags)
    displayFLAGPairs(flags)

    fullyMapped, partiallyMapped, unmapped, secondary, supplementary = classifyReads(information)
    primaryAlignments = 0
    for columns in information:
        flagValue = int(columns[1])
        if not (flagValue & 256 or flagValue & 2048):
            primaryAlignments += 1
    if primaryAlignments == fullyMapped + partiallyMapped + unmapped:
        print("\nPrimary alignment count check: OK")
    else:
        print("\nThe primary alignment categories do not match the total.")


    pairs = analyzePairs(information)
    classifiedPairs = pairs[0] + pairs[1] + pairs[2]
    unclassifiedPairs = pairs[3] - classifiedPairs
    if classifiedPairs <= pairs[3]:
        print("\nPair count check: OK")
        print("Complete pairs not included in the three categories:", unclassifiedPairs)
    else:
        print("\nThere is a problem with the pair count.")

    mapq = analyzeMAPQ(information)

    displayResults(fullyMapped, partiallyMapped, unmapped, secondary, supplementary, pairs, mapq, chromosomes, chromosomePositions, totalReads)

    createCigarTable(information)
    globalPercentCigar()
    displayCigarResults()

    plotReads(fullyMapped, partiallyMapped, unmapped)
    plotMAPQ(mapq)
    plotChromosomes(chromosomes)
    plotReadDistribution(chromosomePositions)

########### MAIN
def main(argv):

    if len(argv) != 1:
        print("Usage: python3 script.py file.sam")
        return

    analyzeSAM(argv[0])

if __name__ == "__main__":
    main(sys.argv[1:])