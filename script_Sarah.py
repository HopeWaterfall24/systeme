# Removes header and separates the file into a list.
def mapqclean1(file):
    f = open(file)
    reads = []
    totalcount = 0
    for line in f:
        if not line.startswith('@'):
            reads.append(line)
    f.close()
    return reads

# Removes bad quality reads based on a minimum MAPQ threshold, along with the header. Also prints a note about the percentage of reads that can be exploited.
def mapqclean2(file, threshold):
    f = open(file)
    goodquality = []
    totalcount = 0
    for line in f:
        if not line.startswith('@'):
            flds = line.split('	')
            if int(flds[4]) >= threshold and int(flds[4]) != 255:
                goodquality.append(line)
            totalcount = totalcount + 1
    print(f"{len(goodquality)} reads out of {totalcount} can be exploited.")
    f.close()
    return goodquality

# Prints information on the repartition of MAPQ values based on ranges set by the user, while also counting separately instances where the mapping quality is unavailable (MAPQ = 255).
def mapqcheck(goodquality, split1, split2,):
    first = 0
    second = 0
    third = 0
    null = 0
    for i in goodquality:
        flds = i.split('	')
        if int(flds[4]) <= split1:
            first = first + 1
        elif int(flds[4]) <= split2:
            second = second + 1
        elif int(flds[4]) < 255:
            third = third + 1
        else:
            null = null + 1
    print(f"There are {first} reads with a MAPQ between 0 and {split1}.")
    print(f"There are {second} reads with a MAPQ between {split1 + 1} and {split2}.")
    print(f"There are {third} reads with a MAPQ between {split2 + 1} and 254.")
    print(f"There are {null} reads with a mapping quality that is unavailable.")

# Extracts a given field from a list based on a SAM file (created via mapqcheck). Returns a list with this field for each non-header line of the file.
def fieldextract (list, fieldnum):
  res = []
  for line in list:
    flds = line.split('	')
    res.append(flds[fieldnum])
  return res
  
# Interprets a flag to distinguish which characteristics it's associated with.
def flagint(flag):
    flagvalues = [1,2,4,8,16,32,64,128, 256, 512, 1024, 2048]
    binres = ["template having multiple segments in sequencing", "each segment properly aligned according to the aligner", "segment unmapped", "next segment in the template unmapped", "SEQ being reverse complemented", "SEQ of the next segment in the template being reverse complemented", "the first segment in the template", "the last segment in the template", "secondary alignment", "not passing filters, such as platform/vendor quality controls", "PCR or optical duplicate", "supplementary alignment"]
    flagres = int(flag)
    i = len(flagvalues)-1
    result = {}
    while flagres != 0:
        if flagres >= flagvalues[i]:
            flagres = flagres - flagvalues[i]
            result.update({i+1: binres[i]})
        i = i - 1
        if i == -1:
            break
    if  flagres != 0:
        print("Error, please enter a valid flag or write 'No' to exit.")
    else:
        print(result)
    return result

# Prints table of flags and their interpretation.
import pandas
def flagtable(flags):
    dico = {}
    for i in flags:
        if i not in dico:
            interpret = flagint(i)
            dico[i] = ", ".join(interpret.values())
    table = pandas.DataFrame(dico.items())
    table.columns = ['FLAG', 'INTERPRETATION']
    print(table)
    while True:
        answer = custom_input('Do you wish to save this table? Y/N')
        if answer.upper() == 'Y':
            table.to_csv("flag_interpretation.csv", index =False)
            break
        elif answer.upper() == 'N':
            break
        else:
            print('Please enter Y or N.')

# Interprets CIGAR.
def cigarint(cigar):
    if cigar == '*':
        print("No CIGAR string.")
    res = ''
    cigarcode = {'M': 'Alignment match (may be a match or a mismatch)',
    'I': 'Insertion relative to the reference',
    'D': 'Deletion from the reference',
    'N': 'Skipped reference region, such as an intron',
    'S': 'Soft clip, bases present in SEQ but not aligned',
    'H': 'Hard clip, bases absent from SEQ',
    'P': 'Padding, a silent placeholder',
    '=': 'Sequence match',
    'X': 'Sequence mismatch'}
    for i in cigar:
        if i.isdigit():
            res += i
        elif i in cigarcode:
            res += f" {cigarcode[i]}; "
        else:
            print('Error, please enter a valid CIGAR:')
            res = ''
    print(f"{res.rstrip('; ')}")

# Counts the number of reads mapped to each chromosome.
def chromcount(goodquality):
    countchrom = {}
    for line in goodquality:
        flds = line.split('	')
        if flds[2].startswith('*'):
            if 'Unmapped' not in countchrom:
                countchrom['Unmapped'] = 1
            else:
                countchrom['Unmapped'] = countchrom['Unmapped'] + 1
        else:
            if flds[2] not in countchrom:
                countchrom[flds[2]] = 1
            else:
                countchrom[flds[2]] = countchrom[flds[2]] + 1
    print(countchrom)
    return countchrom

# Counts the number of reads associated with each flag present in the file.
def flagcount(goodquality):
    count = {}
    for line in goodquality:
        flds = line.split('	')
        if flds[1] not in count:
            count[flds[1]] = 1
        else:
            count[flds[1]] = count[flds[1]] + 1
    print(count)
    return count
    
# Counts the number of reads associated with each CIGAR string present in the file.
def cigarcount(goodquality):
    count = {}
    for line in goodquality:
        flds = line.split('	')
        if flds[5] not in count:
            count[flds[5]] = 1
        else:
            count[flds[5]] = count[flds[5]] + 1
    print(count)
    return count

# Plots a graph of flag count.
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use("Agg")
def graphflag(goodquality):
    flags = []
    count = []
    for i in flagcount(goodquality):
        flags.append(i)
        count.append(flagcount(goodquality)[i])
    plt.figure(figsize=(8, 6))
    plt.bar(flags, count)
    plt.title("Repartition of flags")
    plt.xlabel("Flags")
    plt.ylabel("Number of reads")
    plt.savefig('flagcount.png')

# Plots a graph of chromosome count.
def graphchrom(goodquality):
    chrom = []
    count = []
    for i in chromcount(goodquality):
        chrom.append(i)
        count.append(chromcount(goodquality)[i])
    plt.figure(figsize=(8, 6))
    plt.bar(chrom, count)
    plt.title("Repartition of reads on chromosomes")
    plt.xlabel("Chromosome")
    plt.ylabel("Number of reads")
    plt.savefig('chromcount.png')

# Plots a graph of CIGAR count.
def graphcigar(goodquality):
    cigar = []
    count = []
    for i in cigarcount(goodquality):
        cigar.append(i)
        count.append(cigarcount(goodquality)[i])
    plt.figure(figsize=(8, 6))
    plt.bar(cigar, count)
    plt.title("Repartition of reads per CIGAR")
    plt.xlabel("CIGAR")
    plt.ylabel("Number of reads")
    plt.savefig('cigarcount.png')

# Creates a custom input function to be used in the pipeline so that the user can exit at any time and doesn't have to risk getting stuck.
import builtins
def custom_input(prompt=""):
    userinput = builtins.input(prompt)
    if userinput == "exit":
        print("Exit command detected!")
        exit()
    return userinput

# Creates a pipeline for a user of the script.
def pipeline():
    print("At any point, if you wish to exit, please type 'exit'.")
    # This is made possible by the custom_input() function that is used instead of the regular input().
    while True:
        file = custom_input('Enter SAM file: ')
        if file.endswith('.sam'):
            break
        else:
            print("Error, please enter the name of a file that ends in '.sam'. ")
    print('The MAPQ field in a SAM file refers to the mapping quality. Different aligners will result in varying MAPQs, however typically, the higher the MAPQ is, the better the quality is as well. With the added convention that MAPQs of 255 correspond to missing data.')
    while True:
        threshold = custom_input('What do you want your minimum threshold of MAPQ to be to consider a reading exploitable? If you want to ignore this, respond -1: ')
        if threshold.lstrip('-').isdigit():
            if int(threshold) >= -1 and int(threshold) <=255:
                break
        else:
            print("Error, please enter an integer between -1 and 255: ")
            # Determines the threshold that will be used with mapqclean2.
    print('You will be able to choose a custum range for how you want your reads to be classified. One low range, one middle range, one high range, and any reads with a MAPQ of 255.')
    while True:
        testrange = custom_input('What range do you want your reads to be classified by? Please enter two numbers between 0 and 253 separated by a space, with the first number being smaller than the second one. ')
        parts = testrange.split(' ')
        if len(parts) == 2 and testrange.split(' ')[0].isdigit() and testrange.split(' ')[1].isdigit() and int(testrange.split(' ')[0]) < int(testrange.split(' ')[1]) and int(testrange.split(' ')[1]) > 0 and int(testrange.split(' ')[1]) < 254:
            break
        else:
            print("Error, please enter two numbers between 0 and 253 separated by a space, with the first number being smaller than the second one: ")
    split1 = int(testrange.split(' ')[0])
    split2 = int(testrange.split(' ')[1])
    # Determines the ranges that will be used with mapqcheck. Splits one entry of user input into two numbers.
    reads = mapqclean1(file)
    mapqcheck(reads, split1, split2)
    if int(threshold) == -1:
        goodreads = reads
    else:
        goodreads = mapqclean2(file, int(threshold))
        # Condition so that if the input for the threshold is -1, as announced, only the header is removed. Otherwise, all reads with a MAPQ below the threshold or a MAPQ of 255 are removed.
    print(f"You have the following amount of reads per chromosome: ")
    chromcount(goodreads)
    print('Each read is associated with a flag that describes it. This flag is a number that can be interpreted. For each read, there is a complimentary read with a different flag.')
    print(f"You have the following amount of reads per flag: ")
    flagcount(goodreads)
    # Flag interpretation
    while True:
        table1 = custom_input('Do you wish to see a table of all flag values in your SAM file and their interpretation? Y/N: ')
        if table1.upper() == 'N':
            break
        elif table1.upper() == 'Y':
            flagtable(flagcount(goodreads))
    while True:
        answer = custom_input("If you wish to interpret a specific flag, enter the number here. Once you are done, enter 'N': ")
        if  not answer.isdigit():
            if answer.upper() == 'N':
                break
            else:
                print("Error, please enter either a valid flag number or 'N'. ")
        else:
            flagint(answer)        
    # CIGAR interpretation
    print('CIGAR stands for Compact Idiosyncratic Gapped Alignment Report. It describes the nucleotides of each read in detail, such as whether they were a match, insertion, deletion, etc.')
    while True:
        answer2 = custom_input("Do you wish to see a detailed breakdown of the number of reads associated with each CIGAR present in the file? Y/N: ")
        if answer2.upper() == 'N':
            break
        elif answer2.upper() == 'Y':
            print("You have the following amount of reads per CIGAR: ")
            cigarcount(goodreads)
            while True:
                cigarnum = custom_input("Enter a CIGAR you wish to interpret. Once you are done, enter 'N': ")
                if cigarnum.upper() == 'N':
                    break
                else:
                    cigarint(cigarnum)
            break
        else:
            print("Error, please enter either 'Y' or 'N'. ")
    # Flag count plot
    while True:
        plot = custom_input("Do you wish to see a plot of the repartition of your reads per flag? Y/N: ")
        if plot.upper() == 'N':
            break
        elif plot.upper() == 'Y':
            graphflag(goodreads)
            break
        else:
            print("Error, please enter either 'Y' or 'N'. ")
    # Chromosome count plot
    while True:
        plot2 = custom_input("Do you wish to see a plot of the repartition of your reads per chromosome? Y/N: ")
        if plot2.upper() == 'N':
            break
        elif plot2.upper() == 'Y':
            graphchrom(goodreads)
            break
        else:
            print("Error, please enter either 'Y' or 'N'. ")
    # CIGAR count plot
    while True:
        plot3 = custom_input("Do you wish to see a plot of the repartition of your reads per CIGAR? Y/N: ")
        if plot3.upper() == 'N':
            break
        elif plot3.upper() == 'Y':
            graphcigar(goodreads)
            break
        else:
            print("Error, please enter either 'Y' or 'N'. ")

# Runs the pipeline, calling all the subsequent functions
pipeline()

