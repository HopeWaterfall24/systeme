# Sets working directory.
import os
def cwd (path):
    os.chdir(path)

# Removes bad quality reads based on a minimum MAPQ threshhold, along with the header. Also prints a note about the percentage of reads that can be exploited
def mapqclean(file, threshold):
    if file.endswith('.sam'):
        f = open(file)
        goodquality = []
        totalcount = 0
        for line in f:
            if not line.startswith('@'):
                flds = line.strip().split('	')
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
        flds = i.strip().split('	')
        if int(flds[4]) <= split1:
            first = first + 1
        elif int(flds[4]) <= split2:
            second = second + 1
        elif int(flds[4]) < 254:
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
    flds = line.strip().split('	')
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
  return result

# Interprets CIGAR.
def cigarint(cigar):
    if cigar == '*':
            return "No CIGAR string."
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
        else:
            res += f" {cigarcode[i]}; "
    return res.rstrip('; ')

# Counts the number of reads mapped to each chromosome.
def chromcount(goodquality):
    countchrom = {}
    for line in goodquality:
        flds = line.strip().split('	')
        if flds[2].startswith('*'):
            if flds[2] not in count:
                countchrom['Unmapped'] = 1
            else:
                countchrom['Unmapped'] = countchrom['Unmapped'] + 1
        else:
            if flds[2] not in count:
                countchrom[flds[1]] = 1
            else:
                countchrom[flds[1]] = countchrom[flds[1]] + 1
    print(countchrom)

# Counts the number of reads associated with each flag present in the file.
def flagcount(file):
    count = {}
    for line in goodquality:
        flds = line.strip().split('	')
        if flds[1] not in count:
            count[flds[1]] = 1
        else:
            count[flds[1]] = count[flds[1]] + 1
    print(count)
