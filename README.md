SAM File Analysis

A Python program that reads a SAM alignment file and reports how reads are mapped, how reliable the alignments are, and how they are distributed along the reference sequence.
Developed as part of a programming practical in the M1 Bioinformatics program at the University of Montpellier, France (2026).
Run script.py for a general analysis of your SAM file and script2.py for a more customizable analysis.

By Michèle Bindzi Assomo AND Sarah MIZAC

Features

Each line of the SAM file (excluding the header) represents one alignment. Alignments are the unit used throughout this document.
General statistics: total number of alignments and distribution per chromosome (mapped alignments only).
FLAG analysis: count of each FLAG value and of the usual paired FLAGs (e.g. 99/147, 83/163).
Read classification: primary alignments are classified as fully mapped, partially mapped or unmapped, based on FLAG and CIGAR information:
unmapped: FLAG bit 4 is set;
partially mapped: the CIGAR contains soft or hard clipping (`S` or `H`);
fully mapped: all other cases;
secondary (256) and supplementary (2048) alignments are counted separately.
Paired-end analysis: mapping status of the two reads of each pair.
MAPQ analysis: scores grouped in intervals of 10 (0-9, 10-19, ... 50-59, then 60-254); 255 is reported as "unavailable".
CIGAR analysis: percentage of each operation (M, I, D, S, H, N, P, X, =) per alignment, followed by an overall average.
Read distribution: read start positions counted in windows of 100,000 bp (primary mapped alignments only).
FASTA files are also generated for each read category.

Requirements

Python 3 (tested on WSL / Ubuntu).
Matplotlib: `pip install matplotlib`.
The modules `os`, `sys` and `re` are part of the Python standard library.

Usage

```bash
python3 script.py mapping.sam
```
`mapping.sam` is the input SAM file provided for this project. It contains alignments mapped against a reference sequence named `Reference`.
Replace it with any other SAM file to analyse different alignment data.
All output files are written to the current working directory and are overwritten at each run.
Project structure
```text
.
├── script.py
├── mapping.sam
├── README.md
├── fully_mapped_reads.fasta
├── partially_mapped_reads.fasta
├── unmapped_reads.fasta
├── secondary_alignments.fasta
├── supplementary_alignments.fasta
├── reads_summary.txt
├── outputTable_cigar.txt
├── Final_Cigar_table.txt
├── reads_graph.png
├── mapq_graph.png
├── chromosomes_graph.png
└── read_distributionReference.png
```
Results

Analysis of `mapping.sam` (351,330 alignments):
Category	Alignments	% of primary alignments
Fully mapped	349,968	99.61 %
Partially mapped	47	0.01 %
Unmapped	1,315	0.37 %
Secondary	0	–
Supplementary	0	–
Total	351,330	
Most primary alignments are fully mapped. A smaller number are unmapped, while only 47 are partially mapped. No secondary or supplementary alignments were found in this dataset.

Graphs

Read classification: proportion of fully mapped, partially mapped and unmapped alignments.
![Read classification](reads_graph.png)
MAPQ distribution: most alignments have a MAPQ score between 60 and 254.
![MAPQ distribution](mapq_graph.png)
Chromosome distribution: number of mapped alignments per reference sequence. All mapped alignments belong to the reference named `Reference`.
![Chromosome distribution](chromosomes_graph.png)
Read distribution along the reference: read starting positions are fairly evenly distributed across the reference, with small differences between the 100,000 bp windows.
![Read distribution along the reference](read_distributionReference.png)

Output files

File	Content

`fully_mapped_reads.fasta`	Sequences of fully mapped reads

`partially_mapped_reads.fasta`	Sequences of partially mapped reads

`unmapped_reads.fasta`	Sequences of unmapped reads

`secondary_alignments.fasta`	Sequences of secondary alignments

`supplementary_alignments.fasta`	Sequences of supplementary alignments

`reads_summary.txt`	Count per read category

`outputTable_cigar.txt`	One line per alignment: read name and the percentage of each CIGAR operation, separated by semicolons

`Final_Cigar_table.txt`	Average percentage of each CIGAR operation over all alignments

`reads_graph.png`	Read classification graph

`mapq_graph.png`	MAPQ distribution graph

`chromosomes_graph.png`	Chromosome distribution graph

`read_distributionReference.png`	Read distribution along the reference

`flagtable.csv`	Table of flags and their interpretation

Limitations

Classification relies on FLAG and CIGAR information only; it does not provide a complete assessment of alignment quality.
Read distribution is based on read starting positions only, so it does not show the exact coverage of the reference.
Chromosome counts include secondary and supplementary alignments, unlike the primary read classification.

For more information on this format:

https://en.wikipedia.org/wiki/SAM_(file_format)

Yuansheng Liu, Xiangzhen Shen, Yongshun Gong, Yiping Liu, Bosheng Song, Xiangxiang Zeng, Sequence Alignment/Map format: a comprehensive review of approaches and applications, Briefings in Bioinformatics, Volume 24, Issue 5, September 2023, bbad320, https://doi-org.docelec.univ-lyon1.fr/10.1093/bib/bbad320

https://sequencing.qcfail.com/articles/mapq-values-are-really-useful-but-their-implementation-is-a-mess/
