# Bioinformatics Programming Labs

This repository contains my solutions for Labs 2–6 from the **BME Bioinformatics Programming**.  
Each lab includes a short description, required deliverables, and example code for the assigned problem.

## Lab Index
- [**Lab 2 – Manipulating Data Types**](Lab02/README.md)  
  Practice with Python input parsing, type conversion, and basic sequence/file manipulation.

- [**Lab 3 – Protein Parameters**](Lab03/README.md)  
  Implement a class to compute molecular weight, amino acid composition, and extinction coefficients.

- [**Lab 4 – Files and Modules**](Lab04/README.md)  
  Modular Python toolkit for genome analysis: read FASTA, count nucleotides/codons/amino acids, calculate GC content.

- [**Lab 5 – k-mer Counting**](Lab05/README.md)  
  Find and count k-mers in DNA/RNA sequences, handling ambiguous bases and sorted output.

- [**Lab 6 – Find Unique (tRNA Tags)**](Lab06/README.md)  
  Identify minimal unique subsequences in mitochondrial tRNAs using Python sets and formatted alignment output.

## 🛠️ How to Run
Most scripts read from **STDIN** and write to **STDOUT**.  
Example:
```bash
cat input.fasta | python3 script.py > output.txt
```
# Lab 2 – Manipulating Data Types

**Deliverables:**
- `CoordinateMathSoln`, `seqCleaner`, `fastqParse`, `coordinateMathSoln`, `converter` 

## Summary
Practice working with Python string, integer, and float inputs.  
Covers:
- Cleaning sequence data
- Parsing FASTQ format
- Coordinate math operations
- File format conversion

All exercises run in Jupyter, focusing on input parsing and type conversion.

# Lab 3 – Protein Parameters


**Deliverables:**
- `proteinParams.py` (class-based implementation)

## Summary
Implements a **ProteinParams** class to:
- Calculate molecular weight, amino acid composition, and extinction coefficients.
- Handle multiple input sequences.
- Ignore unknown characters gracefully.

Uses Python dictionaries and class methods for modular design.

# Lab 4 – Files and Modules


**Deliverables:**
- `sequenceAnalysis.py` (NucParams, ProteinParams, FastAreader)
- `genomeAnalyzer.py` (main analysis script)

## Summary
Modular Python toolkit for sequence analysis:
- Read FASTA files from STDIN
- Count nucleotides, codons, amino acids
- Calculate GC content and codon usage
- Compare two genomes for GC%, amino acid usage, and codon bias

# Lab 5 – k-mer Counting

**Deliverables:**
- `kmerFinder.py`


## Summary
Finds and counts **k-mers** (subsequences of length k) in FASTA sequences:
- Reads input from STDIN
- Handles DNA/RNA with ambiguous bases
- Outputs sorted k-mer counts
- Uses Python dictionaries and loops for efficient counting

# Lab 6 – Find Unique (tRNA tags)

**Deliverables:**
- `findUnique.py`

## Summary
Identifies **minimal unique subsequences** in mitochondrial tRNA sequences:
- Uses Python sets for substring operations
- Removes alignment characters (`.-_`) but keeps modified bases
- Prints formatted report with each unique tag aligned under its position
- Input from STDIN, output to STDOUT, sorted by tRNA header


