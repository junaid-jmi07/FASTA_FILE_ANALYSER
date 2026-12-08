# FASTA_FILE_ANALYSER
# Codon Translator & DNA Sequence Analyzer

A comprehensive C++17 command-line bioinformatics application for DNA sequence analysis, codon translation, ORF detection, molecular scanning, and protein physicochemical characterization.

## Overview

The Codon Translator & DNA Sequence Analyzer is designed to perform multiple sequence-analysis operations through a menu-driven command-line interface.

It accepts FASTA files and raw DNA/RNA sequences and generates detailed analysis reports in CSV, HTML, and PDF formats.

## Features

### 1. Sequence Composition Analysis
- Nucleotide frequency and percentage
- GC and AT content
- GC skew and AT skew
- AT/GC ratio
- Melting temperature estimation
- Sliding-window GC profile

### 2. Strand Operations
- Complementary DNA strand
- Reverse complement
- DNA-to-mRNA transcription
- Sequence slicing

### 3. Codon Analysis
- Codon display
- Codon frequency
- Frequency per 1000 codons
- Relative synonymous codon usage (RSCU)

### 4. Translation & ORF Analysis
- Six-frame translation
- Standard genetic code
- Vertebrate mitochondrial genetic code
- Bacterial and archaeal genetic code selection
- Start and stop codon detection
- Open Reading Frame (ORF) detection

### 5. Molecular Biology Analysis
- Restriction enzyme site detection
- Custom IUPAC motif scanning
- Preset regulatory motif scanning
- CpG island detection

### 6. Protein Analysis
- Amino acid composition
- Molecular weight estimation
- Isoelectric point (pI)
- Net charge at pH 7.4
- GRAVY score
- Residue classification

### 7. Report Generation
- CSV export
- HTML report with SVG visualizations
- Multi-page PDF report
- Export all report formats

## Technologies

- C++17
- Standard Template Library (STL)
- File handling and stream processing
- Object-oriented programming
- Bioinformatics algorithms

## Requirements

- C++ compiler supporting C++17
- GCC, MinGW, or Clang

No external C++ libraries are required.

## Installation and Usage

Clone the repository:

```bash
git clone https://github.com/YOUR_USERNAME/DNA-Sequence-Analyzer.git
```

Enter the project directory:

```bash
cd DNA-Sequence-Analyzer
```

Compile the program:

```bash
g++ -std=c++17 -O2 -Wall -Wextra main.cpp -o dna_analyzer
```

Run the application:

```bash
./dna_analyzer
```

On Windows:

```bash
dna_analyzer.exe
```

## Batch Analysis

Analyze a FASTA file and export all reports:

```bash
./dna_analyzer examples/sample.fasta --report all
```

Export a specific format:

```bash
./dna_analyzer examples/sample.fasta --report html
```

Other available options:

```bash
./dna_analyzer --help
```

Select a genetic code:

- `--table 1` Standard
- `--table 2` Vertebrate Mitochondrial
- `--table 11` Bacterial and Archaeal

Set the minimum ORF length:

```bash
./dna_analyzer examples/sample.fasta --min-orf 10
```

## Example Input

The application accepts FASTA-formatted sequences.

```fasta
>Sample_DNA
ATGGCTGCTGCTGCTGCTGCTGCTGCTGCTTAA
```

## Project Structure

```text
DNA-Sequence-Analyzer/
├── main.cpp
├── README.md
├── LICENSE
├── .gitignore
├── examples/
├── docs/
└── screenshots/
```

## Applications

This project demonstrates computational approaches used in:

- DNA sequence characterization
- Gene and ORF identification
- Codon usage analysis
- Restriction site analysis
- Motif identification
- Protein sequence characterization

## Author

**Junaid Alam**

MSc Bioinformatics

## Disclaimer

This software is an educational and research-oriented bioinformatics tool. Its computational predictions should be independently validated before being used in biological or clinical decision-making.
