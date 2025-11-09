# Hydrophobicity Plotter (Multi Window)

**Author:** Crispin Joe Kenslin A  
**GitHub:** [www.github.com/crispinjoekenslin-25](https://www.github.com/crispinjoekenslin-25)  
**LinkedIn:** Crispin Joe Kenslin A  

---

## Overview

**Hydrophobicity Plotter** is a Python command-line tool designed to calculate and visualize the hydrophobicity of protein sequences using the **Kyte-Doolittle hydropathy scale**. It generates smoothed hydropathy plots for multiple window sizes, saving results both as individual PNG images and a consolidated PDF for easy comparison.

This tool is particularly useful for analyzing hydrophobic or hydrophilic regions in protein sequences, which can inform structural and functional predictions.

---

## Features

- Supports FASTA (`.fasta`, `.fa`) files with single or multiple sequences.  
- Calculates hydropathy scores using the **Kyte-Doolittle scale**.  
- Supports multiple smoothing window sizes (5, 7, 9, 11, 13 by default).  
- Generates publication-ready plots:
  - Individual PNG files per sequence  
  - Combined PDF with all plots  
- Handles multiple files and sequences interactively via the CLI.  
- Detects invalid residues and skips problematic sequences.  

---

## Requirements

- Python 3.8+  
- Biopython  
- Matplotlib  

Install dependencies using pip:

```bash
pip install biopython matplotlib
Usage
Place your FASTA files in the same directory as the script.

Run the script:

bash
Copy code
python hydrophobicity_plotter.py
If multiple FASTA files are detected, you will be prompted to select which files to process.

You can choose individual files by number or type all to select all files.

If a file contains multiple sequences, you can select sequences individually or choose all.

The script calculates hydropathy scores, smooths them with multiple window sizes, and generates plots.

Output
Output is saved in an outputs folder:

Individual PNG plots for each sequence

Combined PDF file all_plots.pdf containing all plots

Hydrophobicity plots include:

X-axis: Residue number

Y-axis: Hydropathy score

Max and Min values highlighted

Smoothed curves for different window sizes

Kyte-Doolittle Hydropathy Scale
Amino Acid	Score
I	4.5
V	4.2
L	3.8
F	2.8
C	2.5
M	1.9
A	1.8
G	-0.4
T	-0.7
S	-0.8
W	-0.9
Y	-1.3
P	-1.6
H	-3.2
E	-3.5
Q	-3.5
D	-3.5
N	-3.5
K	-3.9
R	-4.5

Notes
Invalid characters in sequences (non-standard amino acids) are skipped.

Plot width adjusts dynamically based on sequence length for better visualization.

Red lines indicate zero hydropathy and the global max/min values.