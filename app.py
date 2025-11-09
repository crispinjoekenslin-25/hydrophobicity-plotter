import os
import re
from Bio import SeqIO
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ===========================
# Hydropathy scoring
# ===========================
h_score = {
    'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5,
    'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8,
    'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5,
    'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5
}

# ===========================
# .
# Banner
# ===========================
# ANSI colors
GREEN = "\033[38;5;120m"
PINK = "\033[38;5;201m"
RESET = "\033[0m"

# ===========================
# CLI Banner
# ===========================
print(f"{GREEN}" + "="*50 + f"{RESET}")
print(f"{GREEN}Hydrophobicity Plotter (Multi Window){RESET}")
print(f"{GREEN}Created by: Crispin Joe Kenslin A{RESET}")
print(f"{GREEN}" + "="*50 + f"{RESET}")
print(f"Note: This app uses the{PINK} Kyte-Doolittle hydropathy scale{RESET} for scoring amino acids.\n")
print("Paste the sequences in .fasta or .fa in the same folder as this file.")

# ===========================
# Detect FASTA files in current folder
# ===========================
fasta_files = [f for f in os.listdir() if f.lower().endswith(('.fasta','.fa'))]
if not fasta_files:
    print("No FASTA files found in current folder. Exiting...")
    exit()

# Multiple file selection
if len(fasta_files) > 1:
    print("\nDetected FASTA files:")
    for i, f in enumerate(fasta_files, 1):
        print(f"{i}. {f}")
    sel = input("Enter file numbers separated by commas (or 'all' for all files): ").strip()
    if sel.lower() == "all":
        selected_files = fasta_files
    else:
        try:
            indices = [int(x)-1 for x in sel.split(",")]
            selected_files = [fasta_files[i] for i in indices]
        except:
            print("Invalid selection. Exiting...")
            exit()
else:
    selected_files = fasta_files

# ===========================
# Prepare output folder and PDF
# ===========================
output_folder = "outputs"
os.makedirs(output_folder, exist_ok=True)
pdf_path = os.path.join(output_folder, "all_plots.pdf")
pdf = PdfPages(pdf_path)

# Helper to sanitize filenames
def sanitize_filename(name):
    return re.sub(r'[\\/*?:"<>| ]', "_", name)

# ===========================
# Plotting function
# ===========================
def plot_and_save(seq, header, smoothed_data, global_max, global_min):
    x = range(len(seq))
    
    # Dynamic figure width based on sequence length, clamped for publication-friendly rectangle
    width_per_residue = 0.15
    fig_width = max(8, min(16, len(seq) * width_per_residue))
    fig_height = 6
    
    plt.figure(figsize=(fig_width, fig_height))

    for w, scores in smoothed_data.items():
        plt.plot(x, scores, label=f"Window = {w}", alpha=0.8)

    plt.axhline(y=0, color="red", linestyle="--")
    plt.axhline(y=global_max, color='red')
    plt.axhline(y=global_min, color='red')

    interval = max(1, len(seq) // 20)
    plt.xticks(ticks=x[::interval], labels=[str(i+1) for i in x[::interval]])

    plt.xlabel("Residue Number")
    plt.ylabel("Hydropathy Score")
    plt.title(f"Hydrophobicity Plot - {header}")

    plt.text(x[min(10,len(x)-1)], global_max, f"Max: {global_max:.2f}", color='black', va='bottom', ha='right', fontsize=9)
    plt.text(x[min(10,len(x)-1)], global_min, f"Min: {global_min:.2f}", color='black', va='top', ha='right', fontsize=9)

    plt.legend()
    plt.grid(True)

    # Save to PDF
    pdf.savefig()
    plt.close()

    # Save individual PNG
    safe_name = sanitize_filename(header)
    img_path = os.path.join(output_folder, f"{safe_name}.png")
    plt.figure(figsize=(fig_width, fig_height))
    for w, scores in smoothed_data.items():
        plt.plot(x, scores, label=f"Window = {w}", alpha=0.8)
    plt.axhline(y=0, color="red", linestyle="--")
    plt.axhline(y=global_max, color='red')
    plt.axhline(y=global_min, color='red')
    plt.xticks(ticks=x[::interval], labels=[str(i+1) for i in x[::interval]])
    plt.xlabel("Residue Number")
    plt.ylabel("Hydropathy Score")
    plt.title(f"Hydrophobicity Plot - {header}")
    plt.text(x[min(10,len(x)-1)], global_max, f"Max: {global_max:.2f}", color='black', va='bottom', ha='right', fontsize=9)
    plt.text(x[min(10,len(x)-1)], global_min, f"Min: {global_min:.2f}", color='black', va='top', ha='right', fontsize=9)
    plt.legend()
    plt.grid(True)
    plt.savefig(img_path)
    plt.close()



# ===========================
# Main processing
# ===========================
window_sizes = [5,7,9,11,13]

for fasta_file in selected_files:
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    if len(sequences) > 1:
        print(f"\nFile '{fasta_file}' contains multiple sequences:")
        for i, seq_rec in enumerate(sequences, 1):
            print(f"{i}. {seq_rec.id}")
        sel_seq = input("Enter sequence numbers separated by commas (or 'all' for all sequences): ").strip()
        if sel_seq.lower() == "all":
            selected_seqs = sequences
        else:
            try:
                indices = [int(x)-1 for x in sel_seq.split(",")]
                selected_seqs = [sequences[i] for i in indices]
            except:
                print("Invalid selection. Skipping this file.")
                continue
    else:
        selected_seqs = sequences

    # Process each sequence
    for seq_rec in selected_seqs:
        seq_str = str(seq_rec.seq).upper()
        # Validate sequence
        if not all(res in h_score for res in seq_str):
            print(f"Skipping {seq_rec.id}: contains invalid characters.")
            continue

        h_values = [h_score[res] for res in seq_str]

        # Smooth scores for all window sizes
        smoothed_data = {}
        global_max = float("-inf")
        global_min = float("inf")
        for w in window_sizes:
            half_w = w // 2
            smoothed = []
            for i in range(len(seq_str)):
                start = max(0, i-half_w)
                end = min(len(seq_str), i+half_w+1)
                window = h_values[start:end]
                avg_score = sum(window)/len(window)
                smoothed.append(avg_score)
            smoothed_data[w] = smoothed
            global_max = max(global_max, max(smoothed))
            global_min = min(global_min, min(smoothed))

        # Plot and save
        plot_and_save(seq_str, seq_rec.id, smoothed_data, global_max, global_min)

# Close the PDF
pdf.close()

# ===========================
# Final message with colors
# ===========================
GREEN = "\033[92m"
CYAN = "\033[96m"
RESET = "\033[0m"

print(f"\n{GREEN}All plots saved in '{pdf_path}'. You can view all the plots and compare them easily. These are publication-ready plots.{RESET}")
print(f"{CYAN}Make sure to visit my GitHub at www.github.com/crispinjoekenslin-25 and LinkedIn @ Crispin Joe Kenslin A{RESET}")
