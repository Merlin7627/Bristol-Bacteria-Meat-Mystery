# Comparing bacteria from eight Bristol food outlets

For this coursework, I compared 100 bacterial DNA sequences from meat samples in a simulated food-poisoning investigation. I wanted to find out which bacteria were present and whether any group came from just one or two outlets.

## How to run the code

I used Git Bash on Windows, R 4.5.0 with `ape` (5.8-1), `cluster` (2.1.8.1) and `ggplot2` (3.5.2), and Python 3.13.5 with Biopython 1.88.

Install the R packages in the R console:

```r
install.packages(c("ape", "cluster", "ggplot2"))
```

Open Bash in the folder containing this README and run the commands below in order. Script 03 uses the DNA alignment already saved in this repository. Script 04 produces the five proteins for the web searches.

```bash
python -m pip install -r requirements.txt
bash scripts/01_prepare_fasta.sh
Rscript scripts/02_combine_fasta.R
Rscript scripts/03_cluster_sequences.R
python scripts/04_predict_orfs.py
```

## What I did and why

**Prepare and align the DNA.** I used Bash to add the outlet to each sequence name, for example `outlet_02_seq077`. This let me trace each sequence back to its sample after combining the files in R. I uploaded `all_sequences.fasta` to Clustal Omega, selected DNA and downloaded the aligned FASTA. Script 03 uses the saved alignment in `inputs/dna_alignment.fasta`. [Clustal Omega](https://www.ebi.ac.uk/jdispatcher/msa/clustalo)

**Find the groups.** In R, I calculated raw and JC69 DNA distances and used JC69 for the PCoA. I plotted the first two axes so I could see the pattern, but used the first ten axes for k-means to keep more of the differences between sequences. I tried 2–10 groups with 25 starts each. Five groups had the highest mean silhouette score (0.813), meaning sequences generally fitted their own group better than the next closest one. The script uses seed 123 for the comparison and the final fit. The original comparison had no fixed seed, so some scores at other group sizes can vary.

**Choose and translate one sequence per group.** I picked the sequence with the smallest average DNA distance to the others in its group. I used its original DNA so there were no alignment gaps. Following the Python worksheet, I translated all three forward reading frames with the standard genetic code and kept the longest stretch without a stop codon. All five proteins were over 1,100 amino acids long. The longest stretch in any other forward frame was 250.

## Web steps in the assignment

**Step 5: identify the proteins and choose references.** I pasted each record from `translated.fas` into BLASTP and searched the **nr** database. All five matched the RNA polymerase beta subunit (RpoB). For each group I checked coverage, identity, E-value and species names, then downloaded four close matches using **FASTA (complete sequence)**. I kept genus names for records marked *MULTISPECIES*. The selected records are in `inputs/references/`, and the main hits are in `archive/blastp_summary.tsv`. [NCBI BLASTP](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins)

**Step 6: align the proteins.** I chose *E. coli* K-12 RpoB (P0A8V2) as the outgroup because it is the same protein from a bacterium outside the five study groups. On Phylogeny.fr, I aligned the five sample proteins, 20 references and one outgroup using **MUSCLE**.

**Step 7: build the tree.** On the same website, I used **BioNJ** with the protein alignment and downloaded the unrooted tree in Newick format. The original tree is in `archive/bionj_download.nwk`. The original protein alignment and detailed web settings are unavailable. [Outgroup FASTA](https://rest.uniprot.org/uniprotkb/P0A8V2.fasta) · [Phylogeny.fr](https://www.phylogeny.fr/)

**Root and export the tree (step 7 continued).** The downloaded Newick had two semicolons at the end and no negative branch lengths. Keep one final semicolon. Upload the tree to iTOL, select the P0A8V2 tip and choose **Tree structure → Re-root the tree here**. Use rectangular view with branch lengths on and export the full tree as SVG. The species names and blue sample labels in the report figure were added after export. [iTOL](https://itol.embl.de/upload.cgi)

## Optional scripts for reproducing the report files

These two scripts were added when the repository was organised. Script 05 prepares the 26-protein upload file and checks the saved Newick. Script 06 adds the report labels and colours to the saved iTOL SVG.

```bash
python scripts/05_prepare_tree.py
python scripts/06_annotate_export.py
```

## Check the results

To see the counts used in the report, open [archive/outlet_counts.csv](archive/outlet_counts.csv). The five groups should contain **17, 17, 22, 22 and 22 isolates**. All 17 isolates in group 1 came from two outlets (nine from outlet 01 and eight from outlet 02). Its representative matched *Staphylococcus aureus*. This made those outlets the first ones I would investigate. The sequence alone cannot tell us which food caused the illness.

When you run `Rscript scripts/03_cluster_sequences.R`, the script creates the `results/` folder and writes a new copy of the counts to `results/outlet_counts.csv`. The figures used in my report are in `figures/`.
