from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import SeqIO

sequences = list(SeqIO.parse(
    "representative_sequences.fasta",
    "fasta"
))

print("Number of sequences:", len(sequences))

print(sequences[0].id)


aa_sequences = []   # List to store output amino-acid SeqRecord objects

for record in sequences:
    dna_seq = record.seq   # Nucleotide sequence from the FASTA record
    best_orf = ""          # Will store the longest ORF found across all frames
    best_frame = None

    # Translate sequence in all three forward reading frames
    for frame in range(3):
        # Translate starting at this frame; keep stop codons (to_stop=False)
        protein = dna_seq[frame:].translate(to_stop=False)

        fragments = str(protein).split("*")

        # Find the longest continuous amino-acid stretch (longest ORF) in this frame
        longest_in_frame = max(fragments, key=len)

        # If this ORF is longer than the best one we've seen so far, store it
        if len(longest_in_frame) > len(best_orf):
            best_orf = longest_in_frame
            best_frame = frame

    # Convert the longest ORF string back into a Seq object
    best_protein = Seq(best_orf)

    start = record.description.find("[organism=") + len("[organism=")
    end = record.description.find("]", start)
    latin_name = record.description[start:end].replace(" ", "_")

    # Create a new SeqRecord containing the longest ORF for this sequence
    aa_record = SeqRecord(
        best_protein,
        id=record.id,
        name=latin_name,
        description=record.description,
        annotations={
            "type": "longest ORF", "frame": best_frame
        }
    )

    aa_sequences.append(aa_record)

SeqIO.write(aa_sequences, "translated.fas", "fasta")
