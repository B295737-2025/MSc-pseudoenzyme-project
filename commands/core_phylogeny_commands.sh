# MAFFT
mafft --localpair --maxiterate 1000 input.fasta > alignment.fasta

# ClipKIT
clipkit alignment.fasta -m smart-gap -o alignment_clipkit.fasta

# IQ-TREE2
iqtree2 -s alignment.fasta -m MFP -B 1000 -alrt 1000 -nt 2
iqtree2 -s alignment_clipkit.fasta -m MFP -B 1000 -alrt 1000 -nt 2
