#!/bin/bash

# Set up SIFT4G
cd /home/paiges/scratch/Hamlets/scripts/
git clone --recursive https://github.com/rvaser/sift4g.git sift4g
cd sift4g/
make

# Download and prepare UniProt database
cd /home/paiges/scratch/Hamlets/scripts/
mkdir sift_db
cd sift_db
wget https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref90/uniref90.fasta.gz
gunzip uniref90.fasta.gz

# Clone SIFT4G_Create_Genomic_DB
cd /home/paiges/scratch/Hamlets/scripts/
git clone https://github.com/pauline-ng/SIFT4G_Create_Genomic_DB.git

echo "SIFT4G setup and UniProt database download completed."
