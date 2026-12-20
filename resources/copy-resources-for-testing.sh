#!/bin/bash
set -euo pipefail

# Create necessary directories
mkdir -p tests/snakemake/resources/reference
mkdir -p tests/snakemake/resources/ag-vampir
mkdir -p tests/snakemake/config
mkdir -p tests/snakemake/workflow/lib
mkdir -p tests/snakemake/docs

# Download and process AgamP4 reference genome from Ensembl Metazoa
# (VectorBase release-66 direct download URL now returns 404).
# Strip header descriptions so contig IDs match the bundled AgamP4.12 GFF3.
curl -fsSL https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/anopheles_gambiae/dna/Anopheles_gambiae.AgamP4.dna.toplevel.fa.gz \
  | gunzip -c \
  | sed 's/ .*//' \
  > tests/snakemake/resources/reference/AgamP4.fa

# Copy configuration files
cp config/ag-vampir.bed tests/snakemake/config/ag-vampir.bed

# Copy resource files
cp resources/ag-vampir/* tests/snakemake/resources/ag-vampir/.

# Copy documentation
cp -r docs/ tests/snakemake/.

# Copy workflow tools
cp -r workflow/lib tests/snakemake/workflow/

echo "Local test environment setup complete!"
