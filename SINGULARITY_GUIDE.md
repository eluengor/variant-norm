# Singularity Guide for GP2 Pipeline

This guide explains how to set up and use the Ensembl VEP container required for the GP2 Variant Annotation Pipeline and how to execute the python script.

## 1. Prerequisites
### Dependencies

To install the environment:
```bash
conda env create -f environments/GP2_environment_VEP.yml
conda activate GP2_environment_VEP
```


The project relies on the following tools (**all included in the Conda environment**):

- **Python 3.10+**

- **Pandas**.

- **bcftools**.

- **cyvcf2**.

- **Apptainer/Singularity**.

- **Requests**.

---
####  **⚠️ Requirements:** 

This script requires **Singularity 3.0 or higher**. Older versions may fail to recognize the `.sif` image format, resulting in `Unknown image format/type` or `Retval = 255` errors. This project uses Apptainer since Singularity is not updated by Conda since the 2.4.1 version. If you installed the Conda environment, ignore this.

**Python Alias**: If you are using Ubuntu 20.04+ and need to download/pull the image, ensure the python command is recognized:
```bash
# Add to your ~/.bashrc if not already there
alias python=python3
source ~/.bashrc
```
---
### VEP data
If you have not used VEP offline before, you will need to download the Singularity/Apptainer image and the VEP cache and fasta data.

```bash
apptainer pull docker://ensemblorg/ensembl-vep:latest
```
This will create `ensembl-vep_latest.sif`.

VEP requires cache files to work locally (offline) at high speed. In order to automatically download them, execute this:
```bash
apptainer exec ensembl-vep_latest.sif INSTALL.pl \
    --AUTO c --SPECIES homo_sapiens --ASSEMBLY GRCh38 \
    --DESTDIR $HOME/.vep --CACHEDIR $HOME/.vep
```
This will also download the reference fasta file, named `Homo_sapiens.GRCh38.dna.toplevel.fa.gz`.

## 2. Use

To process a single file:

```bash
python G2_report_VEP.py \
  --input_csv data/my_variants.csv \
  --output_csv results/final_report.csv \
  --vep_singularity /path/to/ensembl-vep_latest.sif \
  --fasta /path/to/reference.fasta [OPTIONAL]
```
If the fasta file path is not provided, it assumes it is: `~/.vep/homo_sapiens/115_GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa.gz`.

If you have multiple CSV files in a directory:

```bash

# Ensure the output directory exists
mkdir -p data/normalized_results

for file in data/*.csv; do
    filename=$(basename "$file")
    python G2_report_VEP.py \
      --input_csv "$file" \
      --output_csv "results/output_$filename" \
      --vep_singularity /path/to/ensembl-vep_latest.sif
done
```

## 3. Input and Output Formats

The input CSV must contain at least the following columns:

- **chromosome**: (e.g., 1, 2, X)

- **position**: genomic position.

- **counted_allele**: reference allele.

- **alt_allele**: alternative allele.


The resulting CSV will include:

- **Gene & Transcript**: gene name and transcript ID.

- **HGVSc/p**: HGVS nomenclature for coding DNA and protein.

- **Impact & Consequence**: severity and type (e.g., missense).

- **Genomic Data**: normalized chromosome, position, and alleles.
