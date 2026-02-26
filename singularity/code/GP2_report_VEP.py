# Import packages
import argparse
import pandas as pd
import subprocess
from cyvcf2 import VCF
import csv
from pathlib import Path


# Turns paths into absolute paths
def abs_paths(input_path):
    return Path(input_path).expanduser().resolve()

# Imports the arguments
def parse_arguments():
    # Create the arg parser
    parser = argparse.ArgumentParser(
        description="Gets paths to input and output CSV files, to the fasta \
        reference file and the VEP singularity image."
        )
   
    # Adds the arguments
    parser.add_argument("--input_csv", type=Path, required=True,
                        help="Path to the input CSV file with variant IDs.")
    parser.add_argument("--output_csv", type=Path, required=True,
                        help="Path to the output CSV file for normalized \
                            variants.")
    parser.add_argument("--fasta", type=Path, required=False,
                        help="Path to the reference fasta file for VEP annotation.")
    parser.add_argument("--vep_singularity", type=Path, required=True,
                        help="Path to the VEP singularity image. If not provided, \
                            the default singularity image will be used.")
   
    # Parses the arguments and handle errors
    try:
        args = parser.parse_args()
    except:
        raise SystemExit

    # Saves the arguments in variables as absolute paths
    input_csv = str(abs_paths(args.input_csv))
    output_csv = str(abs_paths(args.output_csv))
    fasta_file = str(abs_paths(args.fasta if args.fasta else "~/.vep/homo_sapiens/115_GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa"))
    vep_singularity = str(abs_paths(args.vep_singularity))

    if not Path(vep_singularity).exists():
        raise SystemExit(
            f"VEP singularity image not found: {vep_singularity}. "
            "Provide it with --vep_singularity."
        )

    # Returns the absolute paths
    return input_csv, output_csv, fasta_file, vep_singularity


# Imports the CSV as a dataframe
def import_csv(input_csv):
    df = pd.read_table(input_csv, sep=',', low_memory=False)

    df_vcf = pd.DataFrame()
    df_vcf['#CHROM'] = df['chromosome']
    df_vcf['POS'] = df['position']
    df_vcf['REF'] = df['counted_allele']
    df_vcf['ALT'] = df['alt_allele']

    return df_vcf


# Exports the CSV as a TSV
def export_tsv(df, input_csv):
    output_tsv = input_csv.replace('.csv', '.tsv')
    df.to_csv(output_tsv, index=False, sep='\t')

    return output_tsv


# Converts the TSV to VCF format
def tsv_to_vcf(input_tsv, fasta_file):
    try:
        vcf = subprocess.run(
            ["bcftools", "convert", "--tsv2vcf", input_tsv, "--fasta-ref", 
             fasta_file, "--columns", "CHROM,POS,REF,ALT", "-o", 
             input_tsv.replace(".tsv", ".vcf")],
            capture_output=True,
            text=True,
            check=True
        )

    # Exits the program if there is an error
    except subprocess.CalledProcessError as e:
        print(f"Error converting TSV to VCF: {e.stderr}")
        raise SystemExit
    
    # Returns the path to the output VCF file
    return input_tsv.replace(".tsv", ".vcf")


# Fixes the alleles in the VCF file
def fix_vcf(vcf, fasta_file, input_csv):
    try:
        vcf_fixed = subprocess.run(
            ["bcftools", "+fixref", vcf, "-Ov", "-o",
             input_csv.replace(".csv", ".fixed.vcf"), "--", "-f",
             fasta_file, "-m", "ref-alt"],
            capture_output=True,
            text=True,
            check=True
        )

    # Exits the program if there is an error
    except subprocess.CalledProcessError as e:
        print(f"Error fixing VCF: {e.stderr}")
        raise SystemExit
    
    # Returns the path to the fixed VCF file
    return input_csv.replace(".csv", ".fixed.vcf")


# Runs VEP annotation on the fixed VCF file
def run_vep(vcf, vep_singularity, fasta_file):
    vep_output = vcf.replace(".fixed.vcf", ".output_VEP.vcf")
    try:
        vep = subprocess.run(
            ["apptainer", "exec", vep_singularity, "vep",
             "--cache", "--offline", "--hgvs", "--biotype", "--regulatory",
             "--pick", "--pick_order", "canonical,tsl,biotype,rank,ccds,length",
             "--protein", "--symbol", "--variant_class", "--canonical",
             "--format", "vcf", "--vcf", "--force_overwrite", "--no_stats",
             "--fasta", fasta_file,
             "--input_file", vcf, 
             "--output_file", vep_output,
             ],
            capture_output=True,
            text=True,
            check=True
        )

    # Exits the program if there is an error
    except subprocess.CalledProcessError as e:
        print(f"Error running VEP: {e.stderr}")
        raise SystemExit

    # Returns the path to the VEP output VCF file
    return vep_output


# Extracts the VEP annotation and saves it as a CSV file
def vcf_to_csv(vcf, output_file):

    with open(output_file, 'w', newline='') as f:
        writer = csv.writer(f)

        writer.writerow([
            'Gene',
            'Transcript',
            'HGVSc',
            'HGVSp',
            'Protein_consequence',
            'Impact',
            'Chromosome',
            'Position',
            'Reference_allele',
            'Alternative_allele'
        ])

        for i,variant in enumerate(vcf):
            csq_data = variant.INFO.get('CSQ').split('|')
            # ['C', 'missense_variant', 'MODERATE', 'PARK7', 'ENSG00000116288', 'Transcript', 'ENST00000338639', 'protein_coding', '2/7', '', 'ENST00000338639.10:c.29T>C', 'ENSP00000340278.5:p.Leu10Pro', '135', '29', '10', 'L/P', 'cTg/cCg', '', '', '1', '', 'SNV', 'HGNC', 'HGNC:16369', 'YES', 'ENSP00000340278', '', '', '', '', '', '']
            writer.writerow([
                csq_data[3],
                csq_data[6],
                csq_data[10].split(':')[1] if csq_data[10] else '',
                csq_data[11].split(':')[1] if csq_data[11] else '',
                csq_data[1],
                csq_data[2],
                variant.CHROM,
                variant.POS,
                variant.REF,
                variant.ALT[0]
            ])



if __name__ == "__main__":
    # Get the paths to the files
    input_csv, output_csv, fasta_file, vep_singularity = parse_arguments()

    # Import the CSV as a dataframe
    df_vcf = import_csv(input_csv)

    # Export the CSV as a TSV
    tsv_path = export_tsv(df_vcf, input_csv)

    # Convert the TSV to VCF format
    vcf = tsv_to_vcf(tsv_path, fasta_file)

    # Fix the alleles in the VCF file
    vcf_fixed = fix_vcf(vcf, fasta_file, input_csv)

    # Run VEP annotation on the fixed VCF file
    vep = run_vep(vcf_fixed, vep_singularity, fasta_file)

    # Extract the VEP annotation and save it as a CSV file
    vcf_to_csv(VCF(vep), output_csv)