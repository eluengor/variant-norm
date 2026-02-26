# Packages
import argparse
import sys
import pandas as pd
import requests
from concurrent.futures import ThreadPoolExecutor
import time
from pathlib import Path

# Maximum number of threads for parallel requests
MAX_WORKERS = 16


# Turns paths into absolute paths
def abs_paths(input_path):
    return Path(input_path).expanduser().resolve()


# Imports the arguments
def parse_arguments():
    # Create the arg parser
    parser = argparse.ArgumentParser(
        description="Normalize variant IDs from a CSV file."
        )
    # Adds the arguments
    parser.add_argument("--input_csv", type=Path, required=True,
                        help="Path to the input CSV file with variant IDs.")
    parser.add_argument("--output_csv", type=Path, required=True,
                        help="Path to the output CSV file for normalized \
                            variants.")
   
    # Parses the arguments and handle errors
    try:
        args = parser.parse_args()
    except SystemExit:
        print("\nError parsing arguments. Please provide --input_csv and \
            --output_csv.\n")
        raise SystemExit

    # Saves the arguments in variables as absolute paths
    input_csv = str(abs_paths(args.input_csv))
    output_csv = str(abs_paths(args.output_csv))

    return input_csv, output_csv


# Imports the CSV as a dataframe
def import_csv(input_csv):
    try:
        df = pd.read_csv(input_csv, low_memory=False)
        return df
    except Exception as e:
        print(f"Error reading the input CSV file: {e}")
        sys.exit(1)

# Creates a dataframe and fills it with the necessary columns for the output
def fill_input(df, input_csv):
    names = ['variant_id', 'chromosome', 'position', 'counted_allele',
             'alt_allele', 'snp_list_id']

    df_final = pd.DataFrame()

    for name in names:
        if name not in df.columns:
            print(f"Warning: La columna {name} no está en el dataframe de \
                entrada. Revisa el archivo de entrada {input_csv}.")
            sys.exit()
        else:
            pass
    df_final[['variant_id']] = None
    df_final[['chromosome']] = df[['chromosome']].copy()
    # CSV is 1-based
    df_final[['position']] = (df[['position']].astype(int) - 1).astype(str).copy() 
    df_final[['ref_allele']] = df[['counted_allele']].copy()
    df_final[['alt_allele']] = df[['alt_allele']].copy()
    # Specifies intronic variants in the HGVSp column
    df_final[['HGVSp']] = df[['snp_list_id']].where(~df['snp_list_id'].str.startswith('c.'), "INTRONIC")
    df_final[['gene_name']] = None
    df_final[['HGVSc']] = None

    return df_final


# Formats the API input -> chrom:pos:ref:alt
def normalize_ids(index, variant_row):
    chrom = variant_row['chromosome']
    pos = variant_row['position']
    ref = variant_row['ref_allele']
    alt = variant_row['alt_allele']

    df_final.loc[index,['normalized_ids']] = f"{chrom}:{pos}:{ref}:{alt}"
    
    return df_final


# Function to make the request to the Ensembl REST API and handle the response
def get_response(server, ext):
    while True:
        response = requests.get(server+ext,
                                headers={"Content-Type": "application/json"})
        
        # 429: Too Many Requests, wait a bit and try again
        if response.status_code == 429:
            time.sleep(1)
            continue

        # 200: OK, return the JSON response and the response object
        elif response.status_code == 200:
            return response.json(), response
        
        else:
            return None, response


# Takes the HGVSc format from the response JSON
# The API output has this structure:
# [
#   {"A": {
#         "hgvsc": ["NM_000546.5:c.215C>G",
#             "ENST00000269305.7:c.215C>G"],
#         "hgvsp": ["NP_000537.3:p.Pro72Arg",
#             "ENSP00000269305.3:p.Pro72Arg"],
#         "id": ["rs123456",
#             "CM1611218"]
#         }
#   }
# ]
# --------------------------------------------------------
def get_HGVSc(response_json):

    if not response_json or not isinstance(response_json, list):
        return None
    
    allele_key = None
    if isinstance(response_json[0], dict):
        allele_key = next(iter(response_json[0].keys()))

    elif allele_key is None:
        return None
    
    HGVSc_list = response_json[0][allele_key].get('HGVSc', [])

    if HGVSc_list:
        return HGVSc_list[0]
    else:
        return None


# Extracts the HGVSc annotation from the response
def get_ensembl(index, row, server):

    result = {
        'index': index,
        'HGVSc': None,
        'variant_id': row['variant_id'],
        'ref_allele': row['ref_allele'],
        'alt_allele': row['alt_allele']
    }
    
    id = row['variant_id']
    ext = f"/variant_recoder/human/{id}"
    r_json, r = get_response(server, ext)

    # 200: OK, returns info
    if r.status_code == 200:
        result['HGVSc'] = get_HGVSc(r_json)
        return result

    # 400: Bad Request, try changing the alleles in the ID and trying again
    elif r.status_code == 400:
        alt_id = str(
            f"{row['chromosome']}:"
            f"{row['position']}:"
            f"{row['alt_allele']}:"
            f"{row['ref_allele']}"
        )
        ext = f"/variant_recoder/human/{alt_id}"
        r_json, r = get_response(server, ext)

        # If found, returns the info but with the alt_id and swapped alleles
        if r.status_code == 200:
            result.update({
                "HGVSc": get_HGVSc(r_json),
                "variant_id": alt_id,
                "ref_allele": row["alt_allele"],
                "alt_allele": row["ref_allele"]
            })
            return result

        # If not found with either ID, documents the failure
        elif r.status_code == 400:
            result.update({
                "variant_id": id,
                "alt_id_tried": alt_id,
                "status": f"No se encontró la variante con ninguno de los dos alelos",
                "status_code": 400
            })
            return result
        
    # If the status code is something else, documents the failure
    else:
        result.update({
            "variant_id": id,
            "status": f"Código de estado inesperado (ni 200 ni 400)",
            "status_code": r.status_code
        })
        return result


# Takes the gene name making a request to another server of Ensembl REST API
def get_gene_name(index, HGVSc, server):
    
    result = {
        'index': index,
        'gene_name': None
    }
    # Removes the version number
    ensembl_id = HGVSc.split(":")[0].split(".")[0]

    if ensembl_id is None:
        return result
    
    else:
        ext = f"/lookup/id/{ensembl_id}"
        r_json, r = get_response(server, ext)
    
    # This is the structure of the response JSON for this request:
    # {
    # "version": 15,
    # "canonical_transcript": "ENST00000646891.2",
    # "strand": -1,
    # "assembly_name": "GRCh38",
    # "object_type": "Gene",
    # "display_name": "BRAF",
    # "logic_name": "ensembl_havana_gene_homo_sapiens",
    # "seq_region_name": "7",
    # "description": "B-Raf proto-oncogene, serine/threonine kinase [Source:HGNC Symbol;Acc:HGNC:1097]"
    # }

        if r.status_code == 200:
            gene_name = r_json.get('display_name', None)
            result['gene_name'] = gene_name.split('-')[0]
            return result
        
        else:
            return result




if __name__ == "__main__":

    input_csv, output_csv = parse_arguments()

    df = pd.read_csv(input_csv, low_memory=False)

    df_final = fill_input(df, input_csv)

    for index, row in df_final.iterrows():
        df_final = normalize_ids(index, row)
    
    fails_list = []
    server = "https://rest.ensembl.org"

    # Uses ThreadPoolExecutor for parallelizing the requests
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {
            executor.submit(get_ensembl, index, row, server): index
            for index, row in df_final.iterrows()
        }

        for future in futures:
            result = future.result()

            if result['HGVSc'] is not None:
                index = result['index']
                HGVSc_value = result['HGVSc']

                if HGVSc_value:
                    df_final.loc[index, 'HGVSc'] = HGVSc_value
                    df_final.loc[index, 'variant_id'] = result['variant_id']
                    df_final.loc[index, 'ref_allele'] = result['ref_allele']
                    df_final.loc[index, 'alt_allele'] = result['alt_allele']

            else:
                index = result['index']
                fails_list.append({
                    "variant_id": result['variant_id'],
                    "alt_id_tried": result.get('alt_id_tried', None),
                    "status": result.get('status', 'unknown error'),
                    "status_code": result.get('status_code', None)
                })

    df_fails = pd.DataFrame(fails_list) if fails_list else pd.DataFrame()


    # Same for the gene names
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:

        futures = {
            executor.submit(get_gene_name, index, row['HGVSc'], server)
            for index, row in df_final.iterrows()
        }

        for future in futures:
            result = future.result()
        
            if result['gene_name'] != None:
                df_final.loc[result['index'], 'gene_name'] = result['gene_name']

    # Exports the CSV and/or fails
    df_final_sorted = df_final[['gene_name', 'HGVSc', 'HGVSp', 'chromosome', 'position', 'ref_allele', 'alt_allele']]
    df_final_sorted.to_csv(
        output_csv, 
        index=False, 
        sep=',', 
        encoding='utf-8')

    if not df_fails.empty:
        fails_output_csv = output_csv.replace('.csv', '_fails.csv')
        df_fails.to_csv(
            fails_output_csv,
            index=False,
            sep=',',
            encoding='utf-8')


