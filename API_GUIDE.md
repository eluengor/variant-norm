#  REST API Guide for GP2 Pipeline


## 1. Prerequisites

To run this script, you need:

- **Python 3.+**.

- **pandas**.

- **requests**.

- **argparse** (built-in).

- **concurrent.futures** (built-in).

**Internet access** is also required to connect to the API.

## 2. Use

To process a single file:

```Bash

python normalized_variants.py --input_csv data/my_variants.csv --output_csv results/normalized_variants.csv
Batch Processing
To process multiple files in a directory using a Linux/macOS terminal:
```
If you have multiple CSV files in a directory:

```bash
for file in data/*.csv; do 
    filename=$(basename "$file")
    python normalized_variants.py --input_csv "$file" --output_csv "data/normalized_$filename"
done
```

**Ensure the output directory exists before running the command**.

## 3. Configuration

The script uses `ThreadPoolExecutor` to handle parallel API requests. The default is set to ***16 threads***.

To optimize this for your specific computer:

- Windows: Task Manager > Performance > Logical Processors.

- Linux/Mac: Run `nproc` or `sysctl -n hw.ncpu`.

Update the `MAX_WORKERS` variable at the top of the script:

```Python

MAX_WORKERS = 16  # Adjust based on your CPU threads
```

## 4. Input and Output Formats

Your input CSV must contain these exact column names:

- **chromosome**: chromosome name/number.

- **position**: genomic position.

- **counted_allele**: reference allele.

- **alt_allele**: alternative allele.

- **snp_list_id**: aminoacid change.



The final CSV will be sorted and contain:


`gene_name`, `HGVSc`, `HGVSp`, `chromosome`, `position`, `ref_allele`, `alt_allele`.