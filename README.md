# Variant Annotation Pipeline

## Description

This script was developed to address the need for standardized and automated annotation of genetic variants, bridging the gap between raw data reports and clinical interpretation. By providing an automated and reproducible pipeline, this tool simplifies the processing of variant-heavy CSV files, ensuring that genetic data is consistent, normalized, and easy to comprehend from a medical and research perspective.


## Installation

To set up the working environment for the method you use, use the provided YML file with Conda or Mamba.

## Use

This pipeline is split into two versions depending on your needs:

- Singularity/Apptainer Version: best for high-throughput analysis and HPC clusters. [View Singularity Guide](/SINGULARITY_GUIDE.md).
- REST API Version: best for quick tests or environments where you cannot store large cache files. [View API Guide](/API_GUIDE.md).

Before running the scripts, ensure you create the output directories:

```bash
mkdir -p API/results singularity/results
```

## License

MIT License

Copyright (c) 2026 Ester Luengo Rodríguez

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
