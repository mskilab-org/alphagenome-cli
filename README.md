# AlphaGenome CLI

A command-line tool to annotate variants from a VCF file that are near specified genes using the AlphaGenome API.

## Installation

To install the AlphaGenome CLI, you can clone this repository and install it using pip. It's recommended to do this within a virtual environment.

```bash
# Clone the repository (replace with your actual URL)
git clone https://github.com/your-username/alphagenome-cli.git
cd alphagenome-cli

# Create and activate a virtual environment (optional but recommended)
python3 -m venv venv
source venv/bin/activate

# Install the package
pip install .
```

After installation, the `alphagenome` command will be available in your shell. For development, you can use `pip install -e .` to install in "editable" mode.

## Prerequisites

Before using the tool, you need an AlphaGenome API key. You can provide it in two ways:

1.  As a command-line argument: `--api-key YOUR_API_KEY`
2.  As an environment variable: `export ALPHAGENOME_API_KEY=YOUR_API_KEY`

## Usage

Here is the basic usage of the `alphagenome` command:

```bash
alphagenome --vcf /path/to/your.vcf --genes "GENE1,GENE2" --ontology "CL:0000236" --output results.json
```

### Options

- `--vcf`: (Required) Path to the input VCF file.
- `--genes`: (Required) Comma-separated list of gene names (e.g., "BRCA1,TP53").
- `--ontology`: (Required) A single ontology term (e.g., "CL:0000236").
- `--reference`: Reference genome of the VCF file. Choices are `hg19` or `hg38`. (Default: `hg38`)
- `--api-key`: AlphaGenome API key. Can also be set via the `ALPHAGENOME_API_KEY` environment variable.
- `--output`: Output file path for JSON results. (Default: stdout)
- `--fold-change`: If provided, filters results by this RNA-seq fold-change threshold.
- `--downsample-rate`: Rate for downsampling output arrays. (Default: 256)
- `-h`, `--help`: Show the help message and exit.

### Example

```bash
alphagenome \
    --vcf my_variants.vcf \
    --genes "MYC,BCL2" \
    --ontology "CL:0000084" \
    --reference hg38 \
    --api-key "YOUR_SECRET_API_KEY" \
    --output myc_bcl2_analysis.json \
    --fold-change 1.5
```
This will process `my_variants.vcf`, find variants near MYC and BCL2, run the AlphaGenome prediction for the T-cell ontology, filter for results with at least a 1.5 fold-change in RNA-seq, and save the output to `myc_bcl2_analysis.json`.

## Credits

This tool is a wrapper for the AlphaGenome model.

- **Repository**: [https://github.com/google-deepmind/alphagenome](https://github.com/google-deepmind/alphagenome)
- **Preprint**: [https://www.biorxiv.org/content/10.1101/2025.06.25.661532v1](https://www.biorxiv.org/content/10.1101/2025.06.25.661532v1)
