#!/usr/bin/env python

"""
A CLI tool to annotate variants near specified genes using the AlphaGenome API.
"""
import os
import sys
import click

# Constants
ONE_MB = 2**20
SEARCH_RADIUS = ONE_MB

def get_api_key(api_key_arg):
    """Get API key from --api-key argument or environment variable."""
    if api_key_arg:
        return api_key_arg
    api_key = os.environ.get('ALPHAGENOME_API_KEY')
    if not api_key:
        raise click.UsageError(
            "AlphaGenome API key not found. "
            "Please pass it with --api-key or set the ALPHAGENOME_API_KEY environment variable."
        )
    return api_key


def get_gene_coordinates(gene_names_str, reference):
    """Get genomic coordinates for a list of gene names from a TSV file."""
    script_dir = os.path.dirname(os.path.realpath(__file__))
    if reference == 'hg38':
        gene_coords_file = os.path.join(script_dir, 'gene_coordinates_hg38.tsv')
    else:
        gene_coords_file = os.path.join(script_dir, 'gene_coordinates_hg19.tsv')

    if not os.path.exists(gene_coords_file):
        raise click.ClickException(f"Gene coordinates file not found: {gene_coords_file}")

    gene_names_to_find = {g.strip().upper() for g in gene_names_str.split(',')}
    coords = {}
    with open(gene_coords_file, 'r') as f:
        for line in f:
            if line.startswith('#'): continue
            try:
                chrom, start, end, gene_name = line.strip().split('\t')[:4]
                if gene_name.upper() in gene_names_to_find:
                    coords[gene_name.upper()] = {
                        'contig': f"chr{chrom}" if not chrom.startswith('chr') else chrom,
                        'start': int(start),
                        'end': int(end)
                    }
            except ValueError:
                click.echo(f"Warning: Skipping malformed line in {gene_coords_file}: {line.strip()}", err=True)
                continue

    found_genes = set(coords.keys())
    for gene_name in gene_names_to_find:
        if gene_name not in found_genes:
            click.echo(f"Warning: Gene '{gene_name}' not found in {os.path.basename(gene_coords_file)}. Skipping.", err=True)

    if not coords:
        raise click.UsageError("No valid gene coordinates could be found for the provided gene names.")
    return coords

def liftover_gene_coords(gene_coords_hg19, lifter):
    """Liftover gene coordinates from hg19 to hg38."""
    click.echo("Lifting over gene coordinates to hg38...", err=True)
    gene_coords_hg38 = {}
    for name, coords in gene_coords_hg19.items():
        try:
            lifted_start = lifter[coords['contig']][coords['start'] - 1]
            lifted_end = lifter[coords['contig']][coords['end'] - 1]
            if not lifted_start or not lifted_end:
                click.echo(f"Warning: Could not liftover coordinates for gene '{name}'. Skipping.", err=True)
                continue
            
            new_chrom = lifted_start[0][0]
            new_start = lifted_start[0][1] + 1
            new_end = lifted_end[0][1] + 1
            gene_coords_hg38[name] = {'contig': new_chrom, 'start': new_start, 'end': new_end}
        except (KeyError, IndexError):
            click.echo(f"Warning: Liftover failed for gene '{name}'. Skipping.", err=True)
    return gene_coords_hg38

def get_variants_near_genes(vcf_path, reference, gene_coords, lifter):
    """Find variants in a VCF that are within a search radius of genes, with optional liftover."""
    import tempfile
    import copy
    import vcfpy
    from collections import defaultdict
    from intervaltree import Interval, IntervalTree

    click.echo("Finding relevant variants from VCF...", err=True)
    
    search_intervals_by_chrom = defaultdict(IntervalTree)
    for gene_name, coords in gene_coords.items():
        search_start = max(0, coords['start'] - SEARCH_RADIUS)
        search_end = coords['end'] + SEARCH_RADIUS
        search_intervals_by_chrom[coords['contig']].add(Interval(search_start, search_end + 1, gene_name))

    variants_to_process = []
    processed_variants = set()

    temp_vcf_handle, temp_vcf_path = tempfile.mkstemp(suffix=".vcf")
    try:
        with os.fdopen(temp_vcf_handle, 'w') as temp_vcf:
            with open(vcf_path, 'r') as original_vcf:
                # vcfpy requires a file format line and a valid header.
                temp_vcf.write("##fileformat=VCFv4.3\n")
                temp_vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

                for line in original_vcf:
                    if line.startswith('#'):
                        # Skip all original header/comment lines.
                        continue
                    
                    parts = line.strip().split('\t')
                    if len(parts) >= 5:
                        # Assume first 5 columns are CHROM, POS, ID, REF, ALT.
                        pos_str, ref, alt = parts[1], parts[3], parts[4]
                        try:
                            int(pos_str)
                            # Simple check for valid DNA bases. ALT can be multi-allelic, check first.
                            valid_bases = all(c in 'ACGTN' for c in (ref + alt.split(',')[0]).upper())
                            if not valid_bases:
                                raise ValueError("Invalid base characters in REF/ALT")
                            
                            # Pad with dummy values for QUAL, FILTER, INFO to create valid VCF record.
                            variant_parts = parts[:5] + ['.', 'PASS', '.']
                            temp_vcf.write("\t".join(variant_parts) + "\n")
                        except ValueError:
                            click.echo(f"Warning: Skipping malformed or invalid variant line: {line.strip()}", err=True)
                            continue
                    elif line.strip():
                        click.echo(f"Warning: Skipping malformed line in VCF: {line.strip()}", err=True)

        reader = vcfpy.Reader.from_path(temp_vcf_path)
        for record in reader:
            chrom = f"chr{record.CHROM}" if not record.CHROM.startswith('chr') else record.CHROM
            
            if chrom in search_intervals_by_chrom and search_intervals_by_chrom[chrom].at(record.POS):
                variant_id = (record.CHROM, record.POS, record.REF, str(record.ALT[0].value))
                if variant_id in processed_variants:
                    continue
                
                processed_record = copy.copy(record)
                if lifter:
                    try:
                        # Liftover needs 0-based start
                        lifted = lifter.convert_coordinate(chrom, processed_record.POS - 1)
                        if not lifted:
                            continue
                        # liftover can return multiple locations, take the first one.
                        processed_record.CHROM, pos, _ = lifted[0]
                        processed_record.POS = pos + 1 # vcf is 1-based
                    except (IndexError, TypeError):
                        # IndexError if no lift, TypeError on None if contig not in chain
                        continue
                
                overlapping_genes = {i.data for i in search_intervals_by_chrom[chrom].at(record.POS)}
                for gene_name in overlapping_genes:
                    variants_to_process.append((processed_record, gene_name))
                processed_variants.add(variant_id)
    finally:
        os.remove(temp_vcf_path)

    click.echo(f"Found {len(variants_to_process)} variant-gene pairs to process.", err=True)
    return variants_to_process

def calculate_api_interval(variant, gene_coord):
    """Calculate the 1MB interval for the AlphaGenome API call."""
    from alphagenome.data import genome

    variant_pos = variant.POS
    gene_start, gene_end = gene_coord['start'], gene_coord['end']

    combined_start = min(variant_pos, gene_start)
    combined_end = max(variant_pos, gene_end)
    span = combined_end - combined_start

    if span >= ONE_MB:
        final_start = combined_start
    else:
        # Center the gene+variant span in a 1MB window
        padding = (ONE_MB - span) // 2
        final_start = combined_start - padding
    
    final_start = max(0, final_start)
    final_end = final_start + ONE_MB
    
    return genome.Interval(
        chromosome=variant.CHROM,
        start=final_start,
        end=final_end
    )


def resample_array(arr, target_length):
    """Resamples a numpy array to a target length by averaging or repeating."""
    import numpy as np

    current_length = arr.shape[0]
    if current_length == target_length:
        return arr
    if current_length > target_length:
        # Downsample by averaging
        bin_size = current_length // target_length
        end_index = target_length * bin_size
        truncated_arr = arr[:end_index, :]
        return truncated_arr.reshape(target_length, bin_size, arr.shape[1]).mean(axis=1)
    else:
        # Upsample by repeating
        ratio = target_length // current_length
        return np.repeat(arr, ratio, axis=0)


def serialize_output(variant, variant_output, interval, ontology, downsample_rate=None):
    """Converts a VariantOutput object into a JSON-serializable dictionary."""
    def serialize_track_data(track_data):
        if not track_data or track_data.values is None or track_data.values.shape[1] == 0: return None

        values = track_data.values
        if downsample_rate:
            target_length = ONE_MB // downsample_rate
            values = resample_array(values, target_length)

        return {'track_names': track_data.metadata['name'].tolist(), 'values': values.tolist()}

    def serialize_prediction_output(pred_output):
        if not pred_output: return None
        data = {}
        for attr in ['rna_seq', 'dnase', 'atac', 'chip_histone', 'chip_tf', 'cage', 'procap']:
            if hasattr(pred_output, attr):
                serialized = serialize_track_data(getattr(pred_output, attr))
                if serialized: data[attr] = serialized
        return data if data else None

    ref_out = serialize_prediction_output(variant_output.reference)
    alt_out = serialize_prediction_output(variant_output.alternate)
    if not ref_out and not alt_out: return None # Skip if both are empty

    return {
        'variant': {
            'chromosome': variant.chromosome,
            'position': variant.position,
            'reference_bases': variant.reference_bases,
            'alternate_bases': variant.alternate_bases,
        },
        'interval': {'chromosome': interval.chromosome, 'start': interval.start, 'end': interval.end},
        'ontology': ontology,
        'reference': ref_out,
        'alternate': alt_out,
    }

def filter_by_significance(results, fold_change):
    """Filters results based on RNA-seq fold change."""
    import numpy as np

    if fold_change is None:
        return results

    click.echo(f"Filtering results with RNA-seq fold-change threshold of {fold_change}...", err=True)
    filtered_results = []
    for res in results:
        ref_data = res.get('reference', {}).get('rna_seq', {}).get('values')
        alt_data = res.get('alternate', {}).get('rna_seq', {}).get('values')

        if ref_data is not None and alt_data is not None:
            ref_np = np.array(ref_data, dtype=float)
            alt_np = np.array(alt_data, dtype=float)
            ref_np[ref_np == 0] = 1.0
            fc_array = alt_np / ref_np
            
            if np.any(fc_array >= fold_change) or np.any(fc_array <= 1/fold_change):
                filtered_results.append(res)
    
    if not filtered_results:
        click.echo("No variants met the significance threshold.", err=True)
    return filtered_results

@click.command(context_settings=dict(help_option_names=['-h', '--help']))
@click.option('--vcf', required=True, type=click.Path(exists=True, dir_okay=False, readable=True), help='Path to the input VCF file.')
@click.option('--genes', required=True, type=str, help='Comma-separated list of gene names (e.g., "BRCA1,TP53").')
@click.option('--ontology', required=True, type=str, help='A single ontology term (e.g., "CL:0000236").')
@click.option('--reference', type=click.Choice(['hg19', 'hg38']), default='hg38', show_default=True, help='Reference genome of the VCF file.')
@click.option('--api-key', type=str, default=None, help='AlphaGenome API key. Overrides ALPHAGENOME_API_KEY env var.')
@click.option('--output', 'output_file', type=click.File('w'), default='-', help='Output file path for JSON results. Defaults to stdout.')
@click.option('--fold-change', type=float, default=None, help='If provided, filter results by RNA-seq fold-change (e.g., 1.5).')
@click.option('--downsample-rate', type=int, default=256, show_default=True, help='Rate for downsampling output arrays, e.g. 256 means averaging 256bp into one value.')
def cli(vcf, genes, ontology, reference, api_key, output_file, fold_change, downsample_rate):
    """
    A CLI tool to annotate variants from a VCF file that are near specified
    genes using the AlphaGenome API.
    """
    import json
    from alphagenome.data import genome
    from alphagenome.models import dna_client
    try:
        from pyliftover import LiftOver
    except ImportError:
        sys.exit("pyliftover not found. Please install it with 'pip install pyliftover'")

    try:
        key = get_api_key(api_key)
        model = dna_client.create(key)
        gene_coords_ref = get_gene_coordinates(genes, reference)
        
        lifter = None
        if reference == 'hg19':
            script_dir = os.path.dirname(os.path.realpath(__file__))
            chain_file_path = os.path.join(script_dir, 'hg19ToHg38.over.chain.gz')
            if not os.path.exists(chain_file_path):
                raise click.ClickException(f"Chain file not found: {chain_file_path}")
            lifter = LiftOver(chain_file_path)
        
        gene_coords_hg38 = liftover_gene_coords(gene_coords_ref, lifter) if lifter else gene_coords_ref
        
        variants_with_genes = get_variants_near_genes(vcf, reference, gene_coords_ref, lifter)
        if not variants_with_genes:
            click.echo("No variants found within the search radius of the specified genes.", err=True)
            output_file.write(json.dumps([]))
            return

        api_variants, api_intervals = [], []
        for record, gene_name in variants_with_genes:
            ucsc_chrom = record.CHROM if record.CHROM.startswith('chr') else f"chr{record.CHROM}"
            gene_upper = gene_name.upper()
            if gene_upper not in gene_coords_hg38: continue

            api_variants.append(genome.Variant(
                chromosome=ucsc_chrom, position=record.POS,
                reference_bases=record.REF, alternate_bases=record.ALT[0].value))
            api_intervals.append(calculate_api_interval(record, gene_coords_hg38[gene_upper]))
        
        click.echo(f"Calling AlphaGenome API for {len(api_variants)} items...", err=True)
        all_outputs = [o for o in dna_client.OutputType]
        api_results = model.predict_variants(
            variants=api_variants, intervals=api_intervals,
            ontology_terms=[ontology], requested_outputs=all_outputs)
        click.echo("API call complete.", err=True)
        
        json_results = [res for res in (serialize_output(v, r, i, ontology, downsample_rate) for v, r, i in zip(api_variants, api_results, api_intervals)) if res]
        filtered_results = filter_by_significance(json_results, fold_change)
        
        json.dump(filtered_results, output_file, indent=2)
        click.echo(f"\n✅ Done. Wrote {len(filtered_results)} results to {output_file.name}.", err=True)

    except (click.UsageError, click.ClickException) as e:
        e.show()
        sys.exit(1)
    except Exception as e:
        click.echo(f"\nAn unexpected error occurred: {e}", err=True)
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == '__main__':
    cli()
