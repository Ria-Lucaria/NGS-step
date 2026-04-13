import os
import argparse
import pandas as pd

def merge_intervals(df):
    """Merge overlapping genomic intervals and return total unique length."""
    if df.empty:
        return 0
    # Sort by start_bp
    sorted_df = df.sort_values(by='start_bp')
    merged = []
    for _, row in sorted_df.iterrows():
        if not merged:
            merged.append([row['start_bp'], row['end_bp']])
        else:
            last = merged[-1]
            if row['start_bp'] <= last[1]:
                last[1] = max(last[1], row['end_bp'])
            else:
                merged.append([row['start_bp'], row['end_bp']])
    return sum(end - start for start, end in merged)

def calculate_enrichment_metrics(target_counts_file: str, mapped_reads_file: str, output_file: str = "enrichment_summary.csv"):
    """
    Calculate Targeted Enrichment Sequencing metrics.
    
    Args:
        target_counts_file (str): Path to the target counts CSV file.
        mapped_reads_file (str): Path to the mapped reads CSV file (can be massive).
        output_file (str): Path to save the detailed per-gene metrics table.
    """
    # Constant: Human GRCh38 primary assembly size
    L_genome = 3099922541

    print("Loading target counts...")
    # Load target counts
    # Columns expected: target_id, gene_name, chromosome, start_bp, end_bp, read_count
    df_targets = pd.read_csv(target_counts_file)

    # 1. Total Target Length (L_target): Merge all overlapping intervals
    df_targets['target_length'] = df_targets['end_bp'] - df_targets['start_bp']
    L_target = merge_intervals(df_targets)

    # 4. On-target Reads (N_target): Sum of read_count from File 1
    N_target = df_targets['read_count'].sum()

    print(f"Processing massive mapped reads file in chunks: {mapped_reads_file}...")
    # Process mapped reads in chunks to handle >10GB files
    # Columns expected: read_name, chromosome, start, end, mapping_quality
    chunk_size = 1_000_000
    N_total = 0
    B_total = 0

    for chunk in pd.read_csv(mapped_reads_file, usecols=['read_start_bp', 'read_end_bp', 'duplicate_count'], chunksize=chunk_size):
        # Drop summary statistics rows if any
        chunk = chunk[pd.to_numeric(chunk['read_start_bp'], errors='coerce').notnull()]
        
        # 2. Total Mapped Reads (N_total): Sum of duplicate_count
        chunk['duplicate_count'] = pd.to_numeric(chunk['duplicate_count'], errors='coerce').fillna(1)
        N_total += chunk['duplicate_count'].sum()
        
        # 3. Total Mapped Bases (B_total): Sum of (end - start) * duplicate_count
        fragment_lengths = chunk['read_end_bp'].astype(float) - chunk['read_start_bp'].astype(float)
        B_total += (fragment_lengths * chunk['duplicate_count']).sum()

    if N_total == 0:
        raise ValueError("No mapped reads found in the mapped_reads_file.")

    # Calculate average read length
    avg_read_length = B_total / N_total

    # 5. On-target Bases (B_target): N_target * average read length
    B_target = N_target * avg_read_length

    # 6. On-target Rate: N_target / N_total * 100%
    on_target_rate = (N_target / N_total) * 100

    # 7. Average Target Depth (D_target): B_target / L_target
    # Handle edge case where L_target might be 0
    D_target = (B_target / L_target) if L_target > 0 else 0

    # 8. Average Background Depth (D_bg)
    B_bg = B_total - B_target
    L_bg = L_genome - L_target
    D_bg = (B_bg / L_bg) if L_bg > 0 else 0

    # 9. Enrichment Fold (Signal-to-Noise Ratio, SNR): D_target / D_bg
    SNR = (D_target / D_bg) if D_bg > 0 else float('inf')

    # Output detailed per-gene metrics to enrichment_summary.csv
    print(f"Calculating per-gene metrics and saving to {output_file}...")
    
    # Group by gene_name AND chromosome to avoid losing genes mapped to multiple chromosomes
    # Calculate exact non-overlapping target length per genic region per chromosome
    gene_target_lengths = df_targets.groupby(['gene_name', 'chromosome']).apply(merge_intervals, include_groups=False).reset_index()
    # rename the last column to 'total_target_length' since resetting index adds the applied result as the last column
    gene_target_lengths.rename(columns={gene_target_lengths.columns[-1]: 'total_target_length'}, inplace=True)

    gene_summary = df_targets.groupby(['gene_name', 'chromosome']).agg(
        total_reads=('read_count', 'sum')
    ).reset_index()
    gene_summary = gene_summary.merge(gene_target_lengths, on=['gene_name', 'chromosome'])
    
    gene_summary['estimated_bases'] = gene_summary['total_reads'] * avg_read_length
    gene_summary['average_target_depth'] = gene_summary['estimated_bases'] / gene_summary['total_target_length']
    
    # Save the detailed per-gene metrics
    gene_summary.to_csv(output_file, index=False)

    # Save the global metrics summary
    global_metrics = {
        "Metric": [
            "Total Target Length (L_target) [bp]",
            "Total Mapped Reads (N_total)",
            "Total Mapped Bases (B_total) [bp]",
            "Average Read Length [bp]",
            "On-target Reads (N_target)",
            "On-target Bases (B_target) [bp]",
            "On-target Rate (%)",
            "Average Target Depth (D_target) [x]",
            "Average Background Depth (D_bg) [x]",
            "Enrichment Fold (SNR)"
        ],
        "Value": [
            L_target,
            N_total,
            B_total,
            avg_read_length,
            N_target,
            B_target,
            on_target_rate,
            D_target,
            D_bg,
            SNR
        ]
    }
    df_global = pd.DataFrame(global_metrics)
    global_output_file = os.path.join(os.path.dirname(os.path.abspath(output_file)), "global_metrics_summary.csv")
    df_global.to_csv(global_output_file, index=False)

    # Print nicely formatted summary table to console
    print("\n" + "="*50)
    print(" TARGETED ENRICHMENT SEQUENCING METRICS SUMMARY")
    print("="*50)
    print(f"Total Target Length (L_target): {L_target:,.0f} bp")
    print(f"Total Mapped Reads (N_total):   {N_total:,.0f}")
    print(f"Total Mapped Bases (B_total):   {B_total:,.0f} bp")
    print(f"Average Read Length:            {avg_read_length:,.2f} bp")
    print(f"On-target Reads (N_target):     {N_target:,.0f}")
    print(f"On-target Bases (B_target):     {B_target:,.0f} bp")
    print("-" * 50)
    print(f"On-target Rate:                 {on_target_rate:.2f}%")
    print(f"Average Target Depth (D_target):{D_target:,.2f}x")
    print(f"Average Background Depth (D_bg):{D_bg:,.4f}x")
    print(f"Enrichment Fold (SNR):          {SNR:,.2f}")
    print("="*50)
    print(f"Detailed per-gene metrics saved to: {output_file}")
    print(f"Global metrics summary saved to:    {global_output_file}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Calculate Targeted Enrichment Sequencing metrics.")
    parser.add_argument("target_counts", help="Target counts CSV file")
    parser.add_argument("mapped_reads", help="Mapped reads CSV file")
    parser.add_argument("--output", help="Output summary CSV file (defaults to enrichment_summary.csv in the input directory)")
    args = parser.parse_args()
    
    # 自动获取输入文件（target_counts）所在的目录，作为输出文件的默认目录
    if not args.output:
        input_dir = os.path.dirname(os.path.abspath(args.target_counts))
        args.output = os.path.join(input_dir, "enrichment_summary.csv")
    
    calculate_enrichment_metrics(args.target_counts, args.mapped_reads, args.output)
