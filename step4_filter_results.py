import os
import argparse
import pandas as pd

def filter_enrichment_summary(input_summary_file: str, min_depth: float, output_file: str = None):
    """
    Filter the enrichment summary CSV file based on a minimum average_target_depth threshold.
    """
    if not os.path.exists(input_summary_file):
        raise FileNotFoundError(f"Cannot find input file: {input_summary_file}")
        
    # Auto-generate output filename if not provided
    if not output_file:
        dir_name = os.path.dirname(os.path.abspath(input_summary_file))
        base_name = os.path.basename(input_summary_file)
        name, ext = os.path.splitext(base_name)
        output_file = os.path.join(dir_name, f"{name}_filtered_depth_gt_{min_depth}{ext}")

    print(f"Loading summary file: {input_summary_file}...")
    df = pd.read_csv(input_summary_file)
    
    total_genes = len(df)
    
    # Apply filter
    df_filtered = df[df['average_target_depth'] > min_depth]
    kept_genes = len(df_filtered)
    removed_genes = total_genes - kept_genes
    
    # Save the filtered results
    df_filtered.to_csv(output_file, index=False)
    
    # Recalculate metrics for the filtered subset
    print("\n" + "="*50)
    print(" FILTERING REPORT")
    print("="*50)
    print(f"Original Target Genes:      {total_genes:,}")
    print(f"Genes Kept (Depth > {min_depth}):  {kept_genes:,}")
    print(f"Genes Removed:              {removed_genes:,} ({(removed_genes/total_genes)*100:.2f}%)")
    print("-" * 50)
    if kept_genes > 0:
        old_mean_depth = df['average_target_depth'].mean()
        new_mean_depth = df_filtered['average_target_depth'].mean()
        print(f"Old Mean Target Depth:      {old_mean_depth:.2f}x")
        print(f"NEW Mean Target Depth:      {new_mean_depth:.2f}x")
        
        # Calculate exactly how much valid reads and target length were preserved
        retained_reads = df_filtered['total_reads'].sum()
        total_old_reads = df['total_reads'].sum()
        print(f"Retained Target Reads:      {retained_reads:,} / {total_old_reads:,} ({(retained_reads/total_old_reads)*100:.2f}%)")
        
        retained_len = df_filtered['total_target_length'].sum()
        total_old_len = df['total_target_length'].sum()
        print(f"Retained Target Length:     {retained_len:,} bp / {total_old_len:,} bp ({(retained_len/total_old_len)*100:.2f}%)")
    print("="*50)
    print(f"Filtered summary saved to: {output_file}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Filter enrichment summary by target depth.")
    parser.add_argument("input_summary", help="The enrichment_summary.csv file to filter")
    parser.add_argument("--min-depth", type=float, default=0.0, help="Minimum average_target_depth to keep a gene. Default is 0.0 (removes 0 depth genes).")
    parser.add_argument("--output", help="Output filtered CSV file path")
    
    args = parser.parse_args()
    
    filter_enrichment_summary(args.input_summary, args.min_depth, args.output)