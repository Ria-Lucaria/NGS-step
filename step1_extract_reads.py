#!/usr/bin/env python3
import argparse
import csv
import os
import re
import subprocess
import sys
from collections import defaultdict

def cigar_ref_length(cigar: str) -> int:
    """Calculate reference-consuming length from CIGAR string."""
    if not cigar or cigar == "*":
        return 0
    ref_ops = {"M", "D", "N", "=", "X"}
    total = 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        if op in ref_ops:
            total += int(length)
    return total

def main():
    parser = argparse.ArgumentParser(
        description="Export read genomic intervals from BAM to CSV"
    )
    parser.add_argument("--bam", required=True, help="Input BAM file path")
    parser.add_argument(
        "--output",
        default="reads_positions_filtered.csv",
        help="Output CSV file path (default: reads_positions_filtered.csv in current directory)",
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        help="Minimum MAPQ to keep (default: 0)",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=1000000,
        help="Print progress every N processed records",
    )
    args = parser.parse_args()

    if not os.path.exists(args.bam):
        print(f"[ERROR] BAM file not found: {args.bam}", file=sys.stderr)
        return 1

    output_dir = os.path.dirname(os.path.abspath(args.output))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    processed = 0
    mapped_alignment_count = 0
    high_mapq_alignment_count = 0

    cmd = ["samtools", "view", "-h", args.bam]
    try:
        samtools_proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            bufsize=1,
        )
    except FileNotFoundError:
        print("[ERROR] samtools not found in PATH", file=sys.stderr)
        return 1

    file_handle = open(args.output, "w", newline="", encoding="utf-8")

    with file_handle as csv_file:
        writer = csv.writer(csv_file)
        header = [
            "read_name",
            "read_chromosome",
            "read_start_bp",
            "read_end_bp",
            "read_mapq",
            "read_strand",
            "read_cigar",
            "duplicate_count",
        ]
        writer.writerow(header)

        buffer_rows = {}
        buffer_counts = defaultdict(int)
        last_flush_chrom = None
        last_flush_pos = -1

        assert samtools_proc.stdout is not None
        for line in samtools_proc.stdout:
            if line.startswith("@"):
                continue

            cols = line.rstrip("\n").split("\t")
            if len(cols) < 11:
                continue

            processed += 1

            read_name = cols[0]
            flag = int(cols[1])
            chromosome = cols[2]
            pos = int(cols[3])
            mapq = int(cols[4])
            cigar = cols[5]

            is_unmapped = bool(flag & 0x4)
            is_reverse = bool(flag & 0x10)

            # Skip unmapped reads entirely
            if is_unmapped:
                continue

            mapped_alignment_count += 1
            if mapq > 30:
                high_mapq_alignment_count += 1
                
            if mapq < args.min_mapq:
                continue

            start_bp = pos
            ref_len = cigar_ref_length(cigar)
            end_bp = pos + ref_len - 1 if ref_len > 0 else pos
            strand = "-" if is_reverse else "+"

            row = [
                read_name,
                chromosome,
                start_bp,
                end_bp,
                mapq,
                strand,
                "" if cigar == "*" else cigar,
            ]

            pos_key = (chromosome, strand, start_bp, end_bp)
            
            # Check if we should flush buffer to write row
            if chromosome != last_flush_chrom or start_bp > last_flush_pos + 10000:
                keys_to_flush = []
                for bk in list(buffer_rows.keys()):
                    if bk[0] != chromosome or start_bp > bk[2] + 10000:
                        b_row = buffer_rows[bk]
                        b_row.append(buffer_counts[bk])
                        writer.writerow(b_row)
                        keys_to_flush.append(bk)
                        
                for bk in keys_to_flush:
                    del buffer_rows[bk]
                    del buffer_counts[bk]
                
                last_flush_chrom = chromosome
                last_flush_pos = start_bp
            
            buffer_counts[pos_key] += 1
            if pos_key not in buffer_rows:
                buffer_rows[pos_key] = row

            if args.progress_every > 0 and processed % args.progress_every == 0:
                print(f"[INFO] Processed {processed:,} records", file=sys.stderr)

        # Flush any remaining rows
        for bk in buffer_rows.keys():
            b_row = buffer_rows[bk]
            b_row.append(buffer_counts[bk])
            writer.writerow(b_row)
        buffer_rows.clear()
        buffer_counts.clear()

        # Write final summary to the main CSV
        writer.writerow([])
        writer.writerow(["#SUMMARY_STATISTICS"])
        writer.writerow(["Total_Processed_Reads", processed])
        writer.writerow(["Total_Mapped_Reads", mapped_alignment_count])
        writer.writerow(["High_MAPQ_Reads_(>30)", high_mapq_alignment_count])
        map_ratio = (mapped_alignment_count / processed) * 100 if processed > 0 else 0.0
        high_mapq_ratio = (high_mapq_alignment_count / mapped_alignment_count) * 100 if mapped_alignment_count > 0 else 0.0
        writer.writerow(["Mapping_Ratio", f"{map_ratio:.2f}%"])
        writer.writerow(["High_MAPQ_Ratio_(vs_Mapped)", f"{high_mapq_ratio:.2f}%"])

    _, stderr_text = samtools_proc.communicate()
    if samtools_proc.returncode != 0:
        print("[ERROR] samtools view failed", file=sys.stderr)
        if stderr_text:
            print(stderr_text.strip(), file=sys.stderr)
        return 1
        
    print(f"[SUCCESS] Export completed into {args.output}")

if __name__ == "__main__":
    sys.exit(main())
