#!/usr/bin/env python3
import argparse
import csv
import sys
import os
from typing import Sequence
from collections import defaultdict

BIN_SIZE = 10000  # 10kb bins for fast overlap search

def normalize_chromosome(chrom: str) -> str:
    c = chrom.lower()
    if c.startswith("chr"):
        return c[3:]
    return c

def overlaps(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return max(a_start, b_start) <= min(a_end, b_end)

def parse_int_field(val: str | None) -> int | None:
    if not val:
        return None
    try:
        return int(float(val.strip().replace(",", "")))
    except ValueError:
        return None

def find_column(fieldnames: Sequence[str], candidates: Sequence[str]) -> str | None:
    lowered = {f.lower().strip(): f for f in fieldnames}
    for c in candidates:
        key = c.lower().strip()
        if key in lowered:
            return lowered[key]
    return None

def load_targets(target_csv: str, window: int):
    targets = []
    # target_bins[chrom][bin_idx] = list of target indices
    target_bins = defaultdict(lambda: defaultdict(list))
    
    with open(target_csv, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            return targets, target_bins
            
        fieldnames = reader.fieldnames
        chrom_col = find_column(fieldnames, ["chromosome", "chrom", "chr", "染色体"])
        start_col = find_column(fieldnames, ["start", "start_bp", "pos_start", "起始", "起点", "开始"])
        end_col = find_column(fieldnames, ["end", "end_bp", "pos_end", "终止", "终点", "结束"])
        pos_col = find_column(fieldnames, ["position", "pos", "site", " 位点", "坐标", "position (bp)"])

        if not chrom_col:
            raise ValueError("target CSV missing chromosome column")
        if not ((start_col and end_col) or pos_col):
            raise ValueError("target CSV needs start+end columns, or a position column")

        gene_col = find_column(fieldnames, ["gene_name", "gene", "name", "symbol", "target", "靶点", "基因"])

        for idx, row in enumerate(reader, start=1):
            chrom_raw = (row.get(chrom_col) or "").strip()
            if not chrom_raw:
                continue

            if start_col and end_col:
                start_bp = parse_int_field(row.get(start_col))
                end_bp = parse_int_field(row.get(end_col))
                if start_bp == end_bp and start_bp is not None:
                    start_bp = max(0, start_bp - window)
                    end_bp = end_bp + window
            elif pos_col:
                pos_bp = parse_int_field(row.get(pos_col))
                if pos_bp is not None:
                    start_bp = max(0, pos_bp - window)
                    end_bp = pos_bp + window
                else:
                    start_bp = None
                    end_bp = None
            else:
                start_bp = None
                end_bp = None

            if start_bp is None or end_bp is None:
                continue
                
            if start_bp > end_bp:
                start_bp, end_bp = end_bp, start_bp

            gene_name = (row.get(gene_col) or "NA").strip() if gene_col else "NA"
            norm_chrom = normalize_chromosome(chrom_raw)
            
            t = {
                "target_id": idx,
                "gene_name": gene_name,
                "chromosome": chrom_raw,
                "norm_chromosome": norm_chrom,
                "start_bp": start_bp,
                "end_bp": end_bp,
                "read_count": 0
            }
            
            t_idx = len(targets)
            targets.append(t)
            
            # Place target index into overlapping bins
            start_bin = start_bp // BIN_SIZE
            end_bin = end_bp // BIN_SIZE
            for b in range(start_bin, end_bin + 1):
                target_bins[norm_chrom][b].append(t_idx)

    return targets, target_bins

def main():
    parser = argparse.ArgumentParser(description="Match extracted reads CSV against target genes/loci")
    parser.add_argument("--reads-csv", required=True, help="Input reads CSV (e.g. from export_bam_read_positions.py)")
    parser.add_argument("--target-csv", required=True, help="Target CSV file")
    parser.add_argument("--output", required=True, help="Output output hit counts CSV")
    parser.add_argument("--window", type=int, default=500, help="Flanking window around single-point targets (default=500)")
    args = parser.parse_args()

    print(f"[INFO] Loading targets from {args.target_csv}...")
    try:
        targets, target_bins = load_targets(args.target_csv, args.window)
    except Exception as e:
        print(f"[ERROR] Failed to load target CSV: {e}", file=sys.stderr)
        return 1

    if not targets:
        print("[ERROR] No valid targets found in target CSV", file=sys.stderr)
        return 1
        
    print(f"[INFO] Loaded {len(targets)} targets with +/- {args.window}bp window. Processing reads...")

    written = 0
    read_count_processed = 0
    
    with open(args.reads_csv, "r", encoding="utf-8") as f_in:
        reader = csv.reader(f_in)
        try:
            header = next(reader)
        except StopIteration:
            print("[ERROR] Reads CSV is empty")
            return 1
            
        for row in reader:
            if not row or row[0].startswith("#SUMMARY_STATISTICS"):
                continue
                
            if len(row) < 5:
                continue
                
            try:
                chrom = row[1]
                start_bp = int(row[2])
                end_bp = int(row[3])
                mapq = int(row[4])
            except ValueError:
                continue
                
            if mapq <= 30:
                continue
                
            norm_chrom = normalize_chromosome(chrom)
            chrom_bins = target_bins.get(norm_chrom)
            if not chrom_bins:
                continue
                
            read_count_processed += 1
            if read_count_processed % 1000000 == 0:
                print(f"[INFO] Processed {read_count_processed:,} high MAPQ reads...")
                
            # Determine mapping dup count (default 1 if column missing/invalid)
            dup_count = 1
            try:
                dup_count = int(row[-1])
            except ValueError:
                pass
                
            # Lookup bins matching this read
            r_start_bin = start_bp // BIN_SIZE
            r_end_bin = end_bp // BIN_SIZE
            
            matched_targets = set()
            for b in range(r_start_bin, r_end_bin + 1):
                for t_idx in chrom_bins.get(b, []):
                    # Prevent double counting if target spans multiple bins
                    if t_idx not in matched_targets:
                        t = targets[t_idx]
                        if overlaps(start_bp, end_bp, t["start_bp"], t["end_bp"]):
                            matched_targets.add(t_idx)
                            t["read_count"] += dup_count

    print(f"[INFO] Writing {len(targets)} output rows to {args.output}")
    with open(args.output, "w", newline="", encoding="utf-8") as f_out:
        writer = csv.writer(f_out)
        writer.writerow(["target_id", "gene_name", "chromosome", "start_bp", "end_bp", "read_count"])
        for t in targets:
            writer.writerow([
                t["target_id"],
                t["gene_name"],
                t["chromosome"],
                t["start_bp"],
                t["end_bp"],
                t["read_count"]
            ])
            written += 1
            
    print(f"[SUCCESS] Wrote {written} records to {args.output}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
