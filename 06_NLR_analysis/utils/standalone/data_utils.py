#!/usr/bin/env python3
"""
Data conversion utilities for NLR analysis.

Standalone script for converting between data formats (TSV, Excel, CSV).
Can be run directly or imported as a module.

Usage:
    # Combine TSV files into Excel workbook
    python data_utils.py combine --input dir/*.tsv --output combined.xlsx

    # Convert Excel to TSV files
    python data_utils.py split --input workbook.xlsx --output-dir ./output

    # Filter and subset data
    python data_utils.py filter --input data.tsv --column genome --value MA --output filtered.tsv

"""

import argparse
import sys
from pathlib import Path
from typing import List, Dict, Optional
import pandas as pd
from glob import glob


def combine_tsv_to_excel(
    input_files: List[Path],
    output_path: Path,
    sheet_name_from_file: bool = True
) -> int:
    """
    Combine multiple TSV files into a single Excel workbook.

    Args:
        input_files: List of TSV file paths
        output_path: Output Excel file path
        sheet_name_from_file: Use filename as sheet name

    Returns:
        Number of sheets created
    """
    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        for i, filepath in enumerate(input_files):
            filepath = Path(filepath)
            if not filepath.exists():
                print(f"Warning: File not found: {filepath}", file=sys.stderr)
                continue

            # Determine sheet name
            if sheet_name_from_file:
                sheet_name = filepath.stem[:31]  # Excel limit
            else:
                sheet_name = f"Sheet{i+1}"

            # Read and write
            try:
                df = pd.read_csv(filepath, sep='\t')
                df.to_excel(writer, sheet_name=sheet_name, index=False)
                print(f"  Added: {filepath.name} -> {sheet_name}")
            except Exception as e:
                print(f"Warning: Could not read {filepath}: {e}", file=sys.stderr)

    return len(input_files)


def split_excel_to_tsv(
    excel_path: Path,
    output_dir: Path,
    prefix: str = ""
) -> int:
    """
    Split Excel workbook into individual TSV files.

    Args:
        excel_path: Input Excel file path
        output_dir: Output directory for TSV files
        prefix: Optional prefix for output filenames

    Returns:
        Number of sheets exported
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    excel_file = pd.ExcelFile(excel_path)
    count = 0

    for sheet_name in excel_file.sheet_names:
        df = pd.read_excel(excel_file, sheet_name=sheet_name)

        # Clean sheet name for filename
        clean_name = "".join(c if c.isalnum() or c in '-_' else '_' for c in sheet_name)
        output_name = f"{prefix}{clean_name}.tsv" if prefix else f"{clean_name}.tsv"
        output_path = output_dir / output_name

        df.to_csv(output_path, sep='\t', index=False)
        print(f"  Exported: {sheet_name} -> {output_path}")
        count += 1

    return count


def filter_data(
    input_path: Path,
    output_path: Path,
    column: str,
    values: List[str],
    exclude: bool = False,
    case_sensitive: bool = True
) -> int:
    """
    Filter data by column values.

    Args:
        input_path: Input TSV/CSV file
        output_path: Output file path
        column: Column to filter on
        values: Values to include (or exclude if exclude=True)
        exclude: If True, exclude matching rows instead of including
        case_sensitive: Whether to do case-sensitive matching

    Returns:
        Number of rows in filtered output
    """
    # Detect separator
    sep = '\t' if input_path.suffix in ['.tsv', '.tab'] else ','
    df = pd.read_csv(input_path, sep=sep)

    if column not in df.columns:
        print(f"Error: Column '{column}' not found", file=sys.stderr)
        print(f"Available columns: {list(df.columns)}", file=sys.stderr)
        sys.exit(1)

    # Filter
    if case_sensitive:
        mask = df[column].isin(values)
    else:
        mask = df[column].str.lower().isin([v.lower() for v in values])

    if exclude:
        df = df[~mask]
    else:
        df = df[mask]

    # Write output
    out_sep = '\t' if output_path.suffix in ['.tsv', '.tab'] else ','
    df.to_csv(output_path, sep=out_sep, index=False)

    return len(df)


def merge_files(
    input_files: List[Path],
    output_path: Path,
    how: str = 'concat',
    on: Optional[str] = None
) -> int:
    """
    Merge multiple data files.

    Args:
        input_files: List of input file paths
        output_path: Output file path
        how: Merge method ('concat' for vertical, 'join' for horizontal)
        on: Column to join on (for 'join' method)

    Returns:
        Number of rows in output
    """
    dfs = []
    for filepath in input_files:
        filepath = Path(filepath)
        sep = '\t' if filepath.suffix in ['.tsv', '.tab'] else ','
        try:
            df = pd.read_csv(filepath, sep=sep)
            df['_source_file'] = filepath.name
            dfs.append(df)
        except Exception as e:
            print(f"Warning: Could not read {filepath}: {e}", file=sys.stderr)

    if not dfs:
        print("Error: No files could be read", file=sys.stderr)
        sys.exit(1)

    if how == 'concat':
        result = pd.concat(dfs, ignore_index=True)
    elif how == 'join' and on:
        result = dfs[0]
        for df in dfs[1:]:
            result = result.merge(df, on=on, how='outer')
    else:
        result = pd.concat(dfs, ignore_index=True)

    out_sep = '\t' if output_path.suffix in ['.tsv', '.tab'] else ','
    result.to_csv(output_path, sep=out_sep, index=False)

    return len(result)


def add_length_column(
    input_path: Path,
    output_path: Path,
    start_col: str = 'start',
    end_col: str = 'end',
    new_col: str = 'length'
) -> None:
    """
    Add a length column calculated from start and end columns.

    Args:
        input_path: Input file path
        output_path: Output file path
        start_col: Name of start position column
        end_col: Name of end position column
        new_col: Name for the new length column
    """
    sep = '\t' if input_path.suffix in ['.tsv', '.tab'] else ','
    df = pd.read_csv(input_path, sep=sep)

    if start_col not in df.columns or end_col not in df.columns:
        print(f"Error: Required columns not found. Need: {start_col}, {end_col}", file=sys.stderr)
        sys.exit(1)

    df[new_col] = df[end_col] - df[start_col]
    print(f"  Added column: {new_col} = {end_col} - {start_col}")

    out_sep = '\t' if output_path.suffix in ['.tsv', '.tab'] else ','
    df.to_csv(output_path, sep=out_sep, index=False)


def generate_summary(input_path: Path, group_by: List[str] = None) -> pd.DataFrame:
    """
    Generate summary statistics for a data file.

    Args:
        input_path: Input file path
        group_by: Optional columns to group by

    Returns:
        Summary DataFrame
    """
    sep = '\t' if input_path.suffix in ['.tsv', '.tab'] else ','
    df = pd.read_csv(input_path, sep=sep)

    print(f"\nFile: {input_path}")
    print(f"Rows: {len(df)}, Columns: {len(df.columns)}")
    print(f"Columns: {', '.join(df.columns)}")

    if group_by:
        existing_cols = [c for c in group_by if c in df.columns]
        if existing_cols:
            print(f"\nGrouped by: {', '.join(existing_cols)}")
            summary = df.groupby(existing_cols).size().reset_index(name='count')
            print(summary.to_string(index=False))
            return summary

    # Default: value counts for categorical columns
    print("\nColumn summaries:")
    for col in df.columns:
        if df[col].dtype == 'object' or df[col].nunique() < 20:
            print(f"\n  {col}:")
            counts = df[col].value_counts().head(10)
            for val, count in counts.items():
                print(f"    {val}: {count}")

    return df.describe()


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description='Data conversion utilities for NLR analysis'
    )
    subparsers = parser.add_subparsers(dest='command', help='Commands')

    # Combine to Excel
    combine_parser = subparsers.add_parser('combine', help='Combine TSV files to Excel')
    combine_parser.add_argument('--input', '-i', nargs='+', required=True,
                               help='Input TSV files (supports glob patterns)')
    combine_parser.add_argument('--output', '-o', type=Path, required=True,
                               help='Output Excel file')

    # Split Excel
    split_parser = subparsers.add_parser('split', help='Split Excel to TSV files')
    split_parser.add_argument('--input', '-i', type=Path, required=True,
                             help='Input Excel file')
    split_parser.add_argument('--output-dir', '-o', type=Path, required=True,
                             help='Output directory')
    split_parser.add_argument('--prefix', default='',
                             help='Prefix for output filenames')

    # Filter
    filter_parser = subparsers.add_parser('filter', help='Filter data by column value')
    filter_parser.add_argument('--input', '-i', type=Path, required=True,
                              help='Input TSV/CSV file')
    filter_parser.add_argument('--output', '-o', type=Path, required=True,
                              help='Output file')
    filter_parser.add_argument('--column', '-c', required=True,
                              help='Column to filter on')
    filter_parser.add_argument('--value', '-v', nargs='+', required=True,
                              help='Value(s) to filter for')
    filter_parser.add_argument('--exclude', action='store_true',
                              help='Exclude matching rows instead of including')

    # Merge
    merge_parser = subparsers.add_parser('merge', help='Merge multiple data files')
    merge_parser.add_argument('--input', '-i', nargs='+', required=True,
                             help='Input files')
    merge_parser.add_argument('--output', '-o', type=Path, required=True,
                             help='Output file')
    merge_parser.add_argument('--how', choices=['concat', 'join'], default='concat',
                             help='Merge method')
    merge_parser.add_argument('--on', help='Column to join on (for join method)')

    # Summary
    summary_parser = subparsers.add_parser('summary', help='Generate data summary')
    summary_parser.add_argument('--input', '-i', type=Path, required=True,
                               help='Input file')
    summary_parser.add_argument('--group-by', '-g', nargs='+',
                               help='Columns to group by')

    args = parser.parse_args()

    if args.command == 'combine':
        # Expand glob patterns
        files = []
        for pattern in args.input:
            expanded = glob(pattern)
            files.extend([Path(f) for f in expanded])
        if not files:
            print("Error: No input files found", file=sys.stderr)
            sys.exit(1)
        count = combine_tsv_to_excel(files, args.output)
        print(f"\nCombined {count} files into {args.output}")

    elif args.command == 'split':
        count = split_excel_to_tsv(args.input, args.output_dir, args.prefix)
        print(f"\nExported {count} sheets to {args.output_dir}")

    elif args.command == 'filter':
        count = filter_data(args.input, args.output, args.column, args.value, args.exclude)
        print(f"\nFiltered output: {count} rows written to {args.output}")

    elif args.command == 'merge':
        files = [Path(f) for f in args.input]
        count = merge_files(files, args.output, args.how, args.on)
        print(f"\nMerged output: {count} rows written to {args.output}")

    elif args.command == 'summary':
        generate_summary(args.input, args.group_by)

    else:
        parser.print_help()


if __name__ == '__main__':
    main()
