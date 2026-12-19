#!/usr/bin/env python3
"""
Generate Excel workbook from NLR analysis TSV files.

This script creates a multi-sheet Excel workbook containing all NLR analysis
output files with formatted headers and styling.

Usage:
    python generate_excel_workbook.py [--output OUTPUT_FILE]

Requirements:
    pip install pandas openpyxl
"""

import argparse
from pathlib import Path
import pandas as pd
from openpyxl import Workbook
from openpyxl.utils.dataframe import dataframe_to_rows
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side


# Define files to include in workbook (filename, sheet_name)
DEFAULT_FILES = [
    ('NLR_LOCI_master.tsv', 'Master Table'),
    ('NLR_loci_species_specific.tsv', 'Species Specific'),
    ('NLR_loci_EV_mazia_specific.tsv', 'EV_mazia Specific'),
    ('NLR_loci_EV_bedadeti_specific.tsv', 'EV_bedadeti Specific'),
    ('NLR_loci_MA_specific.tsv', 'MA Specific'),
    ('NLR_loci_MB_specific.tsv', 'MB Specific'),
    ('NLR_loci_singletons.tsv', 'Singletons'),
    ('NLR_loci_no_gene_support.tsv', 'No Gene Support'),
    ('NLR_loci_no_cross_ortholog.tsv', 'No Cross Ortholog'),
    ('NLR_loci_true_orphan.tsv', 'True Orphan'),
    ('NLR_summary_statistics.tsv', 'Summary Stats'),
    ('NLR_domain_class_counts.tsv', 'Domain Counts'),
    ('NLR_domain_class_pivot.tsv', 'Domain Pivot'),
    ('NLR_domain_class_proportions.tsv', 'Domain Proportions'),
    ('NLR_domain_comparison_Enset_vs_Musa.tsv', 'Enset vs Musa'),
    ('NLR_within_Enset_summary.tsv', 'Within Enset'),
    ('NLR_within_Musa_summary.tsv', 'Within Musa'),
    ('Supplementary_Table_DR_summary.tsv', 'DR Summary'),
    ('Supplementary_Table_NLR_orphan_loci.tsv', 'Orphan Loci'),
]

# Style definitions
HEADER_FONT = Font(bold=True, color='FFFFFF')
HEADER_FILL = PatternFill(start_color='4472C4', end_color='4472C4', fill_type='solid')
THIN_BORDER = Border(
    left=Side(style='thin'),
    right=Side(style='thin'),
    top=Side(style='thin'),
    bottom=Side(style='thin')
)


def add_sheet_from_tsv(wb: Workbook, filepath: Path, sheet_name: str,
                       is_first: bool = False) -> bool:
    """
    Add a worksheet to the workbook from a TSV file.

    Args:
        wb: Workbook object
        filepath: Path to TSV file
        sheet_name: Name for the worksheet
        is_first: Whether this is the first sheet (use active sheet)

    Returns:
        True if successful, False otherwise
    """
    if not filepath.exists():
        print(f"  Skipped: {filepath.name} (not found)")
        return False

    try:
        df = pd.read_csv(filepath, sep='\t')

        if is_first:
            ws = wb.active
            ws.title = sheet_name[:31]  # Excel sheet name limit
        else:
            ws = wb.create_sheet(title=sheet_name[:31])

        # Add data with formatting
        for r_idx, row in enumerate(dataframe_to_rows(df, index=False, header=True), 1):
            for c_idx, value in enumerate(row, 1):
                cell = ws.cell(row=r_idx, column=c_idx, value=value)
                cell.border = THIN_BORDER
                if r_idx == 1:
                    cell.font = HEADER_FONT
                    cell.fill = HEADER_FILL
                    cell.alignment = Alignment(horizontal='center')

        # Auto-adjust column widths (approximate)
        for col_idx, col in enumerate(df.columns, 1):
            max_length = max(
                len(str(col)),
                df[col].astype(str).str.len().max() if len(df) > 0 else 0
            )
            # Convert column index to letter(s)
            col_letter = get_column_letter(col_idx)
            ws.column_dimensions[col_letter].width = min(max_length + 2, 50)

        print(f"  Added: {sheet_name} ({len(df)} rows)")
        return True

    except Exception as e:
        print(f"  Error with {filepath.name}: {e}")
        return False


def get_column_letter(col_idx: int) -> str:
    """Convert column index (1-based) to Excel column letter."""
    result = ""
    while col_idx > 0:
        col_idx, remainder = divmod(col_idx - 1, 26)
        result = chr(65 + remainder) + result
    return result


def generate_workbook(input_dir: Path, output_file: Path,
                      files: list = None) -> None:
    """
    Generate Excel workbook from TSV files.

    Args:
        input_dir: Directory containing TSV files
        output_file: Output Excel file path
        files: List of (filename, sheet_name) tuples
    """
    if files is None:
        files = DEFAULT_FILES

    print(f"Generating Excel workbook: {output_file}")
    print(f"Input directory: {input_dir}")
    print()

    wb = Workbook()
    sheets_added = 0

    for i, (filename, sheet_name) in enumerate(files):
        filepath = input_dir / filename
        is_first = (i == 0)
        if add_sheet_from_tsv(wb, filepath, sheet_name, is_first):
            sheets_added += 1

    # Remove default empty sheet if we added at least one sheet
    if sheets_added > 0 and 'Sheet' in wb.sheetnames:
        del wb['Sheet']

    # Save workbook
    wb.save(output_file)
    print()
    print(f"Saved: {output_file}")
    print(f"Total sheets: {len(wb.sheetnames)}")


def main():
    parser = argparse.ArgumentParser(
        description='Generate Excel workbook from NLR analysis TSV files'
    )
    parser.add_argument(
        '--input-dir', '-i',
        type=str,
        default='.',
        help='Directory containing TSV files (default: current directory)'
    )
    parser.add_argument(
        '--output', '-o',
        type=str,
        default='combined_output_final.xlsx',
        help='Output Excel file name (default: combined_output_final.xlsx)'
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_file = input_dir / args.output

    generate_workbook(input_dir, output_file)


if __name__ == '__main__':
    main()
