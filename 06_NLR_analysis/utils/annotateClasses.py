#!/usr/bin/env python3
"""
NLR Class Annotator

Adapted from Philipp Bayer's NLR-Annotator class summary script:
https://gist.github.com/philippbayer/0052f5ad56121cd2252a1c5b90154ed1

Here it will print NLR classes of each output sequence defined by their motif organization.
The output will look like:
    SeqName NLR_class
    scaffold10886_nlr_1 CNL
    scaffold2236_nlr_1 CNL
    scaffold2236_nlr_2 CNL
"""
import sys
from collections import defaultdict

# Motifs table from https://bmcgenomics.biomedcentral.com/articles/10.1186/1471-2164-13-75
motifs_d = {
    1: 'nb_arc_cnl_or_tnl',
    2: 'nb_arc_cnl',
    3: 'nb_arc_cnl_or_tnl',
    4: 'nb_arc_cnl_or_tnl',
    5: 'nb_arc_cnl_or_tnl',
    6: 'nb_arc_cnl',
    7: 'linker_cnl_or_tnl',
    8: 'linker_cnl_or_tnl',
    9: 'lrr_cnl_or_tnl',
    10: 'nb_arc_cnl_or_tnl',
    11: 'lrr_cnl_or_tnl',
    12: 'nb_arc_cnl_or_tnl',
    13: 'tir_tnl',
    14: 'monocot',
    15: 'tir_tnl',
    16: 'prenb_cnl',
    17: 'prenb_cnl',
    18: 'tir_tnl',
    19: 'lrr_cnl_or_tnl',
    20: 'monocot'
}

# Class assignment dictionary - maps motif combinations to NLR classes
class_dict = {
    frozenset(['lrr_cnl_or_tnl', 'monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl']): 'TNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['lrr_cnl_or_tnl', 'monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'TCNL',
    frozenset(['lrr_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CNL',
    frozenset(['nb_arc_cnl_or_tnl', 'linker_cnl_or_tnl', 'lrr_cnl_or_tnl', 'monocot', 'prenb_cnl', 'nb_arc_cnl']): 'CNL',
    frozenset(['monocot', 'nb_arc_cnl_or_tnl']): 'N',
    frozenset(['linker_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['lrr_cnl_or_tnl', 'tir_tnl', 'prenb_cnl', 'nb_arc_cnl_or_tnl']): 'TCNL',
    frozenset(['monocot', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'TNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'NL',
    frozenset(['nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl', 'prenb_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl']): 'TN',
    frozenset(['nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl']): 'N',
    frozenset(['tir_tnl', 'prenb_cnl', 'nb_arc_cnl_or_tnl']): 'TCN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'NL',
    frozenset(['lrr_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CNL',
    frozenset(['linker_cnl_or_tnl', 'tir_tnl', 'prenb_cnl', 'nb_arc_cnl_or_tnl']): 'TCN',
    frozenset(['linker_cnl_or_tnl', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'TCN',
    frozenset(['tir_tnl', 'nb_arc_cnl_or_tnl']): 'TN',
    frozenset(['lrr_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CNL',
    frozenset(['monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl']): 'TN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'tir_tnl', 'prenb_cnl', 'lrr_cnl_or_tnl']): 'TCNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['nb_arc_cnl_or_tnl', 'prenb_cnl']): 'CN',
    frozenset(['lrr_cnl_or_tnl', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'TCNL',
    frozenset(['lrr_cnl_or_tnl', 'tir_tnl', 'nb_arc_cnl_or_tnl']): 'TNL',
    frozenset(['linker_cnl_or_tnl', 'tir_tnl', 'nb_arc_cnl_or_tnl']): 'TN',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'TNL',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['tir_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'TCN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl']): 'N',
    frozenset(['lrr_cnl_or_tnl', 'nb_arc_cnl_or_tnl']): 'NL',
    frozenset(['lrr_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl']): 'NL',
    frozenset(['monocot', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'TCN',
    frozenset(['linker_cnl_or_tnl', 'tir_tnl', 'nb_arc_cnl_or_tnl', 'lrr_cnl_or_tnl']): 'TNL',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'lrr_cnl_or_tnl']): 'CNL',
    frozenset(['nb_arc_cnl_or_tnl']): 'N',
    frozenset(['linker_cnl_or_tnl', 'monocot', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CN',
    frozenset(['tir_tnl', 'nb_arc_cnl_or_tnl', 'linker_cnl_or_tnl', 'lrr_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'TCNL',
    frozenset(['lrr_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl']): 'CNL',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CN',
    frozenset(['monocot', 'nb_arc_cnl_or_tnl', 'prenb_cnl', 'nb_arc_cnl']): 'CN',
    frozenset(['tir_tnl', 'nb_arc_cnl_or_tnl', 'linker_cnl_or_tnl', 'lrr_cnl_or_tnl', 'monocot', 'nb_arc_cnl']): 'TCNL',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl']): 'N',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CN',
    frozenset(['linker_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'prenb_cnl']): 'CN',
    frozenset(['lrr_cnl_or_tnl', 'nb_arc_cnl_or_tnl', 'nb_arc_cnl']): 'CNL'
}

# Valid NLR classes
all_types = ['TN', 'TCNL', 'NL', 'CN', 'N', 'TCN', 'TNL', 'CNL']


def annotate_nlr_classes(input_file, output_file=None):
    """
    Annotate NLR classes from NLR-Annotator output.

    Args:
        input_file: Path to NLR-Annotator output file
        output_file: Optional path to save output (if None, prints to stdout)
    """
    results = []
    header = ['SeqName', 'NLR_class']
    results.append('\t'.join(header))

    with open(input_file) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            ll = line.rstrip().split('\t')
            if len(ll) < 2 or not any(tok.strip().isdigit() for tok in ll[-1].split(',')):
                continue
            seqname = ll[1]
            motifs = [tok.strip() for tok in ll[-1].split(',') if tok.strip().isdigit()]
            this_domains = set()

            # Convert motif numbers to domain types
            for m in motifs:
                m = int(m)
                this_domains.add(motifs_d[m])

            this_domains = frozenset(this_domains)

            # Look up NLR class from motif combination
            if this_domains in class_dict:
                this_class = class_dict[this_domains]
            else:
                this_class = 'Unknown'
                print(f"Warning: Unknown motif combination for {seqname}: {this_domains}",
                      file=sys.stderr)

            results.append(f"{seqname}\t{this_class}")

    output_text = '\n'.join(results)

    if output_file:
        with open(output_file, 'w') as f:
            f.write(output_text + '\n')
    else:
        print(output_text)

    return results


def main():
    if len(sys.argv) < 2:
        print("Usage: python annotateClasses.py <input_file> [output_file]")
        print("  input_file: NLR-Annotator output file")
        print("  output_file: Optional output file (prints to stdout if not provided)")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2] if len(sys.argv) > 2 else None

    annotate_nlr_classes(input_file, output_file)


if __name__ == '__main__':
    main()
