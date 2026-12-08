"""Validate every record in one paired FASTQ library without rewriting reads."""

import argparse
import gzip
import json
from itertools import zip_longest
from pathlib import Path

from Bio.SeqIO.QualityIO import FastqGeneralIterator


def read_identity(title, expected_mate):
    fields = title.split()
    identifier = fields[0]
    if identifier.endswith(('/1', '/2')):
        if identifier[-1] != str(expected_mate):
            raise ValueError(f'Unexpected mate suffix: {title}')
        identifier = identifier[:-2]
    if len(fields) > 1 and fields[1].startswith(('1:', '2:')):
        if fields[1][0] != str(expected_mate):
            raise ValueError(f'Unexpected Illumina mate field: {title}')
    return identifier


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--sample', required=True)
    parser.add_argument('--r1', required=True)
    parser.add_argument('--r2', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    output = Path(args.output)
    if output.exists():
        raise FileExistsError(output)
    records = 0
    bases = [0, 0]
    lengths = [{}, {}]
    with gzip.open(args.r1, 'rt', encoding='ascii') as first, gzip.open(
        args.r2, 'rt', encoding='ascii'
    ) as second:
        for records, pair in enumerate(zip_longest(
            FastqGeneralIterator(first), FastqGeneralIterator(second)
        ), start=1):
            if any(record is None for record in pair):
                raise ValueError(f'Mate counts differ at pair {records}')
            if read_identity(pair[0][0], 1) != read_identity(pair[1][0], 2):
                raise ValueError(f'Read identifiers differ at pair {records}')
            for mate, (_, sequence, quality) in enumerate(pair):
                if not sequence:
                    raise ValueError(f'Empty sequence at pair {records}')
                if any(ord(char) < 33 or ord(char) > 126 for char in quality):
                    raise ValueError(f'Invalid quality encoding at pair {records}')
                size = len(sequence)
                bases[mate] += size
                lengths[mate][size] = lengths[mate].get(size, 0) + 1
    if records == 0:
        raise ValueError('Empty FASTQ pair')
    result = dict(sample=args.sample, status='valid', pairs=records,
                  r1=args.r1, r2=args.r2, bases=bases,
                  length_histograms=lengths,
                  scope='Full gzip/FASTQ parsing and paired identifier validation; '
                        'does not establish biological sample identity or quality.')
    temporary = output.with_name(output.name + '.partial')
    temporary.write_text(json.dumps(result, indent=2) + '\n')
    temporary.replace(output)


if __name__ == '__main__':
    main()
