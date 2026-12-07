#!/usr/bin/env python3
"""
Add two more columns to the read count stats table from dada2
"""
from pathlib import Path
from sys import stderr


def msg(*args, **kwargs):
    print(*args, **kwargs, file=stderr)


def main(
    dada2_read_counts,
    raw_stats_files,
    clean_stats_files,
    output_path,
):
    """
    Read dada2's read count table and add raw and clean read count columns

    dada2_read_counts [str]:
        Path to dada2's read count table, usually called "track_read_counts.tsv"

    raw_stats_files [list]:
        List of paths to the raw stats files, one for each sample in the dada2
        read count file.  Each is made with the "seqkit stats" command.

    clean_stats_files [list]:
        Like above but for the cleaned fastq files.

    output_path [str]:
        Path to destination file.
    """
    msg(f'Reading {dada2_read_counts} ...', end='', flush=True)
    with open(dada2_read_counts) as ifile:
        header = ifile.readline().split()
        rows = [line.split() for line in ifile]

    msg(f'{len(rows)} rows [OK]')

    sample_ids = set(row[0] for row in rows)
    raw_stats_files = {
        sample_id: path
        for sample_id in sample_ids
        for path in (Path(i) for i in raw_stats_files)
        if sample_id in path.parts
    }
    clean_stats_files = {
        sample_id: path
        for sample_id in sample_ids
        for path in (Path(i) for i in clean_stats_files)
        if sample_id in path.parts
    }

    if sample_ids == set(raw_stats_files) == set(clean_stats_files):
        pass
    else:
        raise RuntimeError('inputs are not in 1-1-1 relation')

    msg('Reading raw reads stats... ', end='', flush=True)
    raw_counts = {
        sample_id: parse_read_counts(path)
        for sample_id, path in raw_stats_files.items()
    }
    msg('[OK]')

    msg('Reading clean reads stats... ', end='', flush=True)
    clean_counts = {
        sample_id: parse_read_counts(path)
        for sample_id, path in clean_stats_files.items()
    }
    msg('[OK]')

    print(f'Writing to {output_path} ... ', end='', flush=True)
    with open(output_path, 'w') as ofile:
        print(header[0], 'raw', 'clean', *header[1:], sep='\t', file=ofile)
        for row in rows:
            sample_id = row[0]
            print(sample_id, raw_counts[sample_id], clean_counts[sample_id], *row[1:],
                  sep='\t', file=ofile)
    print('[OK]')


def parse_read_counts(path):
    """ Get read counts from stats file """
    with open(path) as ifile:
        try:
            num_seqs_idx = ifile.readline().split().index('num_seqs')
        except ValueError as e:
            raise RuntimeError(f'failed parsing header of {path}') from e

        try:
            nums = [
                int(line.strip().split('\t')[num_seqs_idx])
                for line in ifile
            ]
        except (IndexError, ValueError) as e:
            raise RuntimeError(f'Failed parsing {path}: {e}') from e

        match len(nums):
            case 1:
                # single-ended data
                return nums.pop()
            case 2:
                # paired-end data
                fwd_count, rev_count = nums
                if fwd_count != rev_count:
                    raise RuntimeError(
                        f'fwd-vs-rev raw read count differs in {path}: {nums=}'
                    )

                return fwd_count
            case _:
                raise RuntimeError(f'expecting two rows: {path}')
