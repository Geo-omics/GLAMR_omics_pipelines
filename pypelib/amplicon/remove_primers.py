"""
Remove primer sequences from paired-end fastq-formated reads
"""
import argparse
from collections import Counter
from contextlib import ExitStack
from enum import Enum, auto
import gzip
from itertools import batched
import json
from os import environ
from pathlib import Path
import shutil
from subprocess import DEVNULL
from tempfile import NamedTemporaryFile

from Bio.Seq import Seq

from ..utils import conda_run, logme
from . import get_models
from .dispatch import Assignment, InvalidAssignment


def cli():
    argp = argparse.ArgumentParser(description=__doc__)
    argp.add_argument(
        'assignment',
        help='The amplicon target assignment in spec format',
    )
    argp.add_argument(
        'fastqs',
        nargs='+',
        help='Raw fastq files, gzipped, provide one single-ended file or two '
             'files (forward and reverse reads)',
    )
    argp.add_argument('--fwd-out', required=True,
                      help='forward (or single) output file')
    argp.add_argument('--rev-out', help='reverse output file')
    argp.add_argument('--log', help='log file, will otherwise go to stdout')
    args = argp.parse_args()

    if len(args.fastqs) > 2:
        argp.error('give at most two fastq files')

    try:
        assignment = Assignment(args.assignment)
    except InvalidAssignment as e:
        argp.error(f'Invalid assignment: {e}')

    with ExitStack() as estack:
        if args.log:
            log = estack.enter_context(open(args.log, 'w'))
        else:
            log = None

        if len(args.fastqs) == 2:
            main_paired(
                assignment,
                fwd_fastq=args.fastqs[0],
                rev_fastq=args.fastqs[1],
                fwd_out=args.fwd_out,
                rev_out=args.rev_out,
                log=log,
            )
        elif len(args.fastqs) == 1:
            main_single(
                assignment,
                single_fastq=args.fastqs[0],
                single_out=args.fwd_out,
                log=log,
            )
        else:
            raise RuntimeError('invalid choice')


class Prof(Enum):
    """ primer test profile """
    STRICT = auto()
    RELAXED = auto()
    CONSISTENT = auto()


def find_5p_primer(primer, fastq, test_profile, log, conda_env):
    """
    Get indexes of sequences with imperfect 5' primer
    """
    stats = Counter()
    with NamedTemporaryFile('w+t') as info_file:
        g_args = []
        for i in primer:
            g_args += ['-g', i.sequence]

        cmd = [
            'cutadapt',
            *g_args,
            '--info-file', info_file.name,
            fastq,
        ]
        conda_run(conda_env, cmd, check=True, stdout=DEVNULL, stderr=log)
        info_file.seek(0)
        data = []
        discards = []
        for idx, line in enumerate(info_file):
            row = line.rstrip('\n').split('\t')
            stats[('err', row[1])] += 1
            if row[1] == '0':
                # no error
                _, _, a, b, seq, *_ = row
                stats[(a, b)] += 1
                data.append((idx, int(a), int(b)))
            else:
                # always discard those with error
                discards.append(idx)
        total = idx + 1
        if environ.get('KEEP_CUTADAPT_INFO'):
            dst = Path(fastq).with_suffix('.cutadapt_info.txt')
            shutil.copyfile(info_file.name, dst)
            print(f'[OK] Saving {dst}', file=log)

    if not data:
        print('[WARNING] cutadapt: no primers found? {primer=} {fastq=}')

    match test_profile:
        case Prof.STRICT:
            primer_len_min = min(len(i.sequence) for i in primer)
            primer_len_max = max(len(i.sequence) for i in primer)
            for idx, a, b in data:
                if a == '0' and primer_len_min <= b <= primer_len_max:
                    # keep if perfect
                    continue
                else:
                    discards.append(idx)
        case Prof.RELAXED:
            # keep all
            pass
        case Prof.CONSISTENT:
            if data:
                (aa, bb), _ = Counter((a, b) for _, a, b in data).most_common()[0]
                print(f'Most common case: {aa=} {bb=}', file=log)
            for idx, a, b in data:
                if a == aa and b == bb:
                    # keep the most common case
                    continue
                else:
                    discards.append(idx)
        case _:
            raise ValueError('invalid test profile')

    good_count = total - len(discards)
    print(
        f'{fastq}: keeping {good_count} reads, discarding '
        f'{len(discards) / total:.1%}\nstats: {stats}',
        file=log
    )
    return discards


def filter_fastq(discards, infilename, outfile):
    with gzip.open(infilename, 'rt') as ifile:
        for idx, (head, seq, plus, qual) in enumerate(batched(ifile, n=4)):
            if not head.startswith('@'):
                raise ValueError('not a fastq header')
            if not plus.startswith('+'):
                raise ValueError('not a plus line')
            if idx in discards:
                continue
            outfile.write(head)
            outfile.write(seq)
            outfile.write(plus)
            outfile.write(qual)
    outfile.flush()


def rc(seq):
    """
    Helper to compute the reverse complement of a sequence

    Takes a str and returns a str
    """
    return str(Seq(seq).reverse_complement())


@logme()
def main_single(
    assignment,
    single_fastq=None,
    single_out=None,
    log=None,
    conda_env=None,
):
    if assignment.swapped:
        raise ValueError('single data should not be swapped')

    if assignment.rc_mode:
        # Reads look like the reverse reads of paired-ended data.
        # What we call the reverse primer is actually sequenced at the
        # single read's 5' end, so just for cutadapts benefit, here we're
        # swapping the notion of fwd and rev primers
        fwd_clean = assignment.rev_clean
        # rev_clean = assignment.fwd_clean
        fwd_primer = assignment.rev_primer
        rev_primer = assignment.fwd_primer
    else:
        fwd_clean = assignment.fwd_clean
        # rev_clean = assignment.rev_clean
        fwd_primer = assignment.fwd_primer
        rev_primer = assignment.rev_primer

    args = []  # args for cutadapt

    if not fwd_clean:
        for i in fwd_primer:
            args += ['-g', i.sequence]

    # always look for read-through primers
    for i in rev_primer:
        args += ['-a', rc(i.sequence)]

    if not args:
        raise RuntimeError('No args, no primers?')

    with ExitStack() as estack:
        if not fwd_clean:
            discards = find_5p_primer(
                fwd_primer,
                single_fastq,
                Prof.CONSISTENT,
                log,
                conda_env,
            )
            print(f'discarding {len(discards)} reads', file=log)

            single_tmp = estack.enter_context(NamedTemporaryFile('w+t'))
            filter_fastq(discards, single_fastq, single_tmp)

        cmd = [
            'cutadapt',
            *args,
            '--times', '2',  # remove both 5' primer and read-through 3' primer
            '--minimum-length', '50',  # avoid dada2 qual plotting breaking
            '--output', single_out,
            single_fastq if fwd_clean else single_tmp.name,
        ]
        print('command:\n', *cmd, file=log)
        conda_run(conda_env, cmd, check=True, stdout=log)


@logme()
def main_paired(
    assignment,
    fwd_fastq=None,
    rev_fastq=None,
    fwd_out=None,
    rev_out=None,
    log=None,
    conda_env=None,
):
    if assignment.rc_mode:
        raise ValueError('RC\'d paired data should not be a thing')

    if assignment.swapped:
        print('NOTICE: swapping fwd <-> rev raw fastq files',
              flush=True, file=log)
        temp = fwd_fastq
        fwd_fastq = rev_fastq
        rev_fastq = temp
        del temp

    args = []
    if not assignment.fwd_clean:
        for i in assignment.fwd_primer:
            args += ['-g', i.sequence]
    # always look for read-through primers
    for i in assignment.rev_primer:
        args += ['-a', rc(i.sequence)]
    if not assignment.rev_clean:
        for i in assignment.rev_primer:
            args += ['-G', i.sequence]
    # always look for read-through primers
    for i in assignment.fwd_primer:
        args += ['-A', rc(i.sequence)]

    if not args:
        raise RuntimeError('No args, no primers?')

    if assignment.fwd_clean:
        fwd_discards = set()
    else:
        fwd_discards = find_5p_primer(assignment.fwd_primer, fwd_fastq, Prof.CONSISTENT, log, conda_env)  # noqa:E501

    if assignment.rev_clean:
        rev_discards = set()
    else:
        rev_discards = find_5p_primer(assignment.rev_primer, rev_fastq, Prof.CONSISTENT, log, conda_env)  # noqa:E501

    with ExitStack() as estack:
        if discards := set(fwd_discards).union(rev_discards):
            print(f'discarding {len(discards)} read pairs', file=log)
            fwd_tmp = estack.enter_context(NamedTemporaryFile('w+t'))
            rev_tmp = estack.enter_context(NamedTemporaryFile('w+t'))
            filter_fastq(discards, fwd_fastq, fwd_tmp)
            filter_fastq(discards, rev_fastq, rev_tmp)

        cmd = [
            'cutadapt',
            *args,
            '--times', '2',  # remove both 5' primer and read-through 3' primer
            # e.g. primer dimers, avoid dada2 qual plotting breaking
            '--minimum-length', '50',
            '--output', fwd_out,
            '--paired-output', rev_out,
            '--info-file', Path(fwd_out).with_name('trim_info.txt'),
            fwd_tmp.name if discards else fwd_fastq,
            rev_tmp.name if discards else rev_fastq,
        ]
        print('command:\n', *cmd, file=log)
        conda_run(conda_env, cmd, check=True, stdout=log)


def load_target_info(target_info):
    with open(target_info) as ifile:
        info = json.load(ifile)

    if not (model_name := info.get('model_name')):
        raise ValueError('model_name is required')

    try:
        model = get_models()[model_name]
    except KeyError as e:
        raise ValueError(f'unknown model: {model_name}') from e

    if fwd_primer := info.get('fwd_primer'):
        for i in model.fwd_primers:
            if i.name == fwd_primer:
                fwd_primer = i
                break
        else:
            raise ValueError(
                f'Not a fwd primer in model {model_name}: {fwd_primer}'
            )

    if rev_primer := info.get('rev_primer'):
        for i in model.rev_primers:
            if i.name == rev_primer:
                rev_primer = i
                break
        else:
            raise ValueError(
                f'Not a rev primer in model {model_name}: {rev_primer}')

    if 'swapped' in info:
        swapped = info['swapped']
    elif info['layout'] == 'single':
        swapped = False
    else:
        raise ValueError('info does not have "swapped" key')

    if not isinstance(swapped, bool):
        raise ValueError(f'swapped must be boolean: {swapped}')

    rc = info.get('model_rc', False)

    clean = dict(
        fwd=info.get('fwd_clean'),
        rev=info.get('rev_clean'),
        fwd_rev=info.get('fwd_rev_clean'),
        rev_fwd=info.get('rev_fwd_clean'),
    )
    return fwd_primer, rev_primer, swapped, clean, rc


if __name__ == '__main__':
    cli()
