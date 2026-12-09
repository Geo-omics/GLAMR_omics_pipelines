"""
Collect targeting information for all samples of a dataset
"""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path
import re
from statistics import mean
import sys

from ..utils import logme, UsageError
from .hmm import HMM


TEST_FILE_PATTERN = 'guess*{sample_id}.txt'


def cli():
    argp = argparse.ArgumentParser(description=__doc__)
    argp.add_argument(
        'project_directory',
        help='The project directory, usually data/projects/<dataset> where the'
             ' last component of the given path is interpreted as the dataset '
             'ID.  This directory is expected to contain an "amplicons" '
             'subdirectory that in turn contains one subdirectory (or symlink)'
             ' per sample.',
    )
    argp.add_argument(
        '--outfile',
        help='Path to output file',
    )
    args = argp.parse_args()
    try:
        main(
            None,
            output=args.outfile,
            project_dir=args.project_directory,
        )
    except UsageError as e:
        argp.error(e)


INFILE_TAIL = Path('detect_region') / 'target_info.json'


@logme()
def main(infiles, output=None, split_config=None, dataset=None, project_dir=None):
    if split_config is None:
        split_config = {}

    # 1. get input files if needed
    if infiles is None:
        if project_dir is None:
            raise ValueError('either infiles or projects_dir must be given')
        project_dir = Path(project_dir)
        if not project_dir.is_dir():
            raise UsageError(f'no such directory: {project_dir}')

        infiles = find_info_files(project_dir)
    else:
        infiles = [Path(i) for i in infiles]

    if not infiles:
        raise UsageError('got no target info files to work with')

    # 2. extract sample IDs if possible
    samp_ids = []
    tail_len = len(INFILE_TAIL.parts)
    for i in infiles:
        if i.parts[-tail_len:] == INFILE_TAIL.parts:
            samp_ids.append(i.parents[tail_len - 1].name)
        else:
            samp_ids.append(i)

    data = list(zip(samp_ids, collect_target_data(infiles), strict=True))

    # 3. Add secondary (split) targets (if any)
    for samp_id, info in data.copy():
        if info.get('errors'):
            continue
        if secondary := get_secondary_target_info(info, split_config):
            data.append((samp_id, secondary))

    # 4. sort data by target and numeric sample ID:
    order_by = ('layout', 'model_name', 'fwd_primer', 'rev_primer')
    """ should be keys in target_info files, with str values """

    def sort_key(item):
        samp_id, row = item
        try:
            snum = int(samp_id.removeprefix('samp_'))
        except ValueError:
            snum = samp_id
        else:
            snum = str(snum)
        # map None (if key is not present) to something sorting after normal text
        return (*(row.get(i) or 'zzzz' for i in order_by), snum)
    data = sorted(data, key=sort_key)

    write_table(data, get_columns(data), output=output)
    return
    agg_data = aggregate(data, dataset=dataset)
    write_output(agg_data, output)


def get_secondary_target_info(info1, split_config):
    """
    Return the secondary (split) target, if one is configured, otherwise return None.
    """
    target = '.'.join((info1['model_name'], info1['fwd_primer'], info1['rev_primer']))
    conf = split_config.get(target)
    if not conf:
        return None

    try:
        hmm, fwd_primer, rev_primer = HMM.parse_target(conf['target'])
    except LookupError as e:
        raise ValueError(f'bad amplicon split configuration: {e}: {conf}')

    # copy clean status etc. from primary target
    info2 = info1.copy()
    for i in ['overlap_pct', 'gap', 'fwd_distance', 'rev_distance']:
        # Remove bits not needed (TODO?) and not overritten below
        info2.pop(i, None)
    info2['model_name'] = hmm.name
    info2['fwd_primer'] = fwd_primer.name
    info2['rev_primer'] = rev_primer.name

    # start/end: assume good data based on good original target
    start, end = hmm.get_target_interval(fwd_primer, rev_primer)
    max_len = end - start
    # read lengths: these may be difficult to come by, e.g. for 16S->18S split,
    # target guessing does not give good data for the 18S, so take lengths from
    # the original target, be aware reads could be longer.
    fwd_len = min(info1['fwd_hmmto'] - info1['fwd_hmmfrom'], max_len)
    rev_len = min(info1['rev_hmmto'] - info1['rev_hmmfrom'], max_len)

    info2['fwd_hmmfrom'] = start
    info2['fwd_hmmto'] = start + fwd_len
    info2['rev_hmmfrom'] = end - rev_len
    info2['rev_hmmto'] = end
    info2['overlap_start'] = max(info2['fwd_hmmfrom'], info2['rev_hmmfrom'])  # noqa:501
    info2['overlap_end'] = min(info2['fwd_hmmto'], info2['rev_hmmto'])
    info2['split'] = 'secondary'
    return info2


def find_info_files(project_dir):
    """ Get all target_info files for a given dataset """
    infiles = []
    for i in (project_dir / 'amplicons').iterdir():
        if not i.is_dir():
            continue

        if i.name.startswith('samp_'):
            if (file := i / INFILE_TAIL).is_file():
                infiles.append(file)
            else:
                print(f'[WARNING] target info missing: {file}')
    return infiles


def collect_target_data(infiles):
    """
    Collect data from target_info files
    """
    data = []
    for i in infiles:
        with open(i) as ifile:
            data.append(flatten(json.load(ifile)))

        # compile into abbreviated and sorted, non-redundant error listing
        # (expecting errors from guess_target script)
        errpat = re.compile(r'^E(?P<errnum>[0-9]+)')
        if errors := data[-1].get('errors'):
            errs = set()
            if isinstance(errors, list):
                try:
                    for err in errors:
                        if m := errpat.match(err):
                            errs.add(int(m['errnum']))
                        else:
                            errs.add(None)  # indicate other/unknown error
                except Exception as e:
                    raise RuntimeError(
                        # TODO: fix these
                        f'(EE) bug in processing the error lists: {type(errors)=} '
                        f'{errors=} {i=} original: {type(e).__name__}: {e}'
                    ) from e
            else:
                errs.add(None)
            inorder = sorted(i for i in errs if i)
            if None in errs:
                inorder.append('??')
            data[-1]['errors'] = ','.join(f'E{i}' for i in inorder)

    return data


def flatten(data):
    """ flatten dict-of-dicts into shallow dict """
    ret = {}
    for k, v in data.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                ret[f'{k}_{kk}'] = vv
        else:
            ret[k] = v
    return ret


def get_columns(data):
    ranks = {}
    for _, sample_data in data:
        for rank, key in enumerate(sample_data.keys()):
            if key not in ranks:
                ranks[key] = []
            ranks[key].append(rank)
    ranks = [(k, mean(rs)) for k, rs in ranks.items()]
    return [key for key, _ in sorted(ranks, key=lambda x: x[1])]


def write_table(data, columns, output=None):
    with ExitStack() as estack:
        if output is None:
            ofile = sys.stdout
        else:
            ofile = estack.enter_context(open(output, 'w'))

        columns = ['sample', *columns]
        ofile.write('\t'.join(columns))
        ofile.write('\n')
        for sample_id, sample_data in data:
            sample_data['sample'] = sample_id
            row = [str(sample_data.get(col, '')) for col in columns]
            ofile.write('\t'.join(row))
            ofile.write('\n')
        if output is not None:
            print(f'[OK] written {output}')


def write_output(data, output):
    out_txt = json.dumps(data, indent=4)
    if output is None:
        print(out_txt)
    else:
        with open(output, 'w') as ofile:
            ofile.write(out_txt)
            ofile.write('\n')
        print(f'[OK] written: {output}')


def aggregate(data, dataset=None):
    GROUP_KEY = ('layout', 'model_name', 'fwd_primer', 'rev_primer')
    groups = {}
    for sample_id, samp_data in data:
        key = tuple(samp_data.pop(i) for i in GROUP_KEY)
        if key not in groups:
            groups[key] = []

        groups[key].append(dict(sample_id=sample_id, **samp_data))

    # can't json-serialize the group key tuple as mapping key (must be string?)
    json_compat_data = []
    for key, group in groups.items():
        item = dict(zip(GROUP_KEY, key))
        item['samples'] = group
        json_compat_data.append(item)
    return json_compat_data


if __name__ == '__main__':
    cli()
