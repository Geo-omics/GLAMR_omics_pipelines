"""
Dispatch dada2 jobs for a dataset
"""
import argparse
from collections import Counter
from collections.abc import Mapping
from datetime import datetime
from enum import StrEnum
import filecmp
from os import environ, PathLike
from pathlib import Path
import re
import shutil
from tempfile import NamedTemporaryFile
from types import SimpleNamespace
import sys
from textwrap import dedent, wrap

from ..utils import UsageError
from . import get_models
from .hmm import HMM


SINGLE_MODE_THRESHOLT = 0.8
""" If there is only a single assigned target (besides UNKNOWN) and
the proportion of samples with this definite target is larger than this
thresholt, then all samples will be automatically assigned to this (mode)
target. """

DEFAULT_OUT_TARGETS = 'amplicon_target_assignments.tsv'
DEFAULT_OUT_DADA2_INPUT = 'dada2_input.tsv'

AUTO_OVERRIDE_PREFIX = '__AUTO__'


def cli():
    argp = argparse.ArgumentParser(description=__doc__)
    subp = argp.add_subparsers(
        dest='subcommand',
    )
    makep = subp.add_parser(
        'make',
        help='Do the dispatching, so make the three dispatch output files.',
    )
    makep.add_argument(
        'target_tabular_input',
        help='Input file, as made by amplicon.tabular_targets module',
    )
    makep.add_argument(
        '--out-assignments',
        metavar='<path>',
        default=DEFAULT_OUT_TARGETS,
        help=f'Path to target assignment output file.  This will a tab-'
             f'separated table listing samples and their amplicon targets.  '
             f'The file should normally be reviewed and amended for '
             f'correctness and completeness.  Defaults to '
             f'"{DEFAULT_OUT_TARGETS}"',
    )
    makep.add_argument(
        '--out-dada2-input',
        metavar='<path>',
        default='./dada2_input.tsv',
        help=f'Path to output dada2-input file.  This will be a '
             f'tab-separated table listing samples with their paths to raw '
             f'reads and other bits.  Defaults to "{DEFAULT_OUT_DADA2_INPUT}"',
    )
    spec2targetsp = subp.add_parser(
        'spec2targets',
        help='List possible primer combinations for given target spec',
    )
    spec2targetsp.add_argument('spec')
    argp.add_argument('--traceback', action='store_true',
                      help='always print traceback on error')
    args = argp.parse_args()
    try:
        match args.subcommand:
            case 'make':
                make(
                    args.target_tabular_input,
                    out_assignments=args.out_assignments,
                    out_dada2_input=args.out_dada2_input,
                )
            case 'spec2targets':
                spec2targets(args.spec)
            case _: raise ValueError('invalid subcommand')
    except UsageError as e:
        if args.traceback:
            raise e
        else:
            argp.error(e)


def make(
    target_tab,
    out_assignments=None,
    out_dada2_input=None,
):
    try:
        data = load_target_table(target_tab)
    except Exception as e:
        raise RuntimeError(
            f'failed loading file "{target_tab}": {e.__class__.__name__}: {e}'
        ) from e

    if not data:
        raise UsageError(f'No data in input file: {target_tab}')

    # sort by sample ID
    def by_samp_id_key(row):
        value = row['sample']
        try:
            value = int(value.removeprefix('samp_'))
        finally:
            return value
    data = sorted(data, key=by_samp_id_key)

    if (out_assignments := Path(out_assignments)).is_file():
        existing_assignments = AssignmentSet(out_assignments)
    else:
        existing_assignments = None

    assignments = dispatch(data, existing_assignments)
    assignments.to_file(out_assignments)
    write_dada2_input(get_dada2_input(data, assignments), out_dada2_input)


def load_target_table(input_file):
    """ Read input from tabular target info input file """
    hmms = get_models()
    rows = []
    with open(input_file) as ifile:
        header = None
        for lnum, line in enumerate(ifile, start=1):
            line = line.rstrip('\n')
            if not line.strip() or line.startswith('#'):
                continue

            if header is None:
                header = line.split('\t')
                continue

            row = dict(zip(header, line.split('\t')))

            # Convert row data in certain boolean columns
            for i in ['swapped', 'fwd_clean', 'rev_clean', 'model_rc']:
                if i in row:
                    match row[i]:
                        case 'True': row[i] = True
                        case 'False': row[i] = False
                        case _: row[i] = None

            if row.get('errors'):
                row['assignment'] = Assignment.UNKNOWN
            else:
                hmm = hmms[row['model_name']]
                start, end = \
                    hmm.get_target_interval(row['fwd_primer'], row['rev_primer'])
                layout = Assignment.LAYOUT(row['layout'])
                concat = False
                if layout is Assignment.LAYOUT.single:
                    swapped = False
                    rc_mode = row['model_rc']
                elif layout is Assignment.LAYOUT.paired:
                    swapped = row['swapped']
                    rc_mode = False
                    if row.get('overlap_start') and row.get('overlap_end'):
                        if int(row['overlap_end']) - int(row['overlap_start']) < 0:
                            # set concat mode if a gap is known, else keep default
                            concat = True

                row['assignment'] = Assignment(
                    hmm.name, start, end,
                    layout,
                    row['fwd_primer'],
                    row['rev_primer'],
                    fwd_clean=row['fwd_clean'],
                    rev_clean=row['rev_clean'],
                    swapped=swapped,
                    rc_mode=rc_mode,
                    concat=concat,
                )

            row.setdefault('override', '')
            row.setdefault('is_auto_override', False)
            rows.append(row)
    return rows


class InvalidAssignment(Exception):
    pass


class SpecialAssignment:
    """
    Utility class for descriptors for accessing special Assignment instances
    via class attribute
    """
    _objects = {}
    """ container to hold the special instances """

    @classmethod
    def _get_object(cls, objtype, name):
        if (objtype, name) not in cls._objects:
            cls._objects[(objtype, name)] = objtype(name)
        return cls._objects[(objtype, name)]

    def __set_name__(self, owner, name):
        self.name = name

    def __get__(self, obj, objtype):
        if obj is not None:
            raise RuntimeError('do not access special instances from another instance')
        return self._get_object(objtype, self.name)


class UniqueAndSpecial(type):
    """ Metaclass to get unique Assignment instances per spec """
    def __call__(cls, *args, **kwargs):
        """
        Allow the contructor Assignment() to be called either with a single
        positional argument, the "spec," or with an *args, **kwargs combination
        to be passed to __init__() for first-time construction from target
        table data.  In either case the instance cache is consulted.
        """
        if len(args) == 1 and not kwargs:
            obj = None
            spec = args[0]
        else:
            # direct contruction, first get spec to allow checking the cache,
            # so may or may not keep the instance we create here
            obj = cls.__new__(cls)
            cls.__init__(obj, *args, **kwargs)
            spec = str(obj)

        if spec not in cls._instances:
            if obj is None:
                if spec in cls._specials:
                    kwargs = {'special': spec}
                else:
                    kwargs = cls.spec_to_kwargs(spec)
                obj = cls.__new__(cls)
                cls.__init__(obj, **kwargs)
            cls._instances[spec] = obj

        return cls._instances[spec]

    def __init__(cls, name, bases, attrs):
        super().__init__(name, bases, attrs)
        cls._instances = {}
        cls._specials = [
            name for name, attr in attrs.items()
            if isinstance(attr, SpecialAssignment)
        ]
        cls._hmm_models = get_models()


class Assignment(metaclass=UniqueAndSpecial):
    """ Representation of a sample's target assignment """
    # Read-mode indicator codes for string representation:
    single = r'(?P<single>-(-|(?P<rc_mode>x))-)'  # --- or -x-
    # === or =s= or =|s= or =|=
    paired = r'(?P<paired>=(=|(?P<cat1>\|)?(?P<swapped>s)|(?P<cat2>\|))=)'
    primer_name = r'[a-zA-Z0-9_-]+'  # a single primer name
    primer_list = rf'{primer_name}(,{primer_name})*'
    fwd = rf'((?P<fwd_dirty>{primer_list})|\[(?P<fwd_clean>{primer_list})\])'
    rev = rf'((?P<rev_dirty>{primer_list})|\[(?P<rev_clean>{primer_list})\])'

    read_mode_pat = re.compile(rf'^{fwd}({single}|{paired}){rev}$')

    LAYOUT = StrEnum('Layout', 'paired single')

    UNKNOWN = SpecialAssignment()
    SKIP = SpecialAssignment()
    INVALID = SpecialAssignment()

    def __init__(
        self,
        hmm=None,
        start=None,
        end=None,
        layout=None,
        fwd_primer=None,
        rev_primer=None,
        fwd_clean=True,
        rev_clean=True,
        swapped=False,
        rc_mode=False,
        concat=False,
        special=None,
    ):
        if special is not None:
            self.special = str(special)
            return

        try:
            self.hmm = self._hmm_models[hmm]
        except KeyError:
            raise InvalidAssignment(f'invalid hmm model name: {hmm}')

        if 0 <= start < self.hmm.length:
            self.start = start
        else:
            raise InvalidAssignment(f'invalid start value: {start}')

        if start < end <= self.hmm.length:
            self.end = end
        else:
            raise InvalidAssignment(f'invalid end value: {end}')

        self.layout = self.LAYOUT(layout)

        self.fwd_primer = []
        for i in fwd_primer.split(','):
            try:
                self.fwd_primer.append(self.hmm.fwd_primer[i])
            except KeyError:
                raise InvalidAssignment(f'{self.hmm} has no such fwd primer: {i}')

        self.rev_primer = []
        for i in rev_primer.split(','):
            try:
                self.rev_primer.append(self.hmm.rev_primer[i])
            except KeyError:
                raise InvalidAssignment(f'{self.hmm} has no such rev primer: {i}')

        self.fwd_clean = fwd_clean
        self.rev_clean = rev_clean

        if not isinstance(swapped, bool):
            raise TypeError(f'swapped must be boolean: {swapped=}')
        if swapped and self.layout is self.LAYOUT.single:
            raise ValueError('can not be swapped w/single layout')
        if not isinstance(rc_mode, bool):
            raise TypeError(f'rc_mode must be boolean: {rc_mode=}')
        if rc_mode and self.layout is self.LAYOUT.paired:
            raise ValueError('can not be in rc_mode w/paired layout')
        if not isinstance(concat, bool):
            raise TypeError(f'concat must be boolean: {concat=}')
        if concat and self.layout is self.LAYOUT.single:
            raise ValueError('can not have concat mode w/single layout')
        self.swapped = swapped
        self.rc_mode = rc_mode
        self.concat = concat
        self.special = None

    def __str__(self):
        if self.special:
            return self.special
        return self.target + (':' + self.format_mode() if self.fwd_primer else '')

    def __repr__(self):
        cls_name = type(self).__name__
        if self.special:
            return f'{cls_name}.{self.special}'
        else:
            return f'{type(self).__name__}("{self}")'

    def __hash__(self):
        return hash(str(self))

    def __eq__(self, other):
        return str(self) == str(other)

    def format_mode(self):
        if self.layout == self.LAYOUT.single:
            infix = '-x-' if self.rc_mode else '---'
        elif self.layout == self.LAYOUT.paired:
            if self.concat:
                infix = '=|s=' if self.swapped else '=|='
            else:
                infix = '=s=' if self.swapped else '==='
        else:
            raise ValueError('invalid case')

        fwd_primer = ','.join(i.name for i in self.fwd_primer)
        rev_primer = ','.join(i.name for i in self.rev_primer)

        fwd = '[' + fwd_primer + ']' if self.fwd_clean else fwd_primer
        rev = '[' + rev_primer + ']' if self.rev_clean else rev_primer
        return f'{fwd}{infix}{rev}'

    @classmethod
    def spec_to_kwargs(cls, spec):
        """
        Parse regular amplicon target assignment spec strings into __init__() kwargs.

        Takes a str and returns a dict.  Raises InvalidAssignment for invalid
        specs.
        """
        kwargs = SimpleNamespace()

        target, _, read_mode = spec.partition(':')
        kwargs.hmm, _, coords = target.partition('.')
        start, _, end = coords.partition('-')
        try:
            kwargs.start = int(start)
            kwargs.end = int(end)
        except ValueError as e:
            raise InvalidAssignment(f'failed parsing start/end: {e}') from e

        m = cls.read_mode_pat.search(read_mode)
        if m is None:
            raise InvalidAssignment(
                f'Failed parsing read-mode indicator in "{read_mode}"'
            )

        read_mode = m.groupdict()

        kwargs.swapped = False if read_mode['swapped'] is None else True
        kwargs.rc_mode = False if read_mode['rc_mode'] is None else True
        kwargs.concat = any((read_mode['cat1'], read_mode['cat2']))
        if read_mode['single'] is None and read_mode['paired'] is not None:
            kwargs.layout = cls.LAYOUT.paired
        elif read_mode['single'] is not None and read_mode['paired'] is None:
            kwargs.layout = cls.LAYOUT.single
        else:
            raise RuntimeError('invalid case')

        if fwd_primer := read_mode['fwd_clean']:
            kwargs.fwd_clean = True
        elif fwd_primer := read_mode['fwd_dirty']:
            kwargs.fwd_clean = False
        else:
            raise RuntimeError('invalid case')

        if rev_primer := read_mode['rev_clean']:
            kwargs.rev_clean = True
        elif rev_primer := read_mode['rev_dirty']:
            kwargs.rev_clean = False
        else:
            raise RuntimeError('invalid case')

        kwargs.fwd_primer = fwd_primer
        kwargs.rev_primer = rev_primer
        return vars(kwargs)

    @property
    def target(self):
        return f'{self.hmm}.{self.start}-{self.end}'


class AssignmentSet(Mapping):
    @classmethod
    def read_assignment_file(cls, path):
        """
        Read and parse an assignment file.

        Returns list of tuples (sample_id, assignment, original_assignment)
        """
        data = []
        with open(path) as ifile:
            for lnum, line in enumerate(ifile, start=1):
                # The parsing below tolerates a bit, since the file may be manually
                # edited
                line = line.strip()
                if line.startswith('#') or not line:
                    continue

                # require two fields, override is an optional third field,
                # ignore anything beyond that (could be used for a comment)
                # Delimiter is any blank space
                sample_id, spec, *override = line.split(maxsplit=3)

                if sample_id == 'sample' and spec == 'assignment' and not data:
                    # header line
                    continue

                override = ' '.join(override)
                override, _, _ = override.partition('#')  # remove any comment
                override = override.strip()

                if override:
                    orig_spec = spec
                    spec = override.removeprefix(AUTO_OVERRIDE_PREFIX)
                else:
                    orig_spec = None

                if not spec:
                    raise RuntimeError(f'empty assignment at line {lnum} in {path}')

                try:
                    assignment = Assignment(spec)
                except InvalidAssignment as e:
                    print(
                        f'[ERROR] Invalid target assignment in {path} on line {lnum} '
                        f'with {sample_id=}: {e}'
                    )
                    assignment = Assignment.INVALID
                    manual_override = False
                else:
                    if override and not override.startswith(AUTO_OVERRIDE_PREFIX):
                        manual_override = True
                    else:
                        manual_override = False

                orig = None
                if manual_override:
                    try:
                        orig = Assignment(orig_spec)
                    except InvalidAssignment:
                        pass

                data.append((sample_id, assignment, orig))
        return data

    def __init__(self, arg):
        """
        Set up instance

        arg:
            This can be the path of an assignment file or a list of tuples of
            (sample_id, assignment, original | None)
        """
        self._overrides = {}
        self._groups = {}
        self._sample_ids = set()
        self.auto_override = None

        if isinstance(arg, (str, PathLike)):
            data = self.read_assignment_file(arg)
        else:
            data = arg  # assume a properly formed list

        for sample_id, assignment, orig in data:
            self._sample_ids.add(sample_id)

            if orig is not None:
                self.add_manual_override(sample_id, orig, assignment)

                if assignment is Assignment.SKIP:
                    if sample_id in self.get_skips(inclusive=True):
                        # both assignments of a read split case got
                        # overridden as SKIP, an odd corner case, do not
                        # add this one as it will raise a duplicate error
                        continue

            if assignment not in self._groups:
                self._groups[assignment] = set()

            if sample_id in self._groups[assignment]:
                raise ValueError('duplicate: {sample_id} -> {assignment}')

            self._groups[assignment].add(sample_id)

    def __len__(self):
        return len(self._sample_ids)

    def __iter__(self):
        return iter(self._sample_ids)

    def __getitem__(self, key):
        """
        get proper assignment

        Key can be a sample_id or a tuple of sample_id and secondary key (HMM name)
        """
        if isinstance(key, str):
            # just a sample ID, see if there is a unique full key
            values = [
                assignment
                for assignment, group in self._groups.items()
                if key in group and not assignment.special
            ]
        else:
            sample_id, secondary_key = key
            values = [
                assignment
                for assignment, group in self._groups.items()
                if not assignment.special and assignment.hmm.name == secondary_key
                and sample_id in group
            ]
        match len(values):
            case 0: raise KeyError(key)
            case 1: return values[0]
            case _: raise KeyError(f'multiple values for {key}')

    def add_manual_override(self, sample_id, original, override):
        """ add a manual override """
        if override in (Assignment.UNKNOWN, Assignment.INVALID):
            raise ValueError(f'overriding with {override} is not valid')

        if sample_id not in self._overrides:
            self._overrides[sample_id] = []

        for a, b in self._overrides[sample_id]:
            if a == original and b == override:
                raise ValueError(f'duplicate: {sample_id}: {original} -> {override}')
            if b == override and override is not Assignment.SKIP:
                raise ValueError(
                    f'override to same assignment (only SKIPs allowed here) '
                    f'{sample_id}: {original} -> {override} (but also {a=})'
                )

        self._overrides[sample_id].append((original, override))

    def get_list(self, sample_id):
        """ get all assignments and always return as a list """
        return [
            assignment
            for assignment, group in self._groups.items()
            if sample_id in group
        ]

    def list(self):
        """ Return all proper assignments """
        return [
            (sample_id, a)
            for sample_id in self
            for a in self.get_list(sample_id)
            if not a.special
        ]

    def get_skips(self, inclusive=False):
        """
        Get list of sample IDs to skip

        inclusive (bool):
            If True and a sample has multiple assignments one of which is not a
            skip, then it is not included here.
        """
        return [
            i for i in self._groups.get(Assignment.SKIP, [])
            if all(j.special for j in self.get_list(i))
        ]

    def get_overridden(self, sample_id, assignment):
        """
        Get the original of a manual override.

        Returns None if the assignment is not a manual override.
        """
        for orig, override in self._overrides.get(sample_id, []):
            if override is assignment:
                # TODO: what if there are mutiple?
                return orig
        return None

    def get_manual_override(self, sample_id, original):
        """
        Get the override assignment for given sample ID and original assignment.

        Returns None if there is no matching override.
        """
        for orig, override in self._overrides.get(sample_id, []):
            if orig is original:
                # TODO: what if there are multiple?
                return override
        return None

    def has_unknowns(self):
        return Assignment.UNKNOWN in self._groups

    def samples_with_spec(self, target_spec):
        """
        Return IDs of samples with assignment equal to give spec

            spec: A str, indicating a dada2 run, so hmm and coordinates,
            without the primer/mode part.
        """
        sample_ids = []
        for assignment, group in self._groups.items():
            if not assignment.special and assignment.target == target_spec:
                sample_ids.extend(group)
        return sample_ids

    def get_stats(self):
        """ Get assignments statistics """
        counts = Counter()
        for assignment, group in self._groups.items():
            counts[assignment] = len(group)
        return counts

    @staticmethod
    def group_count_add(group_counts, assignment, count):
        """
        Helper to add count to assignment group

        group_counts:
            The group counts dict structure.  This will be modified in-place.
        asssignment:
            an instance of Assignment
        count [int]:
            How may to add.  If negative, the count will be reduced instead.

        Returns None.
        """
        if assignment.special:
            target = str(assignment)
        else:
            target = assignment.target

        if target not in group_counts:
            group_counts[target] = {'count': 0, 'modes': Counter()}

        group_counts[target]['count'] += count
        if not assignment.special:
            group_counts[target]['modes'][assignment] += count

        if group_counts[target]['count'] == 0:
            del group_counts[target]

    def get_group_counts(self, with_overrides=True):
        """
        Helper to count assignments and sort them into dada2 job groups

        Counts the different targets and then the different modes within each
        target if applicable.

        with_overrides [bool]:
            If True, then return counts with overrides applied.
        """
        group_counts = {}
        for assignment, samples in self._groups.items():
            self.group_count_add(group_counts, assignment, len(samples))

        if not with_overrides:
            for sample_overrides in self._overrides.values():
                for original, override in sample_overrides:
                    # remove override count
                    self.group_count_add(group_counts, override, -1)
                    # restore original count
                    self.group_count_add(group_counts, original, 1)

        return dict(sorted(group_counts.items(), key=lambda x: -x[1]['count']))

    def do_auto_overrides(self):
        """
        Assess auto-override

        This should be called before writing assignments to file.
        """
        groups = self.get_group_counts()
        if len(groups) != 2:
            return

        (top_target, top_grp_info), (minor_target, minor_grp_info) = groups.items()
        top_count = top_grp_info['count']
        top_modes = top_grp_info['modes']
        minor_count = minor_grp_info['count']

        if minor_target != str(Assignment.UNKNOWN):
            return

        if len(top_modes) != 1:
            return

        # Have a single distinct assignment plus some UNKNOWNs
        top_assignment = list(top_modes)[0]
        if top_assignment.special:
            return

        total = sum(i['count'] for i in groups.values())
        if (top_count / total) < SINGLE_MODE_THRESHOLT:
            return

        print(f'Single-target-mode detected, overriding {minor_count} stray (unknown) '
              f'target assignments to {top_assignment}')

        self.auto_override = top_assignment

    @classmethod
    def sort_output_rows(cls, rows):
        """
        Some clever sorting for output rows

        We assume that usually runs of numbered samples have the same target.
        Accordingly, rows get grouped by target.  And within a target group
        samples get ordered by number.  Specials are sorted, on a best-effort
        base, within the group its samples is numbered by.
        """
        num2targets = {}
        for sample_id, assignment, _ in rows:
            if assignment.special:
                continue
            try:
                num = int(sample_id.removeprefix('samp_'))
            except ValueError:
                continue
            num2targets[num] = assignment.target

        def sortkey(row):
            """
            returns a (str, int, str) triple (target, num, sample_id)
            """
            sample_id, assignment, _ = row
            try:
                num = int(sample_id.removeprefix('samp_'))
            except ValueError:
                if assignment.special:
                    return (str(assignment), sys.maxsize, sample_id)
                else:
                    return (assignment.target, sys.maxsize, sample_id)

            if not assignment.special:
                return (assignment.target, num, sample_id)

            nearest = None
            for other, target in num2targets.items():
                diff = abs(other - num)
                if nearest is None or diff < nearest[0]:
                    nearest = (diff, {target})
                elif diff == nearest[0]:
                    # track ties
                    nearest = (diff, nearest[1] | {target})

            if nearest is None:
                return (str(assignment), sys.maxsize, sample_id)
            else:
                # pick first among ties to ensure stability across consecutive
                # runs (rows might flip back and forth)
                target = sorted(nearest[1])[0]
                return (target, num, sample_id)

        return sorted(rows, key=sortkey)

    def to_file(self, path):
        """ Write the target assignment file """
        rows = []
        for sample_id in self._sample_ids:
            for assignment in self.get_list(sample_id):
                original = self.get_overridden(sample_id, assignment)
                if original is None:
                    if assignment is Assignment.UNKNOWN and self.auto_override:
                        # auto-override of unknown
                        row = (
                            sample_id,
                            assignment,
                            AUTO_OVERRIDE_PREFIX + str(self.auto_override),
                        )
                    else:
                        # regular assignment, no override
                        row = (sample_id, assignment, '')
                else:
                    # manual override
                    row = (sample_id, original, assignment)

                rows.append(row)

        # sort mostly by assignment target
        rows = self.sort_output_rows(rows)

        headline = '*** This file assigns each sample to an amplicon target ***'
        preamble = """
            How to manually override: write a correctly formatted target spec
            into the third column.  The format is
            HMM_NAME.START-END:FWD_PRIMERS<MODE>REV_PRIMERS.  Each primer may
            be a single primer name or a comma-separated list of such primer
            names.  If the primers are already removed from the data they must
            be put into brackets.  The MODE is three-characters long, where ===
            indicates paired-end data and --- indicates single-ended data.  It
            may contain some special-purpose modifiers.  You may add additional
            comment lines as needed.  After editing this file, you must delete
            the dada2_input file and any dada2 output for dada2 runs that would
            be affected by your changes and then re-run the workflow.
        """

        path = Path(path)
        print(f'Writing {path} ... ', end='', flush=True)
        with NamedTemporaryFile(mode='w+') as tmpfile:
            preamble = '\n# '.join(wrap(dedent(preamble), width=70))
            tmpfile.write(f'#  {headline}\n#{preamble}\n#\n')
            tmpfile.write('# Detected targets (before overrides):\n')
            for target, grp_info in self.get_group_counts(with_overrides=False).items():
                count = grp_info['count']
                modes = grp_info['modes']
                tmpfile.write(f'# {count:>4}  x  ')
                match len(modes):
                    case 0: tmpfile.write(f'{target}\n')  # special assignment
                    case 1: tmpfile.write(f'{list(modes)[0]}\n')  # print full spec
                    case _:
                        tmpfile.write(f'{target}\n')
                        for assignment, count in modes.most_common():
                            tmpfile.write(f'#         +{assignment} ({count})\n')

            header = ('sample', 'assignment', 'override')
            tmpfile.write('\t'.join(header))
            tmpfile.write('\n')
            for row in rows:
                tmpfile.write('\t'.join(str(i) for i in row))
                tmpfile.write('\n')

            tmpfile.seek(0)
            if path.exists():
                if filecmp.cmp(path, tmpfile.name, shallow=False):
                    print('already is up-to-date [OK]')
                    return
                else:
                    # make backup copy
                    mtime = (
                        datetime
                        .fromtimestamp(path.stat().st_mtime)
                        .isoformat()
                    )
                    backup = path.with_name(path.name + '.' + mtime)
                    print(f'making backup: {backup} ... ', end='', flush=True)
                    path.rename(backup)

            with open(path, 'w') as ofile:
                tmpfile.seek(0)
                shutil.copyfileobj(tmpfile, ofile)

        print('[Done]')


def dispatch(data, existing_assignments):
    """
    Partition the samples and apply auto overrides

    data [list of dicts]:
        Data from target_info file with assignments, one dict per row.

    existing_assignments:
        Instance of AssignmentSet from an existing assignments file or None.
    """
    print('Dispatching...')
    args = []
    for row in data:
        if existing_assignments is None:
            override = None
        else:
            override = existing_assignments.get_manual_override(
                row['sample'],
                row['assignment'],
            )
        if override:
            args.append((row['sample'], override, row['assignment']))
        else:
            args.append((row['sample'], row['assignment'], None))

    assignments = AssignmentSet(args)

    groups = assignments.get_group_counts()

    for target, grp_info in groups.items():
        count = grp_info['count']
        print(f'  {count:>4} samples assigned to ', end='')
        modes = grp_info['modes']
        match len(modes):
            case 0: print(target)
            case 1: print(list(modes)[0])  # print full assignment
            case _:
                print(target)
                for assignment, count in modes.most_common():
                    print(f'                     {count} x {assignment}')

    assignments.do_auto_overrides()
    return assignments


def get_dada2_input(data, assignments):
    """ Compile the dada input from the data """
    # For testing, set env variable to pass the raw reads to dada2
    skip_cleaning = bool(environ.get('NO_PRIMER_REMOVAL'))

    EXTRA_KEYS_PAIRED = [
        'fwd_hmmfrom', 'fwd_hmmto', 'rev_hmmfrom', 'rev_hmmto', 'overlap_start',
        'overlap_end',
    ]
    """ bits to be copied, as needed by code/ampliconTrunc.R or amplicon_single.R
    Will be omitted for samples with assignment override. """

    prefix = 'raw' if skip_cleaning else 'clean'
    all_info = []
    for row in data:
        assignment = assignments.get((row['sample'], row.get('model_name')))
        if assignment is None:
            if Assignment.UNKNOWN in assignments.get_list(row['sample']):
                assignment = assignments.auto_override

        if assignment is None:
            # SKIPs or UNKNOWNs are not passed on to dada2
            continue

        base = Path('amplicons', row['sample'])

        info = {
            'sample': row['sample'],
        }
        info['target'] = assignment.target

        split_infix = ''
        if 'split' in row:
            if row['split']:
                # extra infix for the secondary side of split
                split_infix = assignment.hmm.name + '_'

        if row['layout'] == 'paired':
            # set default blank values
            info['fwd_fastq'] = None
            info['rev_fastq'] = None
            for key in EXTRA_KEYS_PAIRED:
                info[key] = None

            fwd_infix = 'fwd'
            rev_infix = 'rev'
            if assignment.swapped:
                # "Fix" the swap
                if skip_cleaning:
                    # Normally the remove_primer module will switch the raw
                    # files for us and the clean files will always get the
                    # correct names, but if we skip cleaning the raw files must
                    # be switched here
                    fwd_infix = 'rev'
                    rev_infix = 'fwd'
                if not row['override']:
                    for key in EXTRA_KEYS_PAIRED:
                        if 'fwd' in key:
                            key2 = key.replace('fwd', 'rev')
                        elif 'rev' in key:
                            key2 = key.replace('rev', 'fwd')
                        else:
                            key2 = key
                        info[key2] = row[key]
            else:
                # keep all as-is
                if not row['override']:
                    for key in EXTRA_KEYS_PAIRED:
                        info[key] = row[key]

            fwd_fq = f'{prefix}_{fwd_infix}_{split_infix}reads.fastq.gz'
            rev_fq = f'{prefix}_{rev_infix}_{split_infix}reads.fastq.gz'

            # Modulo starting with amplicons/ these must correspond to output
            # files of Snakemake rule get_reads_paired or remove_primers_pe
            info['fwd_fastq'] = base / 'reads' / fwd_fq
            info['rev_fastq'] = base / 'reads' / rev_fq

        elif row['layout'] == 'single':
            if None in (row['fwd_clean'], row['rev_clean']):
                info['single_fastq'] = None
            else:
                # Modulo starting with amplicons/ this must correspond to
                # output file of Snakemake rule get_reads_single or
                # remove_primers_se
                info['single_fastq'] = \
                    base / 'reads' / f'{prefix}_single_reads.fastq.gz'
        else:
            raise ValueError('invalid layout')

        all_info.append(info)

    return all_info


def write_dada2_input(rows, output_file):
    """ Write the dada2-input file """
    print(f'Writing {output_file} ... ', end='', flush=True)
    with open(output_file, 'w') as ofile:
        if rows:
            cols = list(rows[0].keys())
            header = '\t'.join(cols) + '\n'
            ofile.write(header)
            for row in rows:
                ofile.write('\t'.join(str(row[i] or '') for i in cols))
                ofile.write('\n')
        else:
            ofile.write(
                '# this file is empty because no samples were assigned a dada2 run'
            )
    print('[Done]')


def get_fastq_files(dada2_input, samples):
    """
    Get selected list of fastq files from dada2_input file

    dada2_input: str or Path to a dada2_input file
    samples: list of sample IDs

    Returns list of str
    """
    samples = set(samples)
    with open(dada2_input) as ifile:
        head = ifile.readline().strip().split('\t')
        if head[0] != 'sample':
            raise RuntimeError('first column must be "sample"')

        # figure out where the fastq paths are stored
        col_idxs = []
        try:
            col_idxs.append(head.index('fwd_fastq'))
            col_idxs.append(head.index('rev_fastq'))
        except ValueError as e1:
            try:
                col_idxs.append(head.index('single_fastq'))
            except ValueError as e2:
                raise RuntimeError(f'Unexpected file header: {e1} and {e2}') from e1

        file_list = []
        for line in ifile:
            row = line.strip().split('\t')
            if row[0] not in samples:
                continue
            for i in col_idxs:
                file_list.append(row[i])

    return file_list


def spec2targets(spec):
    try:
        hmm, fwd_primers, rev_primers = HMM.spec2targets(spec)
    except Exception as e:
        raise UsageError(f'Error parsing the given spec {spec=}: {e}') from e

    if not fwd_primers and not rev_primers:
        print(hmm.name)
    else:
        for i in fwd_primers:
            for j in rev_primers:
                print(f'{hmm.name}.{i.name}.{j.name}')


if __name__ == '__main__':
    cli()
