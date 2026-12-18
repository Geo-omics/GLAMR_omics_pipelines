"""
Post-workflow code
"""
import argparse
import bisect
from contextlib import ExitStack
from datetime import datetime, UTC
from hashlib import file_digest
from io import BytesIO, StringIO
from itertools import chain, groupby
import json
import os
from pathlib import Path
import re
import shutil
from subprocess import run, PIPE
import sys

import yaml

from .utils import IncomparableVersions, PipelineVersion, try_getting_lock


BASE_SNAKEMAKE_CONDA_ENV = 'config/conda_yaml/snakemake.yaml'
""" conda env definition that snakemake runs under """


_deps = {}


def dependencies(env_dir):
    pkgname_pat = re.compile(r'^([\w.-]+)(.*)')
    deps = set()
    for i in Path(env_dir).glob('*.yaml'):
        with open(i) as ifile:
            spec = yaml.load(ifile, yaml.CLoader)
            for j in spec['dependencies']:
                m = pkgname_pat.match(j)
                pkg, version = m.groups()
                deps.add(pkg)
    return deps


class JobIdReused(Exception):
    pass


def check_log_dir(logdir, glob=None, output=None):
    """
    Survey all the snakemake log files for certain pathologies.
    """
    if output is None:
        outfile = sys.stdout
    else:
        outfile = open(output, 'w')

    logdir = Path(logdir)
    if glob is None:
        it = logdir.iterdir()
    else:
        it = logdir.glob(glob)

    for i in it:
        status = ''
        complete = None
        wflowerr = None
        lastline = None
        okpostpr = None
        jobcount = 0
        with i.open() as ifile:
            for lnum, line in enumerate(ifile, start=1):
                if line.startswith('Complete log(s): '):
                    complete = lnum
                elif line.startswith('WorkflowError:'):
                    wflowerr = lnum
                elif line.startswith('[OK] post-production done'):
                    okpostpr = lnum
                elif line.startswith('Finished jobid: '):
                    jobcount += 1
            lastline = lnum

        if wflowerr:
            if complete and wflowerr == complete + 1:
                # regular workflow error
                status = 'WorkflowError'
            elif complete:
                # complete not immediately before WorkflowError
                status = f'WorkflowError at {wflowerr} but {complete=}'
            else:
                status = 'WorkflowError (no complete)'
        elif okpostpr:
            # all good, new way
            status = 'OK'
        elif complete:
            if complete == lastline:
                # all good, the old way
                status = 'OK'
            else:
                # post-production errors?
                status = 'complete not last'
        else:
            status = 'not complete'

        print(i.name, jobcount, status, sep='\t', file=outfile)

    if output is not None:
        outfile.close()


def get_info_from_log(log):
    """
    Collect certain information from a snakemake run's log file

    Returns a tuple of (1) a list (of pairs of) output files and corresponding
    rule name and (2) the log's pipeline version.
    """
    rule_keywords = ['checkpoint', 'rule', 'localrule', 'localcheckpoint']
    rule_pat = re.compile(
        r'^(' + r'|'.join(rule_keywords) + r') (?P<rule_name>\w+):\n'
        r'(?P<keyvals>(\s+\w+: .*\n)+)',
        re.MULTILINE
    )
    # old finished pattern for most logs before April 2025 or so
    finished_pat_old = re.compile(
        r'^Finished job (?P<jobid>[0-9]+)',
        re.MULTILINE,
    )
    finished_pat = re.compile(
        r'^Finished jobid: (?P<jobid>[0-9]+)',
        re.MULTILINE,
    )
    version_pat = re.compile(
        rf'^{PipelineVersion.LOG_MSG_PREFIX}(?P<version>.*)$',
        re.MULTILINE,
    )

    linepos = [0]  # index to get line numbers for error messages
    with open(log) as ifile:
        log_txt = ifile.read()
        ifile.seek(0)
        for line in ifile:
            linepos.append(linepos[-1] + len(line))

    def linenum(pos_or_match):
        if isinstance(pos_or_match, int):
            pos = pos_or_match
        else:
            # assume re.Match object, use start position
            pos = pos_or_match.start()
        return bisect.bisect_right(linepos, pos)

    if m := version_pat.search(log_txt):
        pl_version = m['version']
    else:
        pl_version = None

    no_output_jobs = set()
    jobs = {}
    for m in rule_pat.finditer(log_txt):
        job = {}
        job['name'] = m['rule_name']
        jobid = None

        for line in m['keyvals'].splitlines():
            key, _, value = line.strip().partition(': ')
            match key:
                case 'output':
                    if 'output' in job:
                        raise RuntimeError('duplicate output line')
                    job['output'] = [
                        i.removesuffix(' (update)')
                        for i in value.split(', ')
                    ]
                case 'jobid':
                    if jobid is not None:
                        raise RuntimeError('duplicate jobid in job block')
                    jobid = int(value)
                case _:
                    pass

        if jobid is None:
            raise RuntimeError(
                f'jobid missing near line {linenum(m)} {m=}'
            )

        if jobid in jobs or jobid in no_output_jobs:
            raise JobIdReused(
                f'duplicate jobid {jobid} near line {linenum(m)}'
            )

        if 'output' not in job:
            # e.g. target rule
            no_output_jobs.add(jobid)
            continue

        job['lines'] = (linenum(m.start()), linenum(m.end()))  # for debugging
        jobs[jobid] = job

    data = []
    it0 = finished_pat_old.finditer(log_txt)
    it1 = finished_pat.finditer(log_txt)
    for m in chain(it0, it1):
        jobid = int(m['jobid'])
        if jobid in no_output_jobs:
            continue
        try:
            job = jobs[jobid]
        except KeyError:
            print(f'for log file {log}')
            print(f'unknown jobid {jobid} near line {linenum(m)}')
            raise

        for i in jobs[jobid]['output']:
            data.append((i, jobs[jobid]['name']))

    return data, pl_version


def read_omics_checkout(checkout_file):
    """
    Helper to read and parse the checkout file and return dict mapping files to
    most recent mtime.
    """
    MIN_TIME = datetime.min.replace(tzinfo=UTC)
    most_recent = {}
    with open(checkout_file) as ifile:
        for line in ifile:
            mtime, version, rule, path = line.rstrip('\n').split('\t')
            mtime = datetime.fromisoformat(mtime)
            if most_recent.get(path, MIN_TIME) < mtime:
                most_recent[path] = mtime
    return most_recent


def update_omics_checkout(
    output_files,
    data_root,
    version_before_mtime=False,
    checkout_file=None,
    start_time=None,
    extra_suffix=None,
    dry_run=False,
):
    """
    Update checkout file by appending one line for each new or newer file.

    output_files:
        List of tuples (output file, rule name)

    checkout_file:
        Path to new or existing checkout file.  If this is None, then the
        output file will be written to stdout instead.

    start_time:
        A datetime instance of when the workflow started.

    Returns dict of statistics.
    """
    # Below, we resolve() to prevent path traversal escape from data root with
    # Snakemake output files.
    data_root = Path(data_root).resolve(strict=True)

    old_data = {}
    if checkout_file:
        checkout_file = Path(checkout_file)
        if checkout_file.is_file():
            old_data = read_omics_checkout(checkout_file)

    if version_before_mtime:
        # Get list of pairs (commit time, commit hash)
        cmd = ['git', 'log', '--format=%cI %h']
        p = run(cmd, check=True, stdout=PIPE)
        git_commits = [
            line.strip().split(' ', maxsplit=1)
            # git log has most recents first, reverse for bisect's benefit
            for line in reversed(p.stdout.decode().splitlines())
        ]
        git_commits = [
            (datetime.fromisoformat(t), h)
            for t, h in git_commits
        ]
        version_str_cache = {}
    else:
        version = PipelineVersion.current()

    missing = no_change = ignored = errors = 0
    new_data = []
    for path00, rule in output_files:
        # The paths here should start with data/ or are otherwise relative to
        # the data root
        path0 = Path(path00)
        if path0.is_absolute():
            try:
                # make it a relative path (to data_root's parent so we keep
                # 'data' as first part
                path0 = path0.relative_to(data_root.parent)
            except ValueError:
                # it's not a subpath
                # TODO: some files get saved outside of data_root, unsure how
                # to handle these
                ignored += 1
                continue

        if path0.parts[0] != 'data':
            # TODO: some files get saved outside of data_root, unsure how to
            # handle these
            ignored += 1
            continue

        try:
            path = (data_root.parent / path0).resolve(strict=True)
        except (FileNotFoundError, NotADirectoryError):
            # e.g. output file marked temp()
            # or replay of old log file, data deleted long time ago
            missing += 1
            continue
        except PermissionError:
            # TODO: needs reporting
            errors += 1
            continue

        try:
            relpath = path.relative_to(data_root)
        except ValueError:
            # path resolved to outside of data root
            # TODO: some files get saved outside of data_root, unsure how to
            # handle these
            ignored += 1
            continue

        mtime = path.stat().st_mtime
        mtime = datetime.fromtimestamp(mtime).astimezone()

        if old_mtime := old_data.get(str(relpath)):
            if mtime == old_mtime:
                # no change, nothing to do
                no_change += 1
                continue
            elif mtime < old_mtime:
                # ? maybe data loss
                raise RuntimeError('old time more recent than current')
            elif start_time and start_time < old_mtime:
                # file was written by other workflow instance running
                # concurrently, just notify, this would require manual
                # unravelling
                print(f'[ERROR] was output of concurrent workflow instance: {relpath}')
            else:
                # all is good, file got updated, append below
                pass

        if version_before_mtime:
            idx = bisect.bisect(git_commits, mtime, key=lambda x: x[0])
            commit = git_commits[idx - 1][1]
            if commit not in version_str_cache:
                try:
                    version_str_cache[commit] = PipelineVersion.from_commit(commit)  # noqa:E501
                except Exception:
                    print(f'[DEBUG] getting pipeline version for {commit} for '
                          f'{mtime=} {rule=} {path00=}')
                    raise
            version = version_str_cache[commit]

        new_data.append((mtime, version, rule, relpath))

    if new_data:
        with ExitStack() as estack:
            if checkout_file is None or dry_run:
                ofile = sys.stdout
            else:
                if extra_suffix is not None:
                    checkout_file = \
                        checkout_file.with_name(checkout_file.name + extra_suffix)

                ofile = estack.enter_context(open(checkout_file, 'a'))
                print(f'[post] Writing {checkout_file} ...', end='', flush=True)

            for mtime, version, rule, relpath in new_data:
                ofile.write(f'{mtime}\t{version or ""}\t{rule or ""}\t{relpath}\n')
    else:
        print('[post] No "new" output files', end=' ')

    if checkout_file and not dry_run:
        print('[OK] ', end=' ')  # expect stats printed after this

    return {
        'new': len(new_data),
        'missing': missing,
        'no_change': no_change,
        'ignored': ignored,
        'errors': errors,
    }


class NoConda(Exception):
    pass


def get_conda_env_package_versions(env):
    """
    Get installed versions of important packages in given conda environment

    env:
        A snakemake.deployment.conda.Env object or path to a yaml formatted
        conda spec file.  If a spec file was passed, we assume that it
        corresponds to the currently active conda environment.  There is no
        good way to check this, though it seems the information is availale in
        conda-meta/history.

    Returns dict of package names mapping to version. Raises NoConda if
    we're not running inside an active conda environment.  Not being inside an
    env is fine if env is a snakemake Env.
    """
    pkgname_pat = re.compile(r'^([\w.-]+)(.*)')
    packages = []

    if isinstance(env, Path):
        spec_ifile = open(env)
        prefix = None  # don't know environment location
    else:
        # assume snakemake Env
        spec_ifile = StringIO(env.content.decode())
        prefix = env.address  # this fails if conda not installed

    with spec_ifile:
        spec = yaml.safe_load(spec_ifile)

    for j in spec['dependencies']:
        m = pkgname_pat.match(j)
        pkg, version = m.groups()
        packages.append(pkg)

    if not packages:
        raise RuntimeError('parsing env yaml failed, no packaged')

    if prefix:
        prefix_args = ['--prefix', prefix]
    else:
        prefix_args = []
    regex = '^(' + '|'.join(packages) + ')$'

    if shutil.which('conda') is None:
        # avoid raising potentially non-specific error in run()
        raise NoConda('conda is not in PATH')

    if not prefix:
        info_proc = run(['conda', 'info', '--json'], check=True, stdout=PIPE)
        with BytesIO(info_proc.stdout) as buf:
            info = json.load(buf)
        if not info.get('active_prefix'):
            # avoid misleading message to stderr by "conda list"
            raise NoConda('not in an active conda env')

    cmd = ['conda', 'list'] + prefix_args + ['--export', regex]
    p = run(cmd, check=True, stdout=PIPE)
    out = p.stdout.decode()
    versions = {}
    for line in out.splitlines():
        line = line.strip()
        if line.startswith('#'):
            continue
        pkg_name, version, *_ = line.split('=')
        if not pkg_name or not version:
            raise RuntimeError(f'failed parsing export list: {line}')
        versions[pkg_name] = version

    return versions


def get_container_info(container_img):
    """
    Get info bits from a container for the versions file

    container_img: a snakemake (singularity) Image instance
    """
    cmd = ['apptainer', 'inspect', '--json', container_img.path]
    p = run(cmd, stdout=PIPE, check=True)
    data = json.loads(p.stdout)
    return data['data']['attributes']['labels']


def get_slurm_job_info(jobids):
    """
    Get sacct info of slurm jobs

    Returns a dict with keys meta, errors, and jobs.  The value of jobs is a
    list of dicts, on per job, with info for each job.
    """
    cmd = ['sacct', '--jobs', ','.join(str(i) for i in jobids), '--json']
    p = run(cmd, check=True, stdout=PIPE)
    return json.loads(p.stdout)


class EnvPackageInfo:
    """
    Information on a runtime environment

    Installed package versions and which snakemake rules used the env.
    """
    def __init__(self, env_name, rules=None, packages=None):
        if not env_name:
            raise ValueError('env name must be provided')
        self.name = env_name
        if rules:
            self.rules = tuple()
            self.add_rules(rules)
        else:
            if env_name == Path(BASE_SNAKEMAKE_CONDA_ENV).stem:
                self.rules = None
            else:
                raise ValueError('at least one rule must be provided')
        if not packages:
            raise ValueError('some package versions must be provided')
        self.packages = dict(sorted(packages.items()))

    def to_dict(self):
        """ helper for json encoding """
        return dict(rules=self.rules, packages=self.packages)

    def add_rules(self, rules):
        """
        add more rules

        Ensures order and no duplicates
        """
        if rules:
            self.rules = tuple(sorted(list(self.rules) + list(rules)))

    def update(self, other):
        """
        Update from another instance

        Rules are added, the package versions get replaced.
        """
        if self.name != other.name:
            raise ValueError('other name must be the same')
        self.rules = tuple(sorted(set(self.rules + other.rules)))
        self.packages = other.packages


class VersionInfoFile:
    """
    Conda env versioning history

    The history of installed package versions of conda envs used in Snakefile
    rules.
    """
    def __init__(self, data=None):
        if data is None:
            data = {}
        if list(data.keys()) != sorted(data.keys(), key=lambda x: x.sort_key()):
            raise RuntimeError('pipeline versions are not well-ordered')
        self.data = data
        self.changed = False

    @classmethod
    def from_file(cls, versions_file_path):
        with open(versions_file_path) as ifile:
            file_data = json.load(ifile)

        data = {}
        for pl_version, data_part in file_data.items():
            pl_version = PipelineVersion(pl_version)
            data[pl_version] = {}
            for env_name, env_data in data_part.items():
                data[pl_version][env_name] = \
                    EnvPackageInfo(env_name, **env_data)

        return cls(data)

    def get_existing(self, env_name, version):
        """
        look up pkg info for given env name and version

        Returns None if the env is not yet listed.
        """
        rules = None
        packages = None
        for plver, data in self.data.items():
            try:
                if version < plver:
                    # this is newer data than given version
                    break
            except IncomparableVersions:
                continue

            if env_data := data.get(env_name):
                if env_data.rules is None:
                    # usually a base env
                    rules = None
                else:
                    # normal env for rules
                    if rules is None:
                        rules = set()
                    rules.update(env_data.rules)
                packages = env_data.packages

            elif rules is not None:
                # Remove any rules that are now used by other env.  There can
                # be only one (env per rule.)
                rules.difference_update([i.rules for i in data.values()])

        if packages is None:
            # env not listed yet
            return None

        if rules or rules is None:
            return EnvPackageInfo(env_name, rules=rules, packages=packages)
        else:
            # env not used by any rules (yet, anymore)
            return None

    def update(self, pipeline_version, env_pkg_info):
        """
        Incorporate given information on a single conda env.
        """
        if existing_info := self.get_existing(env_pkg_info.name, pipeline_version):
            if env_pkg_info.packages == existing_info.packages:
                if env_pkg_info.rules is None and existing_info.rules is None:
                    # nothing to be done
                    return
                if set(env_pkg_info.rules).issubset(existing_info.rules):
                    # also nothing to be done
                    return

        # something changed!
        if data := self.data.get(pipeline_version, {}):
            # got old data for update
            if env_pkg_info.name in data:
                # keeping those rules even if packages/versions change
                env_pkg_info.add_rules(data[env_pkg_info.name].rules)
        else:
            # is a new pipeline version, will be added below
            pass

        data[env_pkg_info.name] = env_pkg_info
        # re-sort in case env was new to existing pipeline version
        data = dict(sorted(data.items()))
        self.data[pipeline_version] = data
        # also ensure versions are in order
        self.data = dict(sorted(self.data.items(), key=lambda x: x[0].sort_key()))
        self.changed = True

    @staticmethod
    def json_default(obj):
        """ helper for json encoding with dump() """
        if isinstance(obj, EnvPackageInfo):
            return obj.to_dict()
        else:
            raise TypeError('don\'t know how to handle this type')

    def dump(self):
        """ return json text from instance """
        # convert the keys (PipelineVersion instance) to str, dumps() can't do
        # that currently, default is not passed on to process dict keys (maybe
        # in future python version)
        data = {str(k): v for k, v in self.data.items()}
        return json.dumps(data, indent=4, default=self.json_default)

    def save(self, output_file):
        """ save data to file """
        json_text = self.dump()
        with open(output_file, 'w') as ofile:
            ofile.write(json_text)
            ofile.write('\n')


def update_versions_file(workflow, dry_run=False, extra_suffix=None):
    """
    Make new or update an existing version file

    This will only work from within a proper snakemake run.
    """
    versions_file = workflow.config.get('versions_file')
    if versions_file is None and not dry_run:
        # not configured, nothing to be done
        return

    try:
        from snakemake.settings.types import DeploymentMethod
    except ImportError:
        print('[WARNING] Snakemake not installed, versions file not updated')
        return

    meths = workflow.deployment_settings.deployment_method
    if meths.isdisjoint({DeploymentMethod.APPTAINER, DeploymentMethod.CONDA}):
        print('[WARNING] apptainer/conda not used as deployment methods, '
              'versions file not updated')
        return

    # get pipeline version
    pipeline_version = PipelineVersion.current()

    if versions_file is not None:
        versions_file = Path(versions_file)

    if versions_file and versions_file.is_file():
        # get existing data from file
        vinfo = VersionInfoFile.from_file(versions_file)
    else:
        # start from scratch
        vinfo = VersionInfoFile()

    smk_conda_env_def = Path(__file__).parent.parent / BASE_SNAKEMAKE_CONDA_ENV
    rtenvs = {('conda_env', smk_conda_env_def): None}
    # get distinct container or conda-using rules used for finished jobs
    for j in workflow.dag.finished_jobs:
        if j.conda_env:
            key = ('conda_env', j.conda_env)
        elif j.container_img:
            key = ('container', j.container_img)
        else:
            continue
        if key not in rtenvs:
            rtenvs[key] = set()
        rtenvs[key].add(j.rule.name)

    # get currently installed package versions
    for (env_type, rtenv_obj), rules in rtenvs.items():
        if env_type == 'conda_env':
            if isinstance(rtenv_obj, Path):
                conda_env = rtenv_obj  # a pathlib.Path
                env_name = conda_env.stem
            else:
                conda_env = rtenv_obj  # a snakemake Env instance
                # snakemake doesn't given them proper names anywhere
                env_name = Path(conda_env.file.path).stem

            try:
                packages = get_conda_env_package_versions(conda_env)
            except NoConda as e:
                print(f'[WARNING] {e}: not updating versions file for env '
                      f'"{env_name}"')
                continue

        elif env_type == 'container':
            container = rtenv_obj  # a snakemake (singularity) Image instance
            env_name = rtenv_obj.url
            # get the "label" not any installed package versions (FIXME)
            packages = get_container_info(container)

        else:
            raise ValueError('invalid env type')

        if not packages:
            continue

        vinfo.update(
            pipeline_version,
            EnvPackageInfo(env_name, rules=rules, packages=packages)
        )

    if vinfo.changed:
        if extra_suffix is not None:
            versions_file = versions_file.with_name(versions_file.name + extra_suffix)
        print(f'[post] Writing {versions_file} ...', end='', flush=True)
        if dry_run or not versions_file:
            print()
            print(vinfo.dump())
            print('[post] dry run [OK]')
        else:
            vinfo.save(versions_file)
            print('[OK]')
    else:
        print('[post] Versions file does not need update [OK]')


def load_benchmark(path):
    try:
        with open(path) as ifile:
            head = ifile.readline().split()
            row = ifile.readline().split()
            return dict(zip(head, row, strict=True))
    except Exception as e:
        raise RuntimeError(
            f'Failed reading/parsing benchmark file: {path} from '
            f'{e.__class__.__name__}: {e}'
        ) from e


def collect_benchmarks(workflow, dry_run=False, extra_suffix=None):
    """
    Collect benchmarks from jobs into single table with added job data

    This does nothing unless 'collect_benchmark' set in the config.

    Additionally collects a few other bits of information.  For remotely
    executed jobs, "time_min" and "mem_mb" should be declared in resources in
    config/profile files and/or the rules.  Slurm is assumed to be used for
    remote execution.  If the Snakefile does not declare benchmark for the job
    and the job is ran via slurm, then a few of the benchmark bits are
    recovered from slurm accounting information.
    """
    if outpath := workflow.config.get('collect_benchmarks'):
        outpath = Path(outpath)
        if extra_suffix is not None:
            outpath = outpath.with_name(outpath.name + extra_suffix)
    elif dry_run:
        outpath = None
    else:
        return

    # columns we're adding
    base_cols = ['rule', 'wildcards', 'timestamp', 'node', 'slurm_job', 'time_req',
                 'mem_req', 'threads', 'jobsize']
    # columns from benchmarks
    bm_cols = ['s', 'h:m:s', 'max_rss', 'max_vms', 'max_uss', 'max_pss',
               'io_in', 'io_out', 'mean_load', 'cpu_time']

    local_host = os.uname().nodename

    rows = {}
    for j in workflow.dag.finished_jobs:

        # default to empty islurm job id for local jobs or in case of errors
        slurm_jobid = ''

        exctr = workflow.scheduler.get_executor(j)
        if hasattr(exctr, 'external_jobid'):
            # assuming a SLURM job
            # The executor instance is likely the same for all jobs.  Its
            # external_jobid attribute is a dict that seemingly maps all the
            # output files of all the jobs to slurm job IDs.
            for output in j.output:
                try:
                    slurm_jobid = exctr.external_jobid[output]
                except KeyError:
                    print(f'[ERROR] {output} not listed in external_jobid map')
                else:
                    try:
                        # these come in as str for some reason
                        slurm_jobid = int(slurm_jobid)
                    except (TypeError, ValueError):
                        print('[ERROR] expected integer for slurm jobid')
                    break  # just need this from the first output (or any)

            else:
                print(f'[ERROR] failed getting slurm jobid for job {j}')
                # TODO can this happen?  needs testing
                slurm_jobid = ''

        if j.benchmark is None:
            if slurm_jobid:
                # get blank benchmark data, to be back-filled later
                bm_mtime = ''
                bm_data = {k: '' for k in bm_cols}
            else:
                # benchmarking is not for this job
                continue
        else:
            bm_file = Path(j.benchmark)
            bm_mtime = datetime.fromtimestamp(bm_file.stat().st_mtime).astimezone()
            # rm microsecs since the fake/benchmark-less below won't have them
            bm_mtime = bm_mtime.replace(microsecond=0).isoformat()
            bm_data = load_benchmark(bm_file)

        try:
            time_requested = j.resources.time_min
        except AttributeError:
            time_requested = ''

        try:
            mem_requested = j.resources.mem_mb
        except AttributeError:
            mem_requested = ''

        try:
            jobsize = j.input.size_mb  # in megabyte
        except Exception as e:
            # Expecting FileOrDirectoryNotFoundError from snakemake storage for
            # temporary files.  Unsure is this can be fixed.
            print(f'[NOTICE] can\'t get input files sizes: {e=} {j=}')
            jobsize = ''

        rows[j] = {
            'rule': j.name,
            'wildcards': ','.join(j.wildcards),
            'timestamp': bm_mtime,
            'node': local_host,  # may be overwritten below
            'slurm_job': slurm_jobid,
            'time_req': time_requested,  # in minutes
            'mem_req': mem_requested,  # in megabyte
            'threads': j.threads,
            'jobsize': round(jobsize) if jobsize else '',
            **bm_data,
        }

    # map of job instances to slurm job IDs
    slurm_jobs = {
        row['slurm_job']: job
        for job, row in rows.items()
        if row['slurm_job']
    }

    if slurm_jobs:
        # Collect slurm data.  There's some overhead querying slurm via sacct,
        # so there'll be a single query for all slurm jobs.
        try:
            all_slurm_info = get_slurm_job_info(slurm_jobs.keys())
        except Exception as e:
            print(f'[ERROR] Failed getting info on slurm jobs" '
                  f'{e.__class__.__name__}: {e}')
        else:
            for job_info in all_slurm_info['jobs']:
                slurm_job = job_info['job_id']
                job_data = {
                    'node': job_info['nodes'],
                }
                if slurm_jobs[slurm_job].benchmark is None:
                    # Getting available missing bits: total time, cpu time, max_rss
                    # These will include snakemake runtime and what not, expect
                    # numbers to differ a bit from snakemake benchmarks.
                    if len(job_info['steps']) != 1:
                        # cross bridge when we get there
                        print('[ERROR] expecting single step')
                    step_info = job_info['steps'][0]
                    elapsed = step_info['time']['elapsed']  # get whole seconds
                    end = step_info['time']['end']  # unix timestamp
                    job_data['timestamp'] = \
                        datetime.fromtimestamp(end).astimezone().isoformat()
                    job_data['s'] = f'{elapsed:.2f}'  # 1/100s precision like benchmarks
                    # total cpu time comes as a tuple of whole ints (secs and microsecs)
                    tcpu = step_info['time']['total']['seconds']
                    tcpu += step_info['time']['total']['microseconds'] * 0.000001
                    job_data['cpu_time'] = f'{tcpu:.2f}'  # 1/100s precision again
                    for item in job_info['steps'][0]['tres']['requested']['total']:
                        match item['type']:
                            case 'mem':
                                max_rss = item['count']  # these are bytes
                                # convert to megabyte, rounded to 1/100 as in benchmarks
                                job_data['max_rss'] = f'{max_rss / 1024 / 1024:.2f}'
                            case 'vmem':
                                max_vms = item['count']  # these are bytes
                                # convert to megabyte, rounded to 1/100 as in benchmarks
                                job_data['max_vms'] = f'{max_vms / 1024 / 1024:.2f}'
                rows[slurm_jobs[slurm_job]].update(job_data)

    if not rows and not dry_run:
        print('[post] No benchmarks performed [OK]')
        return

    with ExitStack() as estack:
        if dry_run:
            ofile = None
        else:
            # New benchmark results are appended to existing file!
            ofile = estack.enter_context(open(outpath, 'a'))
            print(f'[post] Writing benchmarks to {outpath} ...', end='', flush=True)

        columns = base_cols + bm_cols
        if dry_run or ofile.tell() == 0:
            # write header if it's a new file
            print(*columns, sep='\t', file=ofile)

        for row in rows.values():
            row = [str(row[k]) for k in columns]
            print(*row, sep='\t', file=ofile)

        print(f'({len(rows)} rows) [OK]')


def post_production(log, workflow=None, *, data_root=None, checkout_file=None,
                    dry_run=False):
    """
    Post-snakemake run processing

      * Update the output-file-checkout file
      * Update the package version tracking file

    Intended to be called via onsuccess and onerror.  Beware, makes use of
    snakemake internals.

    log:
        str or PathLike to snakemake log file.
    workflow:
        Workflow instance passed from Snakefile.  If this is None then log
        replay is performed and some functionality will be disabled.
    data_root:
        The data directory.  If None, this will be derived from path to log
        file.
    checkout_file:
        str or PathLike to two-column tab-separated text file listing output
        files and their modification times.  This can be None if no such file
        is configured.  This will take precedence if a workflow is also passed
        and has the checkout_file config setting set.
    dry_run [bool]:
        Set to True for testing if no suitable checkout file is available.
        This will print output files to stdout.

    To skip this function if post-production is otherwise configured add

        --config post-production=False

    to your snakemake command line.
    """
    if not workflow.config.get('post-production'):
        return

    if workflow:
        post_prod_files = list(filter(None, [
            workflow.config.get(i)
            for i in (
                'checkout_file',
                'versions_file',
                'collect_benchmarks',
            )
        ]))
        if not post_prod_files:
            # didn't get configured to run this
            return

        outputs = [
            (outfile, job.name)
            for job in workflow.dag.finished_jobs
            for outfile in job.output
            if not outfile.is_temp  # snakemake deletes those
        ]
        if not outputs:
            print('[post] No output files, nothing to be done.')
            return

    try:
        # Assuming multiple workflow instances sharing meta data.  Usually
        # persistence.path = '.snakemake' but its 'locks' subdirectory gets
        # deleted when the first instance finishes.  No automatic cleanup for
        # our lock files!
        lockdir = Path(workflow.persistence.path) / 'locks2'
    except (AttributeError, TypeError):
        # workflow is None
        lockdir = Path.cwd()
    else:
        lockdir.mkdir(parents=True, exist_ok=True)

    lockfile = lockdir / f'{__name__}.lock'

    with try_getting_lock(lockfile, timeout=120) as got_lock:
        if got_lock:
            extra_suffix = None
        else:
            print(f'[post] [WARNING] Failed to acquire the lock: {lockfile}')
            extra_suffix = f'.{os.uname().nodename}.{os.getpid()}.LOCKFAIL'

        if workflow:
            try:
                make_backup(post_prod_files)
            except OSError as e:
                print(
                    f'[ERROR] failed making backups for post-production files: '
                    f'{e.__class__.__name__}: {e}'
                )

        if workflow and checkout_file is None:
            if checkout_file := workflow.config.get('checkout_file'):
                checkout_file = Path(checkout_file)

        if checkout_file or dry_run:
            log = Path(log)
            if data_root is None:
                # assuming normal OMICS pipeline conventions
                data_root = log.parent.parent.parent / 'data'
            else:
                data_root = Path(data_root)

            if not data_root.is_dir():
                raise FileNotFoundError(f'no such directory: {data_root}')

            if workflow:
                pl_version = PipelineVersion.current()
            else:
                # replay from log file
                outputs, pl_version = get_info_from_log(log)
                if not outputs:
                    print('[post] no output files per log')

            if outputs and checkout_file or dry_run:
                try:
                    # workflow startime is encoded in log file name (see
                    # snakemake.logging.setup_logfile())
                    start_time = datetime.fromisoformat(
                        log.name.removesuffix('.snakemake.log')
                    ).astimezone()
                except ValueError as e:
                    start_time = None
                    print(f'[WARNING] failed getting the workflow start time: {e}')

                stats = update_omics_checkout(
                    outputs,
                    data_root,
                    version_before_mtime=pl_version is None,
                    checkout_file=checkout_file,
                    start_time=start_time,
                    extra_suffix=extra_suffix,
                    dry_run=dry_run,
                )
                if any(stats.values()):
                    print(f'(stats: same={stats["no_change"]} new={stats["new"]}'
                          f' ignored={stats["ignored"]} missing={stats["missing"]}',
                          end='', flush=True)
                    if stats['errors']:
                        print(f' *** errors={stats["errors"]} ***)')
                    else:
                        print(')')
                else:
                    print(' (no output files)')

        if workflow and workflow.config.get('versions_file'):
            update_versions_file(workflow, dry_run=dry_run, extra_suffix=extra_suffix)

        if workflow:
            collect_benchmarks(workflow, dry_run=dry_run, extra_suffix=extra_suffix)
            with open(log, 'a') as logfile:
                print('[OK] post-production done', file=logfile)


def replay(log_dir, data_root=None, checkout_file=None, dry_run=False,
           skip_on_error=False):
    """
    Process all logs in given directory.  Compile a checkout file.

    log_dir:
        Directory containing snakemake log files, like .snakemake/log
    data_root:
        Corresponding output data directory for the workflow.
    checkout_file:
        The checkout file to be written (will be updated if it exists)
    skip_on_error [bool]:
        Skip a log file if certain errors are encountered.
    """
    log_dir = Path(log_dir)
    if not log_dir.is_dir():
        # as glob() doesn't mind non-existing dirs
        raise FileNotFoundError(f'no such directory: {log_dir}')

    if data_root is None:
        data_root = log_dir.parent.parent / 'data'

    for i in sorted(Path(log_dir).glob('*.snakemake.log')):
        print(f'Processing {i.name} ... ', end='', flush=True)
        try:
            post_production(
                i,
                workflow=None,
                data_root=data_root,
                checkout_file=checkout_file,
                dry_run=dry_run,
            )
        except JobIdReused as e:
            if skip_on_error:
                print(f'{e.__class__.__name__}: {e} [SKIP]')
            else:
                raise


def make_backup(files):
    """
    Make a backup of the post-production output files

    Numbered backups will be kept in a dedicated directory next to the original
    files.  This raises OSError of some sort if file access fails.
    """
    BACKUP_DIR_NAME = 'post-prod-backups'
    backup_pat = re.compile(r'^(?P<stem>.+)[.](?P<num>[0-9]+)(?P<suffix>.*)$')
    file_data = {}

    # Search for existing numbered backups.  Sort/group to allow the original
    # files to be in different directories, just to cover all bases,
    files0 = [Path(i) for i in files if i]
    files1 = groupby(sorted(files0, key=lambda x: x.parent), lambda x: x.parent)
    for srcdir, grp in files1:
        # only do a backup if the original file exist
        if files := [i for i in grp if i.is_file()]:
            for i in files:
                # backups start with 0, so here -1 indicates no backup yet but
                # can be used to compare with < below and incrementing gives 0
                # for the first backup.
                file_data[(srcdir, i.stem, i.suffix)] = -1
        else:
            # no original file exists yet
            continue

        # create backup directory if needed
        dstdir = srcdir / BACKUP_DIR_NAME
        if not dstdir.is_dir():
            dstdir.mkdir()

        for i in dstdir.iterdir():
            if m := backup_pat.match(i.name):
                stem, num, suffix = m.groups()
                if (srcdir, stem, suffix) not in file_data:
                    # some unknown file
                    continue
                if (num := int(num)) > file_data[(srcdir, stem, suffix)]:
                    file_data[(srcdir, stem, suffix)] = num

    for (srcdir, stem, suffix), num in file_data.items():
        dstdir = srcdir / BACKUP_DIR_NAME
        orig = srcdir / f'{stem}{suffix}'
        if 0 <= num:
            # previous backup exists
            last = dstdir / f'{stem}.{num}{suffix}'
            with orig.open('rb') as ifile:
                orig_hash = file_digest(ifile, 'sha256').digest()
            with last.open('rb') as ifile:
                last_hash = file_digest(ifile, 'sha256').digest()
            if orig_hash == last_hash:
                # already got a good backup, update mtime
                last.touch()
                continue

        backup = dstdir / f'{stem}.{num + 1}{suffix}'
        shutil.copy2(orig, backup)


def test_conda_envs(path):
    from snakemake.api import (
        OutputSettings,
        ResourceSettings,
        SnakemakeApi,
    )
    from snakemake.deployment.conda import Env

    with SnakemakeApi(
        OutputSettings(
            verbose=True,
            show_failed_logs=True,
        ),
    ) as snakemake_api:
        workflow_api = snakemake_api.workflow(
            resource_settings=ResourceSettings(),
            snakefile=path,
        )
        envs = {}
        for i in workflow_api._workflow.rules:
            if i.conda_env and i.conda_env not in envs:
                envs[i.conda_env] = \
                    Env(i.workflow, i.conda_env, envs_dir='.snakemake/conda')

        for path, env in sorted(envs.items()):
            name = Path(path).stem
            if not Path(path).is_file():
                print(f'{name}: no such spec file: {path}')
            elif not Path(env.address).is_dir():
                print(f'{name}: not such directory: {env.address}')
            else:
                vers = get_conda_env_package_versions(env)
                print(f'{name}: {vers}')


def cli():
    """ command-line interface for replay function and dev/testing """
    argp = argparse.ArgumentParser(
        description='Run the post-production replay function'
    )
    subps = argp.add_subparsers(dest='cmd', required=True)

    subp1 = subps.add_parser(
        'replay',
        help='Replay post production for multiple snakemake log files',
    )
    subp1.add_argument(
        'log_directory',
        nargs='?',
        default='./.snakemake/log',
        help='Snakemake log directory, defaults to "./snakemake/log"',
    )
    subp1.add_argument(
        '--data-root', default='./data',
        help='The data directory',
    )
    subp1.add_argument(
        '--checkout-file',
        help='Write file listing to this file. By default everything is '
             'written to stdout',
    )
    subp1.add_argument(
        '--dry-run', '-n', action='store_true',
        help='Do not change any files'
    )

    subp2 = subps.add_parser(
        'single',
        help='Test post-production on a single log file',
    )
    subp2.add_argument(
        'log',
        help='A snakemake log file',
    )
    subp2.add_argument(
        '--data-root', default='./data',
        help='The data directory',
    )
    subp2.add_argument(
        '--checkout-file',
        help='Write file listing to this file. By default everything is '
             'written to stdout',
    )
    subp2.add_argument(
        '--dry-run', '-n', action='store_true',
        help='Do not change any files'
    )

    subp3 = subps.add_parser(
        'conda',
        help='Test getting installed package versions from conda environments',
    )
    subp3.add_argument(
        'snakefile', default='./Snakefile',
        nargs='?',
        help='A Snakefile, defaults to "./Snakefile"',
    )

    args = argp.parse_args()
    match args.cmd:
        case 'replay':
            path = Path(args.log_directory)
            if not path.is_dir():
                argp.error(f'no such directory: {path}')
            replay(
                path,
                args.data_root,
                checkout_file=args.checkout_file,
                dry_run=args.dry_run,
                skip_on_error=True,
            )
        case 'single':
            log = Path(args.log)
            if not log.is_file():
                argp.error(f'no such file: {log}')
            post_production(
                log,
                workflow=None,
                data_root=Path(args.data_root),
                checkout_file=args.checkout_file,
                dry_run=args.dry_run,
            )
        case 'conda':
            snakefile = Path(args.snakefile)
            if not snakefile.is_file():
                argp.error(f'no such file: {snakefile}')
            test_conda_envs(snakefile)
        case _:
            argp.error('invalid subcommand')


if __name__ == '__main__':
    cli()
