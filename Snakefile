from collections import Counter
from contextlib import ExitStack
import csv
import json
import os
import re
import subprocess
import snakemake.io
from glob import glob
import pandas as pd
from tempfile import NamedTemporaryFile
import time

import pypelib.amplicon.dispatch
import pypelib.amplicon.fix_taxonomy
import pypelib.amplicon.guess_target
import pypelib.amplicon.hmm_check_asvs
import pypelib.amplicon.hmm_summarize
import pypelib.amplicon.remove_primers
import pypelib.amplicon.split18S
import pypelib.amplicon.tabulate_targets
from pypelib.config import finish_config_setup
from pypelib.post import post_production
import pypelib.raw_reads
from pypelib.raw_reads import parse_runinfo
import pypelib.sra
from pypelib.utils import (load_stats, logme, PipelineVersion, save_error_file,
    shell_prep,
)

DEFAULT_USER_CONFIG_FILE = Path('config.yaml')


base_dir = Path(workflow.basedir)
""" The OMICS pipelines base directory """


if DEFAULT_USER_CONFIG_FILE.is_file():
    if workflow.configfiles:
        print(f'Not loading user config ({DEFAULT_USER_CONFIG_FILE}) file '
              f'because config file was given via --configfile')
    else:
        configfile: DEFAULT_USER_CONFIG_FILE
finish_config_setup(config, base_dir)


pathvars:
    # also available as workflow.pathvars.items['code']
    code = str(base_dir / 'code')


report: "code/report/workflow.rst"

shell.prefix(shell_prep(base_dir / 'code' / 'prefix.bash'))

#humann_ref_dir = "/home/kiledal/scratch_gdick1/GVHD/data/reference/humann" # for running on Great Lakes
humann_ref_dir = "/geomicro/data2/kiledal/projects/GVHD/data/reference/humann"

# Set which rules can be run on cluster head node
localrules: make_rulegraph, link_reads_w_sample_names

onstart: PipelineVersion.write_to_log(log[0])

# Post-production: no-op unless checkout_file and/or versions_file are configured
onerror: post_production(log[0], workflow)
onsuccess: post_production(log[0], workflow)


wildcard_constraints:
    # our wildcards should never have slashes
    assembly = '[^/]+',
    bin = '[^/]+',
    dataset = '[^/]+',
    direc = '[^/]+',
    genome = '[^/]+',
    marker = '[^/]+',
    project = '[^/]+',
    reads = '[^/]+',
    ref_seqs = '[^/]+',
    sample = '[^/]+',
    sample_type = '[^/]+',
    target_spec = '[^/]+',
    version = '[^/]+',


resource_scopes:
    ncbi_api="global",


rule make_rulegraph:
    output:
        "rulegraph.pdf",
        "rulegraph.png"
    shell:
        """
        snakemake metaG_annotation --rulegraph --dry-run | dot -Tpdf > rulegraph.pdf
        snakemake metaG_annotation --rulegraph --dry-run | dot -Tpng > rulegraph.png
        """

rule make_rulegraph_bins:
    output:
        pdf = "rulegraph_bins.pdf",
        png = "rulegraph_bins.png"
    shell:
        """
        snakemake run_drep_sep metaG_annotation run_humann_fastp run_sourmash annotate_bins data/sample_data/bracken_counts.tsv --rulegraph --dry-run | dot -Tpdf > {output.pdf}
        snakemake run_drep_sep metaG_annotation run_humann_fastp run_sourmash annotate_bins data/sample_data/bracken_counts.tsv --rulegraph --dry-run | dot -Tpng > {output.png}
        """


def parse_accession(file):
    """ parse_input function for rule get_reads """
    file.seek(0)  # we're called multiple times
    if value := file.readline().strip():
        return value
    else:
        raise RuntimeError(f'bad accession file? {value=}')


rule get_sra_metadata:
    input: accession = "data/omics/{sample_type}/{sample}/reads/accession"
    output: "data/omics/{sample_type}/{sample}/reads/sra_metadata.xml"
    params:
        accn = parse_input(input.accession, parse_accession),
    log: "logs/get_sra_metadata/{sample_type}.{sample}.err"
    resources: mem_mb=100, time_min=5, ncbi_api=1
    run:
        with save_error_file(log[0]):
            pypelib.sra.set_api_key(config.get('ncbi_api_key'))
            with pypelib.sra.get_entry_raw(params.accn, multi=True, slow=True) as data:
                with open(output[0], 'wb') as ofile:
                    ofile.write(data.read())


rule get_reads_prep:
    input:
        sra_metadata = lambda wc: rules.get_sra_metadata.output if exists(rules.get_sra_metadata.input.accession.format(**wc)) else []
    output:
        runinfo0 = "data/omics/{sample_type}/{sample}/reads/runinfo0.json",
        runinfo = "data/omics/{sample_type}/{sample}/reads/runinfo.json"
    conda: "config/conda_yaml/kingfisher.yaml"
    log: "logs/get_reads/{sample_type}-{sample}-prep.log"
    resources: mem_mb=2000, time_min=5, ncbi_api=lambda wc, input: 1 if input.sra_metadata else 0
    run:
        with logme(log):
            if input.sra_metadata:
                # SRA dataset
                ncbi_api_key = config.get('ncbi_api_key', '')
                pypelib.sra.set_api_key(ncbi_api_key)
                data = pypelib.sra.get_entry(file=str(input.sra_metadata), multi=True, slow=True)
                with open(rules.get_sra_metadata.input.accession.format(**wildcards)) as ifile:
                    accn = parse_accession(ifile)
                with save_error_file(log[0]):
                    expack = pypelib.sra.get_experiment(accn, data, sample_type=wildcards.sample_type)

                info = pypelib.sra.compile_srr_info(expack)
                with open(output.runinfo0, 'w') as ofile:
                    json.dump(info, ofile, indent=4)
                    ofile.write('\n')
                srr_accn = expack['RUN_SET']['RUN']['accession']
                accn_str = accn + ' => ' + srr_accn

                print(f'Accession for {wildcards.sample}: {accn_str}')
                kingfisher_slowdown = 'yes' if config.get('kingfisher_slowdown') else ''
                shell("""
                    logto {log}
                    [[ -n "{ncbi_api_key:q}" ]] && export NCBI_API_KEY={ncbi_api_key:q}
                    [[ -n "{kingfisher_slowdown}" ]] && sleep $((RANDOM % 5))
                    kingfisher annotate -r {srr_accn:q} -a -f json -o {output.runinfo}
                """)
                with open(output.runinfo) as ifile:
                    runinfo = parse_runinfo(ifile)
                if runinfo['number_of_runs_for_sample'] > 1:
                    raise RuntimeError(
                        f'Multiple runs per sample! {wildcards=} {accn=}\n'
                        f'{runinfo=}'
                    )
            else:
                # non-SRA dataset

                # Compile runinfo from existing raw reads files.  We will
                # meaningfully populate "layout" and "spots".  There will be
                # placeholders (None) for keys "srr_accession" and "run" because
                # some rules' params will asked for them.  NOTE: Care must be taken
                # that these None values are not used unwittingly in those rules.
                fwd_reads = rules.get_reads_paired.output.fwd_reads.format(**wildcards)
                rev_reads = rules.get_reads_paired.output.rev_reads.format(**wildcards)
                sgl_reads = rules.get_reads_single.output.single_reads.format(**wildcards)
                if exists(fwd_reads) and exists(rev_reads):
                    layout = 'PAIRED'
                    check_file = fwd_reads
                elif exists(sgl_reads):
                    layout = 'SINGLE'
                    check_file = sgl_reads
                else:
                    reads_dir = Path(fwd_reads).parent
                    raise RuntimeError(
                        f'Non-SRA data / manual mode: raw reads file(s) not found '
                        f'in {reads_dir}'
                    )

                with NamedTemporaryFile('rt') as statsfile:
                    pypelib.raw_reads.make_stats(check_file, statsfile.name)
                    stats = load_stats(statsfile)

                info = dict(
                    spots=stats[Path(check_file).name]['num_seqs'],
                    run=None,
                )

                with open(output.runinfo0, 'w') as ofile:
                    info['layout'] = layout
                    json.dump(info, ofile, indent=4)
                    ofile.write('\n')
                with open(output.runinfo, 'w') as ofile:
                    info['library_layout'] = info.pop('layout')
                    # dump list with one dict, simulating kingfisher annotate
                    json.dump([info], ofile, indent=4)
                    ofile.write('\n')

rule summarize_sra_errors:
    output: 'sra_error_summary.txt'
    run:
        unique_pref = re.compile(r'^SR[^:]+: ')  # rm accn to allow grouping
        stats = Counter()
        for err in Path('data/omics/').glob('*/samp_*/reads/sra_error.json'):
            # 1. check if error file is stale
            runinfos = [
                err.parent / Path(info_file).name
                for info_file in rules.get_reads_prep.output
            ]
            if all(i.is_file() for i in runinfos):
                err_mtime = err.stat().st_mtime
                if all(i.stat().st_mtime > err_mtime for i in runinfos):
                    print(f'[Outdated] {err}')

            with open(err) as ifile:
                data = json.load(ifile)
            name = data['Exception']
            try:
                mesg = data['args'][0]
            except IndexError:
                megs = ''  # no args
            mesg = unique_pref.sub('', mesg)
            stats[(name, mesg)] += 1
        rows = [
            f'{count:>5} {name:<25} {msg.strip()}'
            for (name, msg), count in stats.most_common()
        ]
        print(*rows[:20], sep='\n')
        with open(output[0], 'w') as ofile:
            for row in rows:
                ofile.write(f'{row}\n')

rule about_multipack_sra_errors:
    output: 'sra_multipack_errors.json'
    run:
        out = {}
        for errfile in Path('data/omics/').glob('*/samp_*/reads/sra_error.json'):
            with open(errfile) as ifile:
                sample = errfile.parent.parent.name
                errinfo = json.load(ifile)
                for i in errinfo['args']:
                    if 'multiple matching experiment packages' in i:
                        break
                else:
                    # is something else
                    continue
                epacks = errinfo['args'][-1]['EXPERIMENT_PACKAGE_list']
                studies = [i['STUDY']['accession'] for i in epacks]
                if len(set(studies)) != 1:
                    out[sample] = f'[EE] multiple studies: {studies}'
                    continue
                samples = [i['SAMPLE']['accession'] for i in epacks]
                if len(set(samples)) != 1:
                    out[sample] = f'[EE] multiple samples: {samples}'
                    continue
                data = []
                for i in epacks:
                    data.append({
                        'experiment': [
                            i['EXPERIMENT']['accession'],
                            i['EXPERIMENT']['TITLE'],
                        ],
                        'design_description': i['EXPERIMENT']['DESIGN']['DESIGN_DESCRIPTION'],
                        'library': [
                            i['EXPERIMENT']['DESIGN']['LIBRARY_DESCRIPTOR']['LIBRARY_STRATEGY'],
                            i['EXPERIMENT']['DESIGN']['LIBRARY_DESCRIPTOR']['LIBRARY_SOURCE'],
                            i['EXPERIMENT']['DESIGN']['LIBRARY_DESCRIPTOR']['LIBRARY_SELECTION'],
                            i['EXPERIMENT']['DESIGN']['LIBRARY_DESCRIPTOR']['LIBRARY_LAYOUT'],
                        ],
                        'run': i['RUN_SET']['RUN']['accession'],
                    })
            out[sample] = data
        with open(output[0], 'w') as ofile:
            json.dump(out, ofile, indent=4)


rule get_reads:
    input:
        runinfo = ancient(rules.get_reads_prep.output.runinfo)
    output:
        download_dir = temp(directory("data/omics/{sample_type}/{sample}/reads/tmp_downloads"))
    params:
        read_dir = subpath(input.runinfo, parent=True),
        srr_accn = parse_input(input.runinfo, parse_runinfo, key='run'),
    conda: "config/conda_yaml/kingfisher.yaml"
    log: "logs/get_reads/{sample_type}-{sample}-download.log"
    threads: 2
    resources: mem_mb=2000, time_min=300, ncbi_api=1
    run:
        ncbi_api_key = config.get('ncbi_api_key', '')
        kingfisher_slowdown = 'yes' if config.get('kingfisher_slowdown') else ''
        shell("""
            logto {log}
            # NOTE: :q avoids code injection but still need the "" to avoid
            # shell syntax error e.g. [[ -n  ]] if variable is empty str
            [[ -n "{ncbi_api_key:q}" ]] && export NCBI_API_KEY={ncbi_api_key:q}

            [[ -n "{kingfisher_slowdown}" ]] && sleep $((RANDOM % 5))

            # Adding methods in same order as in kingfisher documentation:
            command -v prefetch && have_sra_toolkit=true || have_sra_toolkit=false
            meths=()
            command -v ascp && meths=(ena-ascp) || true
            $have_sra_toolkit && meths=("${{meths[@]}}" ena-ftp prefetch) || true
            command -v aria2c && $have_sra_toolkit && meths=("${{meths[@]}}" aws-http) || true
            $have_sra_toolkit && meths=("${{meths[@]}}" aws-cp) || true
            echo "Available methods: ${{meths[*]}}"

            echo "Using accession {params.srr_accn:q}"
            kingfisher get \
                --download-threads {threads} \
                --extraction-threads {threads} \
                --hide-download-progress \
                -r {params.srr_accn:q} \
                -m ${{meths[@]}}  \
                --output-format-possibilities fastq.gz \
                --output-directory {output.download_dir} \
                --check-md5sums
        """)

checkpoint get_runinfo:
    input: rules.get_reads_prep.output.runinfo
    output: "data/omics/{sample_type}/{sample}/reads/runinfo1.json"
    resources: mem_mb=100, time_min=1
    shell: "ln -- {input} {output}"

def get_raw_reads_files(wc, format=False):
    """
    Input function to get the raw reads files

    Wildcards need to contain sample_type and sample
    """
    runinfo = checkpoints.get_runinfo.get(**wc).output[0]
    match parse_runinfo(runinfo, 'library_layout'):
        case 'PAIRED':
            ret = rules.get_reads_paired.output
        case 'SINGLE':
            ret = rules.get_reads_single.output
        case other:
            raise ValueError(f'unsupported library layout: {other}')
    if format:
        return [i.format(**wc) for i in ret]
    else:
        return ret


def is_single_end(sample_type, sample):
    """
    True if a sample's raw reads are single-end: raw_single_reads exists (and
    paired raw reads don't), or runinfo.json says SINGLE.

    Only looks at files, without triggering the get_runinfo checkpoint, so
    paired samples' DAGs are unchanged. A single-end sample with neither file
    is treated as paired, so download it (raw_single_reads.fastq.gz) first.
    """
    reads_dir = Path(f"data/omics/{sample_type}/{sample}/reads")
    if (reads_dir / "raw_single_reads.fastq.gz").exists() \
            and not (reads_dir / "raw_fwd_reads.fastq.gz").exists():
        return True
    runinfo = reads_dir / "runinfo.json"
    if runinfo.exists():
        return parse_runinfo(runinfo, "library_layout") == "SINGLE"
    return False


def single_end_gate(wc):
    """
    Input function for single-end rules whose output has the same name as their
    paired twin's (assembly, sylph profiles, etc.). Each pair has a ruleorder
    putting the single-end rule first. For single-end samples this returns
    nothing extra, so the single-end rule is used. For all other samples it
    returns a file no rule makes, so Snakemake drops the single-end rule and
    falls back to the paired one.
    """
    sample_type = wc.get("sample_type", "metatranscriptomes")
    if is_single_end(sample_type, wc.sample):
        return []
    return f"data/omics/{sample_type}/{wc.sample}/reads/.not_single_end"

rule raw_reads_stats:
    """
    A stand-in rule, is mostly here to define the name of the stats file.

    The normal way to produce this file via the rules get_reads_paired or
    get_reads_single rules.
    """
    input: get_raw_reads_files
    output:
        stats = update("data/omics/{sample_type}/{sample}/reads/stats.tsv")
    conda: "config/conda_yaml/seqkit.yaml"
    resources: mem_mb=100, time_min=1
    run: pypelib.raw_reads.make_stats(input, output.stats, keep_existing=True)


def get_download_dir(wc):
    """
    Input function that may return empty or the temp downloads directory, which
    is the output for get_reads, depending on whether raw reads need to be
    downloaded.  If the raw reads exist they will get checked against the stats
    file.  If no stats file exists it will be created from the existing raw reads
    files (and the test should obviously succeed then.)  A failed test will result
    in a new download.
    """
    raw_reads = partial(get_raw_reads_files, format=True)(wc)
    if all(exists(i) for i in raw_reads):
        # all raw reads exist
        stats_file = rules.raw_reads_stats.output.stats.format(**wc)
        try:
            pypelib.raw_reads.make_stats(raw_reads, stats_file, keep_existing=True)
        except RuntimeError as e:
            print(f'[WARNING] make_stats failed: {e}')
        else:
            runinfo = checkpoints.get_runinfo.get(**wc).output[0]
            num_spots = parse_runinfo(runinfo, key='spots')
            try:
                pypelib.raw_reads.check(stats=stats_file, num_spots=num_spots)
            except Exception as e:
                print(f'[WARNING] Raw reads check failed: {e.__class__.__name__}: {e}')
            else:
                # do not download again
                return []
    # download (again)
    return rules.get_reads.output.download_dir.format(**wc)

rule get_reads_paired:
    input:
        runinfo = rules.get_reads_prep.output.runinfo,
        download_dir = get_download_dir,
    output:
        fwd_reads = update("data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz"),
        rev_reads = update("data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz"),
    params:
        reads_dir = subpath(input.runinfo, parent=True),
        srr_accession = parse_input(input.runinfo, parse_runinfo, key='run'),
        num_spots = parse_input(input.runinfo, parse_runinfo, key='spots'),
        stats_file = rules.raw_reads_stats.output.stats,
    conda: "config/conda_yaml/seqkit.yaml"
    log: "logs/get_reads/{sample_type}-{sample}-paired.log"
    resources: mem_mb=1000, time_min=5
    run: pypelib.raw_reads.post_download_paired(input, output, params, log=log)


rule get_reads_single:
    input:
        runinfo = rules.get_reads_prep.output.runinfo,
        download_dir = get_download_dir,
    output:
        single_reads = update("data/omics/{sample_type}/{sample}/reads/raw_single_reads.fastq.gz"),
    params:
        reads_dir = subpath(input.runinfo, parent=True),
        srr_accession = parse_input(input.runinfo, parse_runinfo, key='run'),
        num_spots = parse_input(input.runinfo, parse_runinfo, key='spots'),
        stats_file = rules.raw_reads_stats.output.stats,
    conda: "config/conda_yaml/seqkit.yaml"
    log: "logs/get_reads/{sample_type}-{sample}-single.log"
    resources: mem_mb=1000, time_min=5
    run: pypelib.raw_reads.post_download_single(input, output, params, log=log)


rule clumpify:
    input: 
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz"
    output: 
        done = touch("data/omics/{sample_type}/{sample}/reads/done.touch")
    params:
        clumped_fwd_reads = "data/omics/{sample_type}/{sample}/reads/clumped_raw_fwd_reads.fastq.gz",
        clumped_rev_reads = "data/omics/{sample_type}/{sample}/reads/clumped_raw_rev_reads.fastq.gz",
    conda: "config/conda_yaml/main.yaml"
    benchmark:
        "benchmarks/clumpify/{sample_type}-{sample}.txt"
    log: "logs/clumpify/{sample_type}-{sample}_initial.log"
    threads: 16
    resources: time_min=2880, mem_mb = lambda wildcards, attempt: attempt * 175000  # standard
    # resources: partition = "largemem", time_min=2880, mem_mb = 500000  # coassembly or large samples
    shell:
        """
        set -o pipefail # should be set by snakemake already

        #BBtools use more memory than given, reduce amount given by 20% to stay within job specs.
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)

        clumpify.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.fwd_reads} \
            in2={input.rev_reads} \
            out1={params.clumped_fwd_reads} \
            out2={params.clumped_rev_reads} \
            groups=auto \
            zl=9 pigz \
            t={threads} \
            2>&1 | tee {log}

        rm {input.fwd_reads} {input.rev_reads}
        mv {params.clumped_fwd_reads} {input.fwd_reads}
        mv {params.clumped_rev_reads} {input.rev_reads}
        """

# Single-end rules (`*_single`) mirror their paired twins for samples whose
# raw reads are single-end (raw_single_reads.fastq.gz, e.g. older public SRA
# metaT). Settings match the twin apart from the read arguments, and read files
# use `single` where the twin uses `fwd`/`rev`. Where the output name is shared
# with the twin, single_end_gate + ruleorder pick the right rule per sample.
rule clumpify_single:
    input:
        reads = "data/omics/{sample_type}/{sample}/reads/raw_single_reads.fastq.gz"
    output:
        done = touch("data/omics/{sample_type}/{sample}/reads/done_single.touch")
    params:
        clumped_reads = "data/omics/{sample_type}/{sample}/reads/clumped_raw_single_reads.fastq.gz",
    conda: "config/conda_yaml/main.yaml"
    benchmark:
        "benchmarks/clumpify_single/{sample_type}-{sample}.txt"
    log: "logs/clumpify_single/{sample_type}-{sample}_initial.log"
    threads: 16
    resources: time_min=2880, mem_mb = lambda wildcards, attempt: attempt * 175000  # standard
    shell:
        """
        set -o pipefail # should be set by snakemake already

        #BBtools use more memory than given, reduce amount given by 20% to stay within job specs.
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)

        clumpify.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in={input.reads} \
            out={params.clumped_reads} \
            groups=auto \
            zl=9 pigz \
            t={threads} \
            2>&1 | tee {log}

        rm {input.reads}
        mv {params.clumped_reads} {input.reads}
        """


rule deduplicate:
    input: 
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        clumpify = "data/omics/{sample_type}/{sample}/reads/done.touch"
    output: 
        dedup_interleaved = temp("data/omics/{sample_type}/{sample}/reads/dedup_interleaved.fastq.gz"),
        dedup_reads_fwd = "data/omics/{sample_type}/{sample}/reads/dedup_reads_fwd.fastq.gz",
        dedup_reads_rev = "data/omics/{sample_type}/{sample}/reads/dedup_reads_rev.fastq.gz"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/dedup/{sample_type}-{sample}_dedup.log"
    threads: 24
    # resources: time_min=2880,
    #     mem_mb = lambda wildcards, attempt: attempt * 170000,
    #     #partition = "largemem"
    resources: 
        partition = "largemem",
        time_min = 7200,
        mem_mb = 1000000
    shell:
        """
        #BBtools use more memory than given, amount given by 20% to stay within job specs.
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.6)/1" | bc)

        dedupe.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.fwd_reads} \
            in2={input.rev_reads} \
            out={output.dedup_interleaved} \
            t={threads} \
            2>&1 | tee {log}

        # Dedup only outputs interleaved files, this just converts back to paired
        reformat.sh in={output.dedup_interleaved} \
            out1={output.dedup_reads_fwd} \
            out2={output.dedup_reads_rev} 2>&1 | tee -a {log}
        """


# rule de_interleave:
#     input: 
#         reads = "import/staging/jgi_2022/all_sample_filtered_reads/{sample}_interleaved.fastq.gz"
#     output: 
#         reads_fwd = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
#         reads_rev = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz"
#     conda: "config/conda_yaml/main.yaml"
#     log: "logs/de_interleave/{sample_type}-{sample}.log"
#     threads: 24
#     # resources: time_min=2880,
#     #     mem_mb = lambda wildcards, attempt: attempt * 170000,
#     #     #partition = "largemem"
#     resources: 
#         #partition = "largemem",
#         time_min = 7200,
#         mem_mb = 120000
#     shell:
#         """
#         #BBtools use more memory than given, amount given by 20% to stay within job specs.
#         bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.6)/1" | bc)

#         # Dedup only outputs interleaved files, this just converts back to paired
#         reformat.sh in={input.reads} \
#             out1={output.reads_fwd} \
#             out2={output.reads_rev} 2>&1 | tee -a {log}
#         """

#ruleorder: remove_contaminants_fastp > de_interleave


rule fastp:
    input: 
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        clumped = "data/omics/{sample_type}/{sample}/reads/done.touch"
    output: 
        tmp_fwd = temp("data/omics/{sample_type}/{sample}/reads/temp_fastp_fwd_reads.fastq.gz"),
        tmp_rev = temp("data/omics/{sample_type}/{sample}/reads/temp_fastp_rev_reads.fastq.gz"),
        fwd_reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_fwd_reads.fastq.gz"),
        rev_reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_rev_reads.fastq.gz"),
        html_dedup = "data/omics/{sample_type}/{sample}/reads/qc/fastp_dedup.html",
        json_dedup = "data/omics/{sample_type}/{sample}/reads/qc/fastp_dedup.json",
        html = "data/omics/{sample_type}/{sample}/reads/qc/fastp.html",
        json = "data/omics/{sample_type}/{sample}/reads/qc/fastp.json"
    conda: "config/conda_yaml/fastp.yaml"
    benchmark:
        "benchmarks/fastp/{sample_type}-{sample}.txt"
    log: "logs/fastp/{sample_type}-{sample}_fastp.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 60000,
        time_min=2880
    shell:
        """
        # First deduplicate
        fastp \
            -i {input.fwd_reads} -I {input.rev_reads} \
            -o {output.tmp_fwd} -O {output.tmp_rev} \
            -h {output.html_dedup} -j {output.json_dedup} \
            --thread {threads} \
            -z 3 \
            --dedup \
            --dup_calc_accuracy 6 2>&1 | tee {log}
        
        # Then trim and remove adapters
        fastp \
            -i {output.tmp_fwd} -I {output.tmp_rev} \
            -o {output.fwd_reads} -O {output.rev_reads} \
            -h {output.html} -j {output.json} \
            --thread {threads} \
            -z 9 \
            --length_required 50 \
            --n_base_limit 5 \
            --low_complexity_filter --complexity_threshold 7 \
            --detect_adapter_for_pe \
            --correction \
            --cut_front \
            --cut_tail \
            --cut_window_size=4 \
            --cut_mean_quality 20 \
            --overrepresentation_analysis 2>&1 | tee -a {log}
        """

rule fastp_no_dedup:
    input: 
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        clumped = "data/omics/{sample_type}/{sample}/reads/done.touch"
    output: 
        fwd_reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_no_dedup_fwd_reads.fastq.gz"),
        rev_reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_no_dedup_rev_reads.fastq.gz"),
        html = "data/omics/{sample_type}/{sample}/reads/qc/fastp_no_dedup.html",
        json = "data/omics/{sample_type}/{sample}/reads/qc/fastp_no_dedup.json"
    conda: "config/conda_yaml/fastp.yaml"
    benchmark:
        "benchmarks/fastp_no_dedup/{sample_type}-{sample}.txt"
    log: "logs/fastp_no_dedup/{sample_type}-{sample}_fastp.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 60000,
        time_min=2880
    shell:
        """
        # Filter, trim, and remove adapters
        fastp \
            -i {input.fwd_reads} -I {input.rev_reads} \
            -o {output.fwd_reads} -O {output.rev_reads} \
            -h {output.html} -j {output.json} \
            --thread {threads} \
            -z 9 \
            --length_required 50 \
            --n_base_limit 5 \
            --low_complexity_filter --complexity_threshold 7 \
            --detect_adapter_for_pe \
            --correction \
            --cut_front \
            --cut_tail \
            --cut_window_size=4 \
            --cut_mean_quality 20 \
            --overrepresentation_analysis 2>&1 | tee -a {log}
        """

# Single-end twins of fastp and fastp_no_dedup. --detect_adapter_for_pe and
# --correction (overlap-based) only apply to pairs, so they're left out; fastp
# auto-detects adapters in single-end mode by default.
rule fastp_single:
    input:
        reads = "data/omics/{sample_type}/{sample}/reads/raw_single_reads.fastq.gz",
        clumped = "data/omics/{sample_type}/{sample}/reads/done_single.touch"
    output:
        tmp_reads = temp("data/omics/{sample_type}/{sample}/reads/temp_fastp_single_reads.fastq.gz"),
        reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_single_reads.fastq.gz"),
        html_dedup = "data/omics/{sample_type}/{sample}/reads/qc/fastp_single_dedup.html",
        json_dedup = "data/omics/{sample_type}/{sample}/reads/qc/fastp_single_dedup.json",
        html = "data/omics/{sample_type}/{sample}/reads/qc/fastp_single.html",
        json = "data/omics/{sample_type}/{sample}/reads/qc/fastp_single.json"
    conda: "config/conda_yaml/fastp.yaml"
    benchmark:
        "benchmarks/fastp_single/{sample_type}-{sample}.txt"
    log: "logs/fastp_single/{sample_type}-{sample}_fastp.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 60000,
        time_min=2880
    shell:
        """
        # First deduplicate
        fastp \
            -i {input.reads} \
            -o {output.tmp_reads} \
            -h {output.html_dedup} -j {output.json_dedup} \
            --thread {threads} \
            -z 3 \
            --dedup \
            --dup_calc_accuracy 6 2>&1 | tee {log}

        # Then trim and remove adapters
        fastp \
            -i {output.tmp_reads} \
            -o {output.reads} \
            -h {output.html} -j {output.json} \
            --thread {threads} \
            -z 9 \
            --length_required 50 \
            --n_base_limit 5 \
            --low_complexity_filter --complexity_threshold 7 \
            --cut_front \
            --cut_tail \
            --cut_window_size=4 \
            --cut_mean_quality 20 \
            --overrepresentation_analysis 2>&1 | tee -a {log}
        """

rule fastp_no_dedup_single:
    input:
        reads = "data/omics/{sample_type}/{sample}/reads/raw_single_reads.fastq.gz",
        clumped = "data/omics/{sample_type}/{sample}/reads/done_single.touch"
    output:
        reads = temp("data/omics/{sample_type}/{sample}/reads/fastp_no_dedup_single_reads.fastq.gz"),
        html = "data/omics/{sample_type}/{sample}/reads/qc/fastp_no_dedup_single.html",
        json = "data/omics/{sample_type}/{sample}/reads/qc/fastp_no_dedup_single.json"
    conda: "config/conda_yaml/fastp.yaml"
    benchmark:
        "benchmarks/fastp_no_dedup_single/{sample_type}-{sample}.txt"
    log: "logs/fastp_no_dedup_single/{sample_type}-{sample}_fastp.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 60000,
        time_min=2880
    shell:
        """
        # Filter, trim, and remove adapters
        fastp \
            -i {input.reads} \
            -o {output.reads} \
            -h {output.html} -j {output.json} \
            --thread {threads} \
            -z 9 \
            --length_required 50 \
            --n_base_limit 5 \
            --low_complexity_filter --complexity_threshold 7 \
            --cut_front \
            --cut_tail \
            --cut_window_size=4 \
            --cut_mean_quality 20 \
            --overrepresentation_analysis 2>&1 | tee -a {log}
        """

rule fastqc_fastp:
    input:
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/fastp_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/fastp_rev_reads.fastq.gz",
    output:
        #fwd_report = "data/omics/{sample_type}/{sample}/reads/fastqc_raw/fwd_fastqc.html",
        #rev_report = "data/omics/{sample_type}/{sample}/reads/fastqc_raw/rev_fastqc.html"
        touch("data/omics/{sample_type}/{sample}/reads/fastqc_fastp/.done")
    conda:
          "config/conda_yaml/fastqc.yaml"
    threads: 1
    resources: time_min = 7200, mem_mb = 60000
    shell:
        """
        mkdir -p data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_fastp
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_fastp -t {threads} {input.fwd_reads}
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_fastp -t {threads} {input.rev_reads}
        """

rule fastqc_raw:
    input:
        clumpify_done = "data/omics/{sample_type}/{sample}/reads/done.touch",
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
    output:
        #fwd_report = "data/omics/{sample_type}/{sample}/reads/fastqc_raw/fwd_fastqc.html",
        #rev_report = "data/omics/{sample_type}/{sample}/reads/fastqc_raw/rev_fastqc.html"
        touch("data/omics/{sample_type}/{sample}/reads/fastqc_raw/.done")
    conda:
          "config/conda_yaml/fastqc.yaml"
    threads: 1
    resources: time_min = 7200, mem_mb = 60000
    shell:
        """
        mkdir -p data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_raw
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_raw -t {threads} {input.fwd_reads}
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_raw -t {threads} {input.rev_reads}
        """

rule multiqc:
    input: 
        "data/omics/{sample_type}/{sample}/reads/fastqc_fastp/.done",
        "data/omics/{sample_type}/{sample}/reads/fastqc_decontam/.done",
        "data/omics/{sample_type}/{sample}/reads/fastqc_raw/.done",
        #"data/omics/{sample_type}/{sample}/reads/fastqc_teal_decon/.done"
    output: 
        multiqc_dir = directory("data/omics/{sample_type}/{sample}/reads/qc/multiqc")
    conda: "config/conda_yaml/multiqc.yaml"
    benchmark:
        "benchmarks/multiqc/{sample_type}-{sample}.txt"
    log: "logs/multiqc/{sample_type}-{sample}.log"
    resources: mem_mb = 20000, time_min=2880
    shell:
        """
        multiqc --interactive -d data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_* -o {output.multiqc_dir}
        """

rule get_contaminants:
    output: 
        human_genome = "data/reference/contaminants/human.fa.gz",
        spike_ins = "data/reference/contaminants/spike-ins.fa"
    shell:
        """
        wget -O {output.human_genome} http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.p13.genome.fa.gz
        wget -O {output.spike_ins} https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/raw/master/spike-ins.fa
        """

rule bb_index:
    input:
        human_genome = ancient(rules.get_contaminants.output.human_genome)
    output:
        "data/reference/contaminants/ref/genome/1/summary.txt",
        index = directory("data/reference/contaminants/ref/")
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/bbmap_index.log"
    benchmark:
        "benchmarks/bb_index.txt"
    threads: 8
    resources: mem_mb = 50000
    shell:
        """        
        bbmap.sh \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            t={threads} \
            2>&1 | tee {log}
        """

rule remove_contaminants:
    input:
        dedup_reads_fwd = rules.deduplicate.output.dedup_reads_fwd,
        dedup_reads_rev = rules.deduplicate.output.dedup_reads_rev,
        human_genome = rules.get_contaminants.output.human_genome,
        spike_ins = rules.get_contaminants.output.spike_ins,
        adapters = "data/reference/contaminants/adapters.fa",
        bbmap_index = "data/reference/contaminants/ref"
    output:
        trimmed_fwd = "data/omics/{sample_type}/{sample}/reads/trimmed_fwd_reads.fastq.gz",
        trimmed_rev = "data/omics/{sample_type}/{sample}/reads/trimmed_rev_reads.fastq.gz",
        phix_rm_fwd = "data/omics/{sample_type}/{sample}/reads/phix_fwd_reads.fastq.gz",
        phix_rm_rev = "data/omics/{sample_type}/{sample}/reads/phix_rev_reads.fastq.gz",
        decon_fwd = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads.fastq.gz",
        decon_rev = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads.fastq.gz",
        cleaned_fwd = "data/omics/{sample_type}/{sample}/reads/cleaned_fwd_reads.fastq.gz",
        cleaned_rev = "data/omics/{sample_type}/{sample}/reads/cleaned_rev_reads.fastq.gz"
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/read_qc/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/remove_contaminants/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 120000, time_min = 2880
    shell:
        """       
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)
       
        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"

        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.dedup_reads_fwd} \
            in2={input.dedup_reads_rev} \
            out1={output.trimmed_fwd} \
            out2={output.trimmed_rev} \
            t={threads} \
            minlen=50 \
            qtrim=rl \
            trimq=15 \
            ref={input.adapters} \
            path={params.bbmap_index_path} \
            ktrim=r k=23 mink=11 hdist=1 \
            2>&1 | tee {log}
        
        echo "\n\n***doing spike-in removal***\n\n" >> {log}
        
        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={output.trimmed_fwd} \
            in2={output.trimmed_rev} \
            outu1={output.phix_rm_fwd} \
            outu2={output.phix_rm_rev} \
            t={threads} k=31 hdist=1 \
            ref={input.spike_ins} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        
        echo "\n\n***doing remove contaminants***\n\n" >> {log}
        bbmap.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={output.phix_rm_fwd} \
            in2={output.phix_rm_rev} \
            outu1={output.decon_fwd} \
            outu2={output.decon_rev} \
            t={threads} fast=t \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            -Xmx{resources.mem_mb}m  \
            2>&1 | tee -a {log}
        
        echo "\n\n***Running RemovePolyPairs.pl***\n\n" | tee -a {log}
        perl $BASE/code/RemovePolyPairs.pl {output.decon_fwd} {output.decon_rev} 50 {output.cleaned_fwd} {output.cleaned_rev} 2>&1 | tee -a {log}
        """

rule count_reads:
    input:
        raw_reads_fwd = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        raw_reads_rev = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        deduped_reads_fwd = "data/omics/{sample_type}/{sample}/reads/dedup_reads_fwd.fastq.gz",
        deduped_reads_rev = "data/omics/{sample_type}/{sample}/reads/dedup_reads_rev.fastq.gz",
        qual_filt_and_trimmed_fwd = "data/omics/{sample_type}/{sample}/reads/trimmed_fwd_reads.fastq.gz",
        qual_filt_and_trimmed_rev = "data/omics/{sample_type}/{sample}/reads/trimmed_rev_reads.fastq.gz",
        decon_reads_fwd = "data/omics/{sample_type}/{sample}/reads/cleaned_fwd_reads.fastq.gz",
        decon_reads_rev = "data/omics/{sample_type}/{sample}/reads/cleaned_rev_reads.fastq.gz"
    output:
        "data/omics/{sample_type}/{sample}/reads/{sample}_read_count.tsv"
    shell:
        """
        printf "read_state\tfwd_read_count\trev_read_count\n" > {output}
        printf "raw_reads\t$(($(zcat {input.raw_reads_fwd} | wc -l) / 4 ))\t$(($(zcat {input.raw_reads_rev} | wc -l) / 4 ))\n" >> {output}
        printf "deduped_reads\t$(($(zcat {input.deduped_reads_fwd} | wc -l) / 4 ))\t$(($(zcat {input.deduped_reads_rev} | wc -l) / 4 ))\n" >> {output}
        printf "filt_and_trimmed_reads\t$(($(zcat {input.qual_filt_and_trimmed_fwd} | wc -l) / 4 ))\t$(($(zcat {input.qual_filt_and_trimmed_rev} | wc -l) / 4 ))\n" >> {output}
        printf "decon_reads\t$(($(zcat {input.decon_reads_fwd} | wc -l) / 4 ))\t$(($(zcat {input.decon_reads_rev} | wc -l) / 4 ))\n" >> {output}
        """

rule remove_contaminants_fastp:
    input:
        dedup_reads_fwd = rules.fastp.output.fwd_reads,
        dedup_reads_rev = rules.fastp.output.rev_reads,
        human_genome = ancient(rules.get_contaminants.output.human_genome),
        spike_ins = ancient(rules.get_contaminants.output.spike_ins),
        bbmap_index = ancient("data/reference/contaminants/ref")
    output:
        phix_rm_fwd = temp("data/omics/{sample_type}/{sample}/reads/phix_fwd_reads_fastp.fastq.gz"),
        phix_rm_rev = temp("data/omics/{sample_type}/{sample}/reads/phix_rev_reads_fastp.fastq.gz"),
        decon_fwd = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        decon_rev = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/remove_contaminants_fastp/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/remove_contaminants_fastp/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 120000, time_min = 2880
    shell:
        """
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)
       
        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"

        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.dedup_reads_fwd} \
            in2={input.dedup_reads_rev} \
            outu1={output.phix_rm_fwd} \
            outu2={output.phix_rm_rev} \
            t={threads} k=31 hdist=1 \
            ref={input.spike_ins} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        
        echo "\n\n***doing remove contaminants***\n\n" >> {log}
        bbmap.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={output.phix_rm_fwd} \
            in2={output.phix_rm_rev} \
            outu1={output.decon_fwd} \
            outu2={output.decon_rev} \
            t={threads} fast=t \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        """

rule remove_contaminants_fastp_no_dedup:
    input:
        dedup_reads_fwd = rules.fastp_no_dedup.output.fwd_reads,
        dedup_reads_rev = rules.fastp_no_dedup.output.rev_reads,
        human_genome = ancient(rules.get_contaminants.output.human_genome),
        spike_ins = ancient(rules.get_contaminants.output.spike_ins),
        bbmap_index = ancient("data/reference/contaminants/ref")
    output:
        phix_rm_fwd = temp("data/omics/{sample_type}/{sample}/reads/phix_fwd_reads_fastp_no_dedup.fastq.gz"),
        phix_rm_rev = temp("data/omics/{sample_type}/{sample}/reads/phix_rev_reads_fastp_no_dedup.fastq.gz"),
        decon_fwd = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        decon_rev = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/remove_contaminants_fastp_no_dedup/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/remove_contaminants_fastp_no_dedup/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 120000, time_min = 2880
    shell:
        """
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)
       
        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"

        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.dedup_reads_fwd} \
            in2={input.dedup_reads_rev} \
            outu1={output.phix_rm_fwd} \
            outu2={output.phix_rm_rev} \
            t={threads} k=31 hdist=1 \
            ref={input.spike_ins} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        
        echo "\n\n***doing remove contaminants***\n\n" >> {log}
        bbmap.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={output.phix_rm_fwd} \
            in2={output.phix_rm_rev} \
            outu1={output.decon_fwd} \
            outu2={output.decon_rev} \
            t={threads} fast=t \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        """

rule ribodetector:
    input:
        decon_fwd = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        decon_rev = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    output:
        ribo_removed_fwd = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_fwd_reads_fastp.fastq.gz",
        ribo_removed_rev = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_rev_reads_fastp.fastq.gz",
        ribo_fwd = "data/omics/{sample_type}/{sample}/reads/ribo_only_fwd_reads_fastp.fastq.gz",
        ribo_rev = "data/omics/{sample_type}/{sample}/reads/ribo_only_rev_reads_fastp.fastq.gz"
    params:
    conda: "config/conda_yaml/ribodetector.yaml"
    log: "logs/ribodetector/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/ribodetector/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = 120000, time_min = 2880, gpu_mem_gb = 22, partition = "gpu", gpu = 1
    priority: 2
    shell:
        """
        ribodetector \
            -t {threads} \
            -i {input.decon_fwd} {input.decon_rev} \
            -m {resources.gpu_mem_gb} \
            -l 150 \
            -e rrna \
            --chunk_size 256 \
            -r {output.ribo_fwd} {output.ribo_rev} \
            -o {output.ribo_removed_fwd} {output.ribo_removed_rev}
            # --chunk_size 256 \
        """

# Single-end twins of remove_contaminants_fastp(_no_dedup) and ribodetector
rule remove_contaminants_fastp_single:
    input:
        dedup_reads = rules.fastp_single.output.reads,
        human_genome = ancient(rules.get_contaminants.output.human_genome),
        spike_ins = ancient(rules.get_contaminants.output.spike_ins),
        bbmap_index = ancient("data/reference/contaminants/ref")
    output:
        phix_rm = temp("data/omics/{sample_type}/{sample}/reads/phix_single_reads_fastp.fastq.gz"),
        decon = "data/omics/{sample_type}/{sample}/reads/decon_single_reads_fastp.fastq.gz"
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/remove_contaminants_fastp_single/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/remove_contaminants_fastp_single/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 120000, time_min = 2880
    shell:
        """
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)

        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"

        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in={input.dedup_reads} \
            outu={output.phix_rm} \
            t={threads} k=31 hdist=1 \
            ref={input.spike_ins} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}

        echo "\n\n***doing remove contaminants***\n\n" >> {log}
        bbmap.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in={output.phix_rm} \
            outu={output.decon} \
            t={threads} fast=t \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        """

rule remove_contaminants_fastp_no_dedup_single:
    input:
        dedup_reads = rules.fastp_no_dedup_single.output.reads,
        human_genome = ancient(rules.get_contaminants.output.human_genome),
        spike_ins = ancient(rules.get_contaminants.output.spike_ins),
        bbmap_index = ancient("data/reference/contaminants/ref")
    output:
        phix_rm = temp("data/omics/{sample_type}/{sample}/reads/phix_single_reads_fastp_no_dedup.fastq.gz"),
        decon = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_single_reads_fastp.fastq.gz"
    params:
        bbmap_index_path = "data/reference/contaminants"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/remove_contaminants_fastp_no_dedup_single/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/remove_contaminants_fastp_no_dedup_single/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 120000, time_min = 2880
    shell:
        """
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)

        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"

        bbduk.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in={input.dedup_reads} \
            outu={output.phix_rm} \
            t={threads} k=31 hdist=1 \
            ref={input.spike_ins} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}

        echo "\n\n***doing remove contaminants***\n\n" >> {log}
        bbmap.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in={output.phix_rm} \
            outu={output.decon} \
            t={threads} fast=t \
            ref={input.human_genome} \
            path={params.bbmap_index_path} \
            2>&1 | tee -a {log}
        """

rule ribodetector_single:
    input:
        decon = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_single_reads_fastp.fastq.gz"
    output:
        ribo_removed = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_single_reads_fastp.fastq.gz",
        ribo = "data/omics/{sample_type}/{sample}/reads/ribo_only_single_reads_fastp.fastq.gz"
    conda: "config/conda_yaml/ribodetector.yaml"
    log: "logs/ribodetector_single/{sample_type}-{sample}.log"
    benchmark:
        "benchmarks/ribodetector_single/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = 120000, time_min = 2880, gpu_mem_gb = 22, partition = "gpu", gpu = 1
    priority: 2
    shell:
        """
        ribodetector \
            -t {threads} \
            -i {input.decon} \
            -m {resources.gpu_mem_gb} \
            -l 150 \
            -e rrna \
            --chunk_size 256 \
            -r {output.ribo} \
            -o {output.ribo_removed}
        """

rule make_read_blastdb:
    input: 
        decon_fwd = "data/omics/metagenomes/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        decon_rev = "data/omics/metagenomes/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output:
        concat_reads = temp("data/omics/metagenomes/{sample}/reads/concat_decon_reads_fastp.fasta"),
        db_index_made = touch("data/omics/metagenomes/{sample}/reads/.read_blast_index_created")
    conda: "config/conda_yaml/seqtk.yaml"
    log:
        "logs/makeblastdb_reads/{sample}.log"
    resources: mem_mb=5000, time_min=120
    shell:
        """
        seqtk seq -a {input.decon_fwd} > {output.concat_reads}
        seqtk seq -a {input.decon_rev} >> {output.concat_reads}

        makeblastdb -in {output.concat_reads} -dbtype nucl -logfile {log}
        """


rule blast_nuc:
    input:
        blast_db = rules.make_read_blastdb.output.concat_reads,
        blast_db_index = rules.make_read_blastdb.output.db_index_made,
        gene = "data/reference/blast_queries/{query}.fasta"
    output:
        blast_res = "data/omics/metagenomes/{sample}/BLAST/{query}__{sample}.blastn"
    log:
        "logs/BLAST/{query}__{sample}.log"
    threads: 32
    resources: mem_mb=5000, time_min=120
    shell:
        """
        blastn -query {input.gene} \
            -db {input.blast_db} \
            -out {output.blast_res} \
            -outfmt '6 std qcovs stitle qseq sseq' \
            -num_threads {threads}

        # removed additional output columns: -outfmt '6 std qcovs stitle' \
        # also removed database size standardization: -dbsize 1000000 \
        """

rule fastqc_decontam:
    input:
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output:
        touch("data/omics/{sample_type}/{sample}/reads/fastqc_decontam/.done")
    conda:
          "config/conda_yaml/fastqc.yaml"
    threads: 1
    resources: mem_mb = 16000, time_min = 2880
    shell:
        """
        mkdir -p data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_decontam
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_decontam -t {threads} {input.fwd_reads}
        fastqc -o data/omics/{wildcards.sample_type}/{wildcards.sample}/reads/fastqc_decontam -t {threads} {input.rev_reads}
        """

rule bbnorm:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        fwd_norm = temp("data/omics/{sample_type}/{sample}/reads/bbnorm_fwd_reads.fastq.gz"),
        rev_norm = temp("data/omics/{sample_type}/{sample}/reads/bbnorm_rev_reads.fastq.gz")
    params: "target=100 mindepth=2 bits=16 prefilter ecc=t"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/bbnorm/{sample_type}/{sample}.log"
    benchmark:
        "benchmarks/bbnorm/{sample_type}/{sample}.txt"
    threads: 36
    resources: mem_mb = lambda wildcards, attempt: attempt * 80000, time_min = 2880
    shell:
        """        
        bbmap_mem=$(echo "scale=-1; ({resources.mem_mb}*0.8)/1" | bc)
       
        echo "Job memory= {resources.mem_mb}, bbmap allocated memory=$bbmap_mem because it is greedy"
        
        bbnorm.sh \
            -Xmx${{bbmap_mem}}m -eoom \
            in1={input.fwd_reads} \
            in2={input.rev_reads} \
            out1={output.fwd_norm} \
            out2={output.rev_norm} \
            t={threads} \
            {params} \
            1>>{log} 2>&1
        """

rule count_reads_fastp:
    input:
        raw_reads_fwd = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        raw_reads_rev = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        deduped_reads_fwd = "data/omics/{sample_type}/{sample}/reads/fastp_fwd_reads.fastq.gz",
        deduped_reads_rev = "data/omics/{sample_type}/{sample}/reads/fastp_rev_reads.fastq.gz",
        qual_filt_and_trimmed_fwd = rules.fastp.output.fwd_reads,
        qual_filt_and_trimmed_rev = rules.fastp.output.rev_reads,
        decon_reads_fwd = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        decon_reads_rev = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        #bbnorm_reads_fwd = rules.bbnorm.output.fwd_norm,
        #bbnorm_reads_rev = rules.bbnorm.output.rev_norm,
    output:
        "data/omics/{sample_type}/{sample}/reads/{sample}_read_count_fastp.tsv"
    threads: 4
    shell:
        """
        printf "read_state\tfwd_read_count\trev_read_count\n" > {output} &&
        printf "raw_reads\t$(($(pigz -dc -p {threads} {input.raw_reads_fwd} | wc -l) / 4 ))\t$(($(pigz -dc -p {threads} {input.raw_reads_rev} | wc -l) / 4 ))\n" >> {output} &&
        printf "deduped_reads\t$(($(pigz -dc -p {threads} {input.deduped_reads_fwd} | wc -l) / 4 ))\t$(($(pigz -dc -p {threads} {input.deduped_reads_rev} | wc -l) / 4 ))\n" >> {output} &&
        printf "filt_and_trimmed_reads\t$(($(pigz -dc -p {threads} {input.qual_filt_and_trimmed_fwd} | wc -l) / 4 ))\t$(($(pigz -dc -p {threads} {input.qual_filt_and_trimmed_rev} | wc -l) / 4 ))\n" >> {output} &&
        printf "decon_reads\t$(($(pigz -dc -p {threads} {input.decon_reads_fwd} | wc -l) / 4 ))\t$(($(pigz -dc -p {threads} {input.decon_reads_rev} | wc -l) / 4 ))\n" >> {output}
        """
        #printf "bbnorm_reads\t$(($(pigz -dc -p {threads} {input.bbnorm_reads_fwd} | wc -l) / 4 ))\t$(($(pigz -dc -p {threads} {input.bbnorm_reads_rev} | wc -l) / 4 ))\n" >> {output}

# Target rule: seqkit stats for the same read files counted by count_reads_fastp
rule seqkit_stats_fastp:
    input:
        expand("data/omics/{sample_type}/{sample}/reads/read_stats/{reads}.txt",
            reads = ["raw_fwd_reads", "raw_rev_reads",
                     "fastp_fwd_reads", "fastp_rev_reads",
                     "decon_fwd_reads_fastp", "decon_rev_reads_fastp"],
            allow_missing = True)
    output:
        touch("data/omics/{sample_type}/{sample}/reads/read_stats/.fastp_done")
    localrule: True

# Target rule: metaT equivalent, covering dedup and no-dedup plus rRNA-removed reads
rule seqkit_stats_metaT:
    input:
        expand("data/omics/metatranscriptomes/{sample}/reads/read_stats/{reads}.txt",
            reads = ["raw_fwd_reads", "raw_rev_reads",
                     "fastp_fwd_reads", "fastp_rev_reads",
                     "decon_fwd_reads_fastp", "decon_rev_reads_fastp",
                     "fastp_no_dedup_fwd_reads", "fastp_no_dedup_rev_reads",
                     "noDedup_decon_fwd_reads_fastp", "noDedup_decon_rev_reads_fastp",
                     "ribodeplete_noDedup_decon_fwd_reads_fastp", "ribodeplete_noDedup_decon_rev_reads_fastp",
                     "ribo_only_fwd_reads_fastp", "ribo_only_rev_reads_fastp"],
            allow_missing = True)
    output:
        touch("data/omics/metatranscriptomes/{sample}/reads/read_stats/.metaT_done")
    localrule: True

# Single-end twin of seqkit_stats_metaT (same .metaT_done target)
rule seqkit_stats_metaT_single:
    input:
        single_end = single_end_gate,
        stats = expand("data/omics/metatranscriptomes/{sample}/reads/read_stats/{reads}.txt",
            reads = ["raw_single_reads",
                     "fastp_single_reads",
                     "decon_single_reads_fastp",
                     "fastp_no_dedup_single_reads",
                     "noDedup_decon_single_reads_fastp",
                     "ribodeplete_noDedup_decon_single_reads_fastp",
                     "ribo_only_single_reads_fastp"],
            allow_missing = True)
    output:
        touch("data/omics/metatranscriptomes/{sample}/reads/read_stats/.metaT_done")
    localrule: True

ruleorder: seqkit_stats_metaT_single > seqkit_stats_metaT

rule assemble_metaspades:
    input:
        fwd_reads = rules.bbnorm.output.fwd_norm,
        rev_reads = rules.bbnorm.output.rev_norm
    output:
        assembly_dir = directory("data/omics/{sample_type}/{sample}/assembly/metaspades"),
        contigs = "data/omics/{sample_type}/{sample}/assembly/metaspades/contigs.fasta"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/metaspades/{sample_type}_{sample}.log"
    benchmark: "benchmarks/metaspades/{sample_type}_{sample}.txt"
    threads: 36  # 24/24/36/64
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 120000
    #resources: time_min=20000, mem_mb = 500000, partition = "largemem"
    resources: time_min=20000, mem_mb = 170000
    #resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        metaspades.py \
            -t {threads} \
            --memory $(({resources.mem_mb}/1024)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {output.assembly_dir} 2>&1 | tee {log}
        """

rule assemble_metaspades_noNORM:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        assembly_dir = directory("data/omics/{sample_type}/{sample}/assembly/metaspades_noNORM"),
        contigs = "data/omics/{sample_type}/{sample}/assembly/metaspades_noNORM/contigs.fasta"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/metaspades_noNORM/{sample_type}_{sample}.log"
    benchmark: "benchmarks/metaspades_noNORM/{sample_type}_{sample}.txt"
    threads: 64  # 24/24/36/64
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 120000
    #resources: time_min=20000, mem_mb = 500000, partition = "largemem"
    #resources: time_min=20000, mem_mb = 170000
    resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        metaspades.py \
            -t {threads} \
            --memory $(({resources.mem_mb}/1024)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {output.assembly_dir} 2>&1 | tee {log}
        """

rule assemble_biosyntheticSPAdes:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        assembly_dir = directory("data/omics/{sample_type}/{sample}/assembly/biosyntheticSPAdes"),
        contigs = "data/omics/{sample_type}/{sample}/assembly/biosyntheticSPAdes/scaffolds.fasta"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/biosyntheticSPAdes/{sample_type}_{sample}.log"
    benchmark: "benchmarks/biosyntheticSPAdes/{sample_type}_{sample}.txt"
    threads: 24  # 24/24/36/64
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 120000
    resources: time_min=20000, mem_mb = 500000, partition = "largemem"
    #resources: time_min=20000, mem_mb = 170000
    #resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        metaspades.py \
            -t {threads} \
            --bio \
            --memory $(({resources.mem_mb}/1024)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {output.assembly_dir} 2>&1 | tee {log}
        """

rule assemble_RNAspades:
    input:
        fwd_reads = rules.ribodetector.output.ribo_removed_fwd,
        rev_reads = rules.ribodetector.output.ribo_removed_rev
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/RNAspades/transcripts.fasta"
    params:
        assembly_dir = "data/omics/{sample_type}/{sample}/assembly/RNAspades"
    conda: "config/conda_yaml/spades4.yaml"
    log: "logs/assembly/RNAspades/{sample_type}_{sample}.log"
    benchmark: "benchmarks/RNAspades/{sample_type}_{sample}.txt"
    threads: 64  # 24/24/36/64
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 120000
    #resources: time_min=20000, mem_mb = 500000, partition = "largemem"
    #resources: time_min=20000, mem_mb = 170000
    resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        rnaspades.py \
            -t {threads} \
            --memory $(({resources.mem_mb}/1024)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {params.assembly_dir} 2>&1 | tee {log}
        """

# Single-end twin of assemble_RNAspades (same transcripts.fasta, so
# rename_RNAspades_contigs and everything after it are shared)
rule assemble_RNAspades_single:
    input:
        single_end = single_end_gate,
        reads = rules.ribodetector_single.output.ribo_removed
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/RNAspades/transcripts.fasta"
    params:
        assembly_dir = "data/omics/{sample_type}/{sample}/assembly/RNAspades"
    conda: "config/conda_yaml/spades4.yaml"
    log: "logs/assembly/RNAspades/{sample_type}_{sample}.log"
    benchmark: "benchmarks/RNAspades/{sample_type}_{sample}.txt"
    threads: 64  # 24/24/36/64
    resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        rnaspades.py \
            -t {threads} \
            --memory $(({resources.mem_mb}/1024)) \
            -s {input.reads} \
            -o {params.assembly_dir} 2>&1 | tee {log}
        """

ruleorder: assemble_RNAspades_single > assemble_RNAspades

rule assemble_biosyntheticSPAdes_100x:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        assembly_dir = directory("data/omics/{sample_type}/{sample}/assembly/biosyntheticSPAdes_100x"),
        contigs = "data/omics/{sample_type}/{sample}/assembly/biosyntheticSPAdes_100x/scaffolds.fasta"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/metaspades_100x/{sample_type}_{sample}.log"
    benchmark: "benchmarks/metaspades_100x/{sample_type}_{sample}.txt"
    threads: 64  # 24/24/36/64
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 120000
    resources: time_min=20000, mem_mb = 500000, partition = "largemem"
    #resources: time_min=20000, mem_mb = 170000
    #resources: time_min=20000, mem_mb = 500000
    shell:
        """
        export OMP_NUM_THREADS={threads}

        metaspades.py \
            -t {threads} \
            --bio \
            --memory $(({resources.mem_mb}/1024)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {output.assembly_dir} 2>&1 | tee {log}
        """

rule rename_metaspades_contigs:
    input: 
        script = "<code>/rename_contigs.R",
        contigs = "data/projects/{project}/{sample_type}/{sample}/assembly/metaspades_noNORM/contigs.fasta",
        #assembly_done = "data/omics/{sample_type}/{sample}/assembly/megahit/.done"
    output:
        contigs = "data/projects/{project}/{sample_type}/{sample}/assembly/metaspades_noNORM/contigs.renamed.fasta",
        contig_info = "data/projects/{project}/{sample_type}/{sample}/assembly/metaspades_noNORM/contigs_info.tsv"
        #done = touch("data/omics/{sample_type}/{sample}/assembly/megahit/.contigs_renamed")
    container: "docker://eandersk/r_microbiome"
    resources: time_min=200, mem_mb = 50000
    shell:
        """
        pwd
        
        {input.script} \
            -i {input.contigs} \
            -o {output.contigs} \
            -s {output.contig_info} \
            -p {wildcards.sample}
        """

rule rename_RNAspades_contigs:
    input: 
        script = "<code>/rename_contigs.R",
        contigs = "data/omics/{sample_type}/{sample}/assembly/RNAspades/transcripts.fasta",
        #assembly_done = "data/omics/{sample_type}/{sample}/assembly/megahit/.done"
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/RNAspades/contigs.renamed.fasta",
        contig_info = "data/omics/{sample_type}/{sample}/assembly/RNAspades/contigs_info.tsv"
        #done = touch("data/omics/{sample_type}/{sample}/assembly/megahit/.contigs_renamed")
    container: "docker://eandersk/r_microbiome"
    resources: time_min=200, mem_mb = 50000
    shell:
        """
        pwd
        
        {input.script} \
            -i {input.contigs} \
            -o {output.contigs} \
            -s {output.contig_info} \
            -p {wildcards.sample}
        """


rule assemble_megahit:
    input:
        fwd_reads = rules.bbnorm.output.fwd_norm,
        rev_reads = rules.bbnorm.output.rev_norm
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit/final.contigs.fa",
        #touch("data/omics/{sample_type}/{sample}/assembly/megahit/.done")
    params:
        assembly_dir = "data/omics/{sample_type}/{sample}/assembly/megahit"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/megahit/{sample_type}_{sample}.log"
    benchmark: "benchmarks/megahit/{sample_type}_{sample}.txt"
    threads: 24
    resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        rm -r {params.assembly_dir} # for re-running, megahit doesn't overwrite automatically
        megahit -t {threads} --presets meta-sensitive -m 0.5 -1 {input.fwd_reads} -2 {input.rev_reads} -o {params.assembly_dir} > {log}
        """

rule assemble_megahit_noNORM:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.fa",
        #touch("data/omics/{sample_type}/{sample}/assembly/megahit/.done")
    params:
        assembly_dir = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/megahit_noNORM/{sample_type}_{sample}.log"
    benchmark: "benchmarks/megahit_noNORM/{sample_type}_{sample}.txt"
    threads: 24
    resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 150000
    shell:
        """
        rm -r {params.assembly_dir} # for re-running, megahit doesn't overwrite automatically
        megahit -t {threads} --presets meta-sensitive -m 0.5 -1 {input.fwd_reads} -2 {input.rev_reads} -o {params.assembly_dir} > {log}
        """


rule rename_contigs:
    input: 
        script = ancient("<code>/rename_contigs.R"),
        #assembly_dir = "data/omics/{sample_type}/{sample}/assembly/megahit",
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.fa",
        #assembly_done = "data/omics/{sample_type}/{sample}/assembly/megahit/.done"
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
        contig_info = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/contigs_info.tsv"
        #done = touch("data/omics/{sample_type}/{sample}/assembly/megahit/.contigs_renamed")
    container: "docker://eandersk/r_microbiome"
    resources: time_min=200, mem_mb = 50000
    shell:
        """
        pwd
        
        {input.script} \
            -i {input.contigs} \
            -o {output.contigs} \
            -s {output.contig_info} \
            -p {wildcards.sample}
        """

rule quast_megahit:
    input:
        megahit_contigs = rules.rename_contigs.output.contigs
    output:
        report = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/quast/report.tsv"
    params:
        out_dir = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/quast"
    log: "logs/assembly/quast_megahit/{sample_type}_{sample}.log"
    benchmark:
        "benchmarks/assembly/quast_megahit/{sample_type}_{sample}.txt"
    conda:
        "config/conda_yaml/quast.yaml"
    resources:
        mem_mb = 20000
    shell:
        """
        quast.py {input.megahit_contigs} -o {params.out_dir} 2>&1 | tee {log}
        """

# rule concat_reads_for_COassembly:
#     input:
#         fwd_reads = expand(rules.remove_contaminants_fastp.output.decon_fwd, sample = jgi_samples, sample_type = "metagenomes"),
#         rev_reads = expand(rules.remove_contaminants_fastp.output.decon_rev, sample = jgi_samples, sample_type = "metagenomes")
#     output:
#         concat_fwd = temp("tmp/fwd_concat.fastq"),
#         concat_rev = temp("tmp/rev_concat.fastq")
#     resources: time_min=20000, mem_mb = 4000
#     shell:
#         """
#         zcat {input.fwd_reads} > {output.concat_fwd}
#         zcat {input.rev_reads} > {output.concat_rev}
#         """

rule COassemble_megahit:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM_coassembly/final.contigs.fa",
        #touch("data/omics/{sample_type}/{sample}/assembly/megahit/.done")
    params:
        assembly_dir = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM_coassembly"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/megahit/{sample_type}_{sample}_coassembly.log"
    benchmark: "benchmarks/megahit/{sample_type}_{sample}_coassembly.txt"
    threads: 32  # 92/32
    #resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 150000
    resources: time_min=20000, mem_mb = lambda wildcards, attempt: attempt * 1200000, partition = "largemem"
    shell:
        """
        rm -rf {params.assembly_dir} # for re-running, megahit doesn't overwrite automatically
        megahit \
            -t {threads} \
            --min-count 2 \
            --k-list 31,37,47,57,67,77,87,99 \
            -m $(({resources.mem_mb} * 1000000)) \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            -o {params.assembly_dir} > {log}
        """

rule merge_assemblies:
    input:
        metaspades_contigs = rules.assemble_metaspades.output.contigs,
        megahit_contigs = rules.rename_contigs.output.contigs,
        merge_contigs_script = "<code>/Strain-Level_Metagenome_Analysis/Merge_Contigs.pl"
    output:
        concat_contigs = "data/omics/metagenomes/{sample}/assembly/contigs_concat.fa",
        dedup1 = "data/omics/metagenomes/{sample}/assembly/{sample}_dedup1.fa",
        dedup2 = "data/omics/metagenomes/{sample}/assembly/{sample}_dedup2.fa",
        dedup3 = "data/omics/metagenomes/{sample}/assembly/{sample}_dedup3.fa",
        dedup4 = "data/omics/metagenomes/{sample}/assembly/{sample}_dedup4.fa",
        dedup4_dot = "data/omics/metagenomes/{sample}/assembly/{sample}_graph4.dot",
        dedup5 = "data/omics/metagenomes/{sample}/assembly/{sample}_MERGED_CONTIGS.fa",
        dedup6 = "data/omics/metagenomes/{sample}/assembly/{sample}_MCDD.fa"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/merge/{sample}_merge_assemblies.log"
    benchmark: "benchmarks/assembly/merge/{sample}.txt"
    threads: 8
    resources: time_min=7200, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        cat {input.metaspades_contigs} {input.megahit_contigs} > {output.concat_contigs}
        dedupe.sh -da -Xmx{resources.mem_mb}m -eoom in={output.concat_contigs} out={output.dedup1} tuc mid=99 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 overwrite=t t={threads} 2>&1 | tee {log}
        dedupe.sh -da -Xmx{resources.mem_mb}m -eoom in={output.dedup1} out={output.dedup2} tuc mid=99 minscaf=200 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t t={threads} 2>&1 | tee -a {log}
        dedupe.sh -da -Xmx{resources.mem_mb}m -eoom in={output.dedup2} out={output.dedup3} tuc mid=99 minscaf=200 rnc=t ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t t={threads} 2>&1 | tee -a {log}
        dedupe.sh -da -Xmx{resources.mem_mb}m -eoom in={output.dedup3} out={output.dedup4} tuc mid=99 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t dot={output.dedup4_dot} t={threads} 2>&1 | tee -a {log}
        perl {input.merge_contigs_script} data/omics/metagenomes/{wildcards.sample}/assembly/{wildcards.sample} 99 2>&1 | tee -a {log}
        dedupe.sh -da -Xmx{resources.mem_mb}m -eoom in={output.dedup5} out={output.dedup6} t={threads} tuc mid=99 minscaf=200 overwrite=f 2>&1 | tee -a {log}
        """

rule get_MEC:
    output: 
        mec_dir = directory("<code>/MEC"),
        mec_script = "<code>/MEC/src/mec.py"
    shell:
        """
        rm -rf {output.mec_dir}
        cd "$BASE/code"
        git clone https://github.com/bioinfomaticsCSU/MEC.git
        chmod +x {output.mec_script}"
        """

rule correct_contigs:
    input:
        assembly = rules.merge_assemblies.output.dedup6,
        fwd_reads = rules.remove_contaminants.output.cleaned_fwd,
        rev_reads = rules.remove_contaminants.output.cleaned_rev,
        mec_script = "<code>/MEC/src/mec.py"
    output:
        read_mapping = temp("data/omics/metagenomes/{sample}/assembly/{sample}_cleaned_reads_unsorted.sam"),
        read_mapping_sorted = temp("data/omics/metagenomes/{sample}/assembly/{sample}_cleaned_reads.bam")
    params:
        assembly_dir = "data/omics/metagenomes/{sample}/assembly"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/assembly/correct_contigs/{sample}_correct_contigs.log"
    benchmark: "benchmarks/assembly/correct_contigs/{sample}.txt"
    threads: 4
    resources: mem_mb = lambda wildcards, attempt: attempt * 100000, time_min = 2880
    shell:
        """ 
        use_mem=$(({resources.mem_mb} - 4000)) # bbmap uses more memory than it's told
        mem_per_thread=$(( ({resources.mem_mb} - 2000) / {threads}))

        #ALIGN READS TO CONTIGS
        bbmap.sh -da -Xmx${{use_mem}}m -eoom ref={input.assembly} path={params.assembly_dir} t={threads} ambig=random cigar=f maxindel=100 pairlen=600 idfilter=0.999 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1={input.fwd_reads} in2={input.rev_reads} out={output.read_mapping} 2>&1 | tee {log}
        samtools view -bShu {output.read_mapping} | samtools sort -m ${{mem_per_thread}}M -@ {threads} -o {output.read_mapping_sorted} 2>&1 | tee -a {log}
        samtools index {output.read_mapping_sorted} 2>&1 | tee -a {log}
        """

rule MEC:
    input:
        assembly = rules.merge_assemblies.output.dedup6,
        read_mapping_sorted = rules.correct_contigs.output.read_mapping_sorted,
        mec_script = rules.get_MEC.output.mec_script
    output:        
        corrected_assembly = "data/omics/metagenomes/{sample}/assembly/{sample}_merged_and_corrected_assembly.fa"
    conda: "config/conda_yaml/mec.yaml"
    log: "logs/assembly/MEC/{sample}.log"
    benchmark: "benchmarks/assembly/MEC/{sample}.txt"
    resources: mem_mb = lambda wildcards, attempt: attempt * 40000, time_min = 2880
    shell:
        """
        python {input.mec_script} \
            -bam {input.read_mapping_sorted} \
            -i {input.assembly} \
            -o {output.corrected_assembly} 2>&1 | tee {log}
        """

rule quast:
    input:
        combined_contigs = rules.MEC.output.corrected_assembly,
        metaspades_contigs = rules.assemble_metaspades.output.contigs,
        megahit_contigs = rules.rename_contigs.output.contigs
    output: directory("data/omics/metagenomes/{sample}/assembly/quast")
    log: "logs/assembly/quast/{sample}.log"
    benchmark:
        "benchmarks/assembly/quast/{sample}.txt"
    conda:
        "config/conda_yaml/quast.yaml"
    resources:
        mem_mb = 20000
    shell:
        """
        quast.py {input.combined_contigs} {input.metaspades_contigs} {input.megahit_contigs} -o {output} 2>&1 | tee {log}
        """

rule prodigal:
    input:
        assembly = rules.rename_contigs.output.contigs
    output:
        proteins = "data/omics/{sample_type}/{sample}/proteins/{sample}_PROTEINS.faa",
        genes = "data/omics/{sample_type}/{sample}/genes/{sample}_GENES.fna",
        gbk = "data/omics/{sample_type}/{sample}/genes/{sample}_GENES.gbk"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/prodigal/{sample_type}-{sample}.log"
    benchmark: "benchmarks/prodigal/{sample_type}-{sample}.txt"
    resources: mem_mb = lambda wildcards, attempt: attempt * 16000, time_min = 2880
    shell:
        """
        prodigal \
            -p meta \
            -i {input.assembly} \
            -a {output.proteins} \
            -o {output.gbk} \
            -d {output.genes} 2>&1 | tee {log}
        """

rule prodigal_metaT:
    input:
        assembly = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/contigs.renamed.fasta"
    output:
        proteins = "data/omics/metatranscriptomes/{sample}/proteins/{sample}_PROTEINS.faa",
        genes = "data/omics/metatranscriptomes/{sample}/genes/{sample}_GENES.fna",
        gbk = "data/omics/metatranscriptomes/{sample}/genes/{sample}_GENES.gbk"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/prodigal_metaT/{sample}.log"
    benchmark: "benchmarks/prodigal_metaT/{sample}.txt"
    resources: mem_mb = lambda wildcards, attempt: attempt * 16000, time_min = 2880
    shell:
        """
        prodigal \
            -p meta \
            -i {input.assembly} \
            -a {output.proteins} \
            -o {output.gbk} \
            -d {output.genes} 2>&1 | tee {log}
        """

rule bakta_proteins:
    input:
        proteins = "data/omics/{sample_type}/{sample}/proteins/{sample}_PROTEINS.faa"
    output:
        dir = directory("data/omics/{sample_type}/{sample}/proteins/bakta")
    params:
        db = "data/reference/bakta/db6"
    conda: "config/conda_yaml/bakta.yaml"
    log: "logs/bakta_proteins/{sample_type}-{sample}.txt"
    benchmark: "benchmarks/bakta_proteins/{sample_type}-{sample}.tsv"
    threads: 8
    resources: mem_mb=64000, time_min=5000, 
    shell:
        """
        bakta_proteins --db {params.db} \
            --output {output.dir} \
            --threads {threads} \
            {input.proteins} > {log} 2>&1
        """

ruleorder: prodigal_metaT > prodigal

rule calc_gene_abundance:
    input:
        genes = rules.prodigal.output.genes,
        proteins = rules.prodigal.output.proteins,
        assembly = rules.rename_contigs.output.contigs,
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev
    output:
        reads_vs_genes_rpkm = "data/omics/{sample_type}/{sample}/genes/{sample}_READSvsGENES.rpkm",
        reads_vs_contigs_rpkm = "data/omics/{sample_type}/{sample}/assembly/{sample}_READSvsCONTIGS.rpkm",
        reads_vs_assembly_sam_gz = "data/omics/{sample_type}/{sample}/assembly/{sample}_READSvsCONTIGS.sam.gz"
    params:
        reads_vs_assembly_sam = "data/omics/{sample_type}/{sample}/assembly/{sample}_READSvsCONTIGS.sam"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/calc_gene_abundance/{sample_type}-{sample}.log"
    benchmark: "benchmarks/calc_gene_abundance/{sample_type}-{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 64000, time_min = 2880
    shell:
        """
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1={input.fwd_reads} in2={input.rev_reads} path=$(dirname {input.genes}) ref={input.genes} rpkm={output.reads_vs_genes_rpkm} 2>&1 | tee -a {log}
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1={input.fwd_reads} in2={input.rev_reads} path=$(dirname {input.assembly}) ref={input.assembly} rpkm={output.reads_vs_contigs_rpkm} 32bit=t outm={params.reads_vs_assembly_sam} 2>&1 | tee -a {log}
        pigz -9 -p {threads} {params.reads_vs_assembly_sam}
        """

rule calc_gene_abundance_metaT:
    input:
        genes = "data/omics/metatranscriptomes/{sample}/genes/{sample}_GENES.fna",
        proteins = "data/omics/metatranscriptomes/{sample}/proteins/{sample}_PROTEINS.faa",
        assembly = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/contigs.renamed.fasta",
        fwd_reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    output:
        reads_vs_genes_rpkm = "data/omics/metatranscriptomes/{sample}/genes/{sample}_READSvsGENES.rpkm",
        reads_vs_contigs_rpkm = "data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.rpkm",
        reads_vs_assembly_sam_gz = "data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.sam.gz"
    params:
        reads_vs_assembly_sam = "data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.sam"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/calc_gene_abundance_metaT/{sample}.log"
    benchmark: "benchmarks/calc_gene_abundance_metaT/{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 64000, time_min = 2880
    shell:
        """
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1={input.fwd_reads} in2={input.rev_reads} path=$(dirname {input.genes}) ref={input.genes} rpkm={output.reads_vs_genes_rpkm} 2>&1 | tee -a {log}
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1={input.fwd_reads} in2={input.rev_reads} path=$(dirname {input.assembly}) ref={input.assembly} rpkm={output.reads_vs_contigs_rpkm} 32bit=t outm={params.reads_vs_assembly_sam} 2>&1 | tee -a {log}
        pigz -9 -p {threads} {params.reads_vs_assembly_sam}
        """
    
ruleorder: calc_gene_abundance_metaT > calc_gene_abundance

# Single-end twin of calc_gene_abundance_metaT (pairlen only applies to pairs,
# so it's dropped)
rule calc_gene_abundance_metaT_single:
    input:
        single_end = single_end_gate,
        genes = "data/omics/metatranscriptomes/{sample}/genes/{sample}_GENES.fna",
        proteins = "data/omics/metatranscriptomes/{sample}/proteins/{sample}_PROTEINS.faa",
        assembly = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/contigs.renamed.fasta",
        reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_single_reads_fastp.fastq.gz"
    output:
        reads_vs_genes_rpkm = "data/omics/metatranscriptomes/{sample}/genes/{sample}_READSvsGENES.rpkm",
        reads_vs_contigs_rpkm = "data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.rpkm",
        reads_vs_assembly_sam_gz = temp("data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.sam.gz") # nothing downstream uses it
    params:
        reads_vs_assembly_sam = "data/omics/metatranscriptomes/{sample}/assembly/{sample}_READSvsCONTIGS.sam"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/calc_gene_abundance_metaT/{sample}.log"
    benchmark: "benchmarks/calc_gene_abundance_metaT/{sample}.txt"
    threads: 24
    resources: mem_mb = lambda wildcards, attempt: attempt * 64000, time_min = 2880
    shell:
        """
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 minid=0.999 idtag=t printunmappedcount=t overwrite=t in={input.reads} path=$(dirname {input.genes}) ref={input.genes} rpkm={output.reads_vs_genes_rpkm} 2>&1 | tee -a {log}
        bbmap.sh t={threads} ambig=random cigar=f maxindel=100 minid=0.999 idtag=t printunmappedcount=t overwrite=t in={input.reads} path=$(dirname {input.assembly}) ref={input.assembly} rpkm={output.reads_vs_contigs_rpkm} 32bit=t outm={params.reads_vs_assembly_sam} 2>&1 | tee -a {log}
        pigz -9 -p {threads} {params.reads_vs_assembly_sam}
        """

ruleorder: calc_gene_abundance_metaT_single > calc_gene_abundance_metaT > calc_gene_abundance

# rule download_uniref:
#     output: 
#         uniref100="data/reference/uniref/uniref100.fasta.gz"
#     #conda: "config/conda_yaml/main.yaml"
#     log: "logs/make_diamond_uniref_db/download_uniref.log"
#     resources: mem_mb=1000
#     shell:
#         """
#         #cd data/reference/uniref
#         #wget -N https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref100/uniref100.fasta.gz
        
#         #mkdir data/reference/uniref
#         cp data/reference/uniref100.fasta.gz data/reference/uniref/
#         """

rule make_diamond_uniref_db:
    input: 
        uniref100="data/reference/uniref/uniref100.fasta.gz"
    output: 
        uniref100_diamond="data/reference/uniref/uniref100.dmnd"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/make_diamond_uniref_db/make_diamond_uniref_db.log"
    benchmark: "benchmarks/make_diamond_uniref_db/make_diamond_uniref_db.txt"
    threads: 32
    resources: mem_mb=150000, time_min = 2880
    shell:
        """
        diamond makedb --threads {threads} --in {input.uniref100} -d data/reference/uniref/uniref100 2>&1 | tee {log}
        """

rule align_to_uniref:
    input:
        diamond_db = rules.make_diamond_uniref_db.output.uniref100_diamond,
        genes = rules.prodigal.output.genes
    output:
        gene_uniref_alignment = "data/omics/{sample_type}/{sample}/{sample}_GENES.m8"
    params:
        "--top 0.5 --query-cover 50 --strand both -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp"
    conda: "config/conda_yaml/main.yaml"
    log: "logs/align_to_uniref/{sample_type}-{sample}_align_to_uniref.log"
    benchmark: "benchmarks/align_to_uniref/{sample_type}-{sample}_align_to_uniref.txt"
    threads: 32
    resources: time_min = 2880, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        diamond blastx \
            -d {input.diamond_db} \
            -q {input.genes} \
            --threads {threads} \
            -o {output.gene_uniref_alignment} \
            {params} 2>&1 | tee {log}
        """

rule align_to_uniref_mmseqs2:
    input:
        genes = rules.prodigal.output.genes
    output:
        gene_uniref_alignment = "data/omics/{sample_type}/{sample}/{sample}_GENES_mmseqs.m8"
    params:
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/gene_map_to_uniref/{sample}",
        tmp_dir = "/tmp/kiledal/mmseqs2_genes/{sample}",
        sensitivity="--sensitivity 6",  # Sensitivity setting for MMseqs2
        filter="--min-seq-id 0.5 -c 0.5 --cov-mode 0", # Adjust sequence identity and coverage mode
        format="--format-output 'query,qlen,target,tlen,qstart,qend,tstart,tend,evalue,pident,mismatch,alnlen,gapopen,qcov,tcov'"
    conda:  "config/conda_yaml/mmseqs.yaml"
    log: "logs/align_to_uniref_mmseqs2/{sample_type}-{sample}_align_to_uniref.log"
    benchmark: "benchmarks/align_to_uniref_mmseqs2/{sample_type}-{sample}_align_to_uniref.txt"
    threads: 32
    resources: time_min = 2880, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        mmseqs easy-search \
            {input.genes} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            {params.sensitivity} \
            {params.filter} \
            {params.format} \
            --threads {threads} \
            --split-memory-limit 100G \
            2>&1 | tee {log}
        """
        
rule contig_abund:
    input:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
        f_seq = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output: 
        coverage_full = "data/omics/{sample_type}/{sample}/{sample}_contig_abund.tsv"
    params:
        tmpdir = "tmp/coverm_contig_abund/{sample}"
    conda: "config/conda_yaml/coverm.yaml"
    log: "logs/contig_abund/{sample}-{sample_type}.log"
    benchmark: "benchmarks/contig_abund/{sample}-{sample_type}.txt"
    threads: 24
    resources: mem_mb=120000, time_min=2880  # standard assemblies
    # resources: mem_mb=1000000, time_min=2880, partition = "largemem"  # coassembly
    shell:
        """
        export TMPDIR={params.tmpdir}
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/coverm_contig_abund/{wildcards.sample}
        mkdir -p $TMPDIR

        # Link reads w/ naming convention prefered by coverM
        fwd_reads=$(dirname {input.f_seq})/{wildcards.sample}_R1.fq.gz
        rev_reads=$(dirname {input.r_seq})/{wildcards.sample}_R2.fq.gz
        ln {input.f_seq} $fwd_reads
        ln {input.r_seq} $rev_reads

        coverm contig \
            -c $fwd_reads $rev_reads \
            -r {input.contigs} \
            -t {threads} \
            -m mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-format sparse \
            --output-file {output.coverage_full} 2>&1 | tee {log}

        rm -r $TMPDIR $fwd_reads $rev_reads 
        """

rule contig_abund_metaT:
    input:
        contigs = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/contigs.renamed.fasta",
        f_seq = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    output:
        coverage_full = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/{sample}_contig_abund.tsv"
    params:
        tmpdir = "tmp/coverm_contig_abund/{sample}"
    conda: "config/conda_yaml/coverm.yaml"
    log: "logs/contig_abund_metaT/{sample}.log"
    benchmark: "benchmarks/contig_abund_metaT/{sample}.txt"
    threads: 24
    resources: mem_mb=120000, time_min=2880  # standard assemblies
    # resources: mem_mb=1000000, time_min=2880, partition = "largemem"  # coassembly
    shell:
        """
        export TMPDIR={params.tmpdir}
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/coverm_contig_abund/{wildcards.sample}
        mkdir -p $TMPDIR

        # Link reads w/ naming convention prefered by coverM
        fwd_reads=$(dirname {input.f_seq})/{wildcards.sample}_R1.fq.gz
        rev_reads=$(dirname {input.r_seq})/{wildcards.sample}_R2.fq.gz
        ln {input.f_seq} $fwd_reads
        ln {input.r_seq} $rev_reads

        coverm contig \
            -c $fwd_reads $rev_reads \
            -r {input.contigs} \
            -t {threads} \
            -m mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-format sparse \
            --output-file {output.coverage_full} 2>&1 | tee {log}

        rm -r $TMPDIR $fwd_reads $rev_reads 
        """

# Single-end twin of contig_abund_metaT (coverm --single)
rule contig_abund_metaT_single:
    input:
        single_end = single_end_gate,
        contigs = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/contigs.renamed.fasta",
        reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_single_reads_fastp.fastq.gz"
    output:
        coverage_full = "data/omics/metatranscriptomes/{sample}/assembly/RNAspades/{sample}_contig_abund.tsv"
    params:
        tmpdir = "tmp/coverm_contig_abund/{sample}"
    conda: "config/conda_yaml/coverm.yaml"
    log: "logs/contig_abund_metaT/{sample}.log"
    benchmark: "benchmarks/contig_abund_metaT/{sample}.txt"
    threads: 24
    resources: mem_mb=120000, time_min=2880  # standard assemblies
    shell:
        """
        export TMPDIR={params.tmpdir}
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/coverm_contig_abund/{wildcards.sample}
        mkdir -p $TMPDIR

        # Link reads w/ naming convention prefered by coverM
        reads=$(dirname {input.reads})/{wildcards.sample}.fq.gz
        ln {input.reads} $reads

        coverm contig \
            --single $reads \
            -r {input.contigs} \
            -t {threads} \
            -m mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-format sparse \
            --output-file {output.coverage_full} 2>&1 | tee {log}

        rm -r $TMPDIR $reads
        """

ruleorder: contig_abund_metaT_single > contig_abund_metaT


# Inspect Kraken2 databases, nescessary to produce nicely formatted taxonomy files for downstream analysis
rule kraken_inspect:
    input:
        db = ancient("data/reference/kraken_databases/{database}")
    output: 
        inspect_file = "data/reference/kraken_databases/{database}/inspect.txt"
    conda: "config/conda_yaml/kraken.yaml"
    resources: mem_mb=250000, time_min=5440, mem_gb = 250
    shell:
        """
        kraken2-inspect --db {input.db} > {output.inspect_file}
        """

rule add_lineage_to_inspect_gtdb:
    input:
        db = ancient("data/reference/kraken_databases/gtdb_r202"),
        inspect_file = "data/reference/kraken_databases/gtdb_r202/inspect.txt"
    output: 
        inspect_w_lineage = "data/reference/kraken_databases/gtdb_r202/inspect_w_lineage.txt"
    conda: "config/conda_yaml/taxonkit.yaml"
    resources: mem_mb=250000, time_min=5440, mem_gb = 250
    shell:
        """
        taxonkit lineage \
            {input.inspect_file} \
            --data-dir {input.db}/taxonomy \
            -i 5 \
            -o {output.inspect_w_lineage} 2>&1 | tee {log}
        """

rule add_lineage_to_inspect_refseq:
    input:
        db = ancient("data/reference/kraken_databases/refseq"),
        inspect_file = "data/reference/kraken_databases/refseq/inspect.txt"
    output: 
        inspect_w_lineage_unformatted = temp("data/reference/kraken_databases/refseq/unformatted_inspect_w_lineage.txt"),
        inspect_w_lineage = "data/reference/kraken_databases/refseq/inspect_w_lineage.txt"
    conda: "config/conda_yaml/taxonkit.yaml"
    resources: mem_mb=250000, time_min=5440, mem_gb = 250
    shell:
        """
        taxonkit lineage \
            {input.inspect_file} \
            --data-dir {input.db}/taxonomy \
            -i 5 \
            -o {output.inspect_w_lineage_unformatted} 2>&1 | tee {log}

        taxonkit reformat \
            {output.inspect_w_lineage_unformatted} \
            -i 7 \
            -P \
            -o {output.inspect_w_lineage} 2>&1 | tee -a {log}
        """


rule kraken_database_tax_merge:
    input:
        script = "<code>/merge_kraken_tax.R",
        gtdb_tax_info = rules.add_lineage_to_inspect_gtdb.output.inspect_w_lineage,
        refseq_tax_info = rules.add_lineage_to_inspect_refseq.output.inspect_w_lineage
    output:
        combined_tax_info = "data/reference/kraken_tax_info_merged.tsv"
    resources: mem_mb=4000, time_min=60
    container: "docker://eandersk/r_microbiome"
    shell:
        """
        {input.script} -g {input.gtdb_tax_info} -r {input.refseq_tax_info} -o {output.combined_tax_info}
        """



# Run kraken2 with KrakenUniq like functionality to screen for higher confidence results
# First runs with a GTDB database to annotate bacterial and archaeal reads
rule kraken2_gtdb_w_uniq:
    input:
        f_seq = rules.remove_contaminants.output.cleaned_fwd,
        r_seq = rules.remove_contaminants.output.cleaned_rev,
        # f_seq = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        # r_seq = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        db = "data/reference/kraken_databases/gtdb_r202",
        kreport2mpa = "<code>/kreport2mpa.py"
    output:
        report = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_report.txt",
        out = temp("data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_out.txt"),
        bracken = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_bracken.txt",
        bracken_report = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_brackenReport.txt",
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_brackenMpa.txt",
        unclass_f = temp("data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_unclassified_1.fasta"),
        unclass_r = temp("data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_unclassified_2.fasta"),
        bracken_input = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_for_bracken.txt"
    params:
        uniq_minimizer_threshold = 150,
        unclass_out = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_unclassified#.fasta"
    conda: "config/conda_yaml/kraken.yaml"
    log: "logs/kraken2_gtdb_w_uniq/{sample_type}-{sample}.log"
    benchmark: "benchmarks/kraken2_gtdb_w_uniq/{sample_type}-{sample}.txt"
    threads: 16
    resources: mem_mb=250000, time_min=1440, mem_gb = 250, partition = "largemem"
    shell:
        """
        kraken2 \
            --threads {threads} \
            --report-minimizer-data \
            --report {output.report} \
            --output {output.out} \
            --db {input.db} \
            --minimum-hit-groups 3 \
            --unclassified-out {params.unclass_out} \
            --paired {input.f_seq} {input.r_seq} 2>&1 | tee {log}

        echo "Kraken complete, filtering..." | tee -a {log}

        awk '{{ if($5 >= {params.uniq_minimizer_threshold}) {{ print }}}}' {output.report} | cut --complement -f4,5 > {output.bracken_input}

        echo "Filtering complete, running bracken..." | tee -a {log}

        bracken -d {input.db} -i {output.bracken_input} -o {output.bracken} -w {output.bracken_report} 2>&1 | tee -a {log}

        {input.kreport2mpa} -r {output.bracken_report} -o {output.bracken_mpa} --percentages 2>&1 | tee -a {log}

        echo "Bracken complete. Quitting." | tee -a {log}
        """

# Any reads not annotated with the GTDB database are then annotated with a RefSeq database
rule kraken2_refseq_w_uniq: ##Run kraken2
    input:
        f_seq = rules.kraken2_gtdb_w_uniq.output.unclass_f,
        r_seq = rules.kraken2_gtdb_w_uniq.output.unclass_r,
        db = "data/reference/kraken_databases/refseq",
        kreport2mpa = "<code>/kreport2mpa.py"
    output:
        report = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_report.txt",
        out = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_out.txt",
        bracken = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_bracken.txt",
        bracken_report = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_brackenReport.txt",
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_brackenMpa.txt",
        bracken_input = "data/omics/{sample_type}/{sample}/kraken/refseq_{sample}_for_bracken.txt"
    params:
        uniq_minimizer_threshold = 150
    conda: "config/conda_yaml/kraken.yaml"
    log: "logs/kraken2_refseq_w_uniq/{sample_type}-{sample}.log"
    benchmark: "benchmarks/kraken2_refseq_w_uniq/{sample_type}-{sample}.txt"
    threads: 16
    resources: mem_mb=250000, time_min=1440, mem_gb = 250, partition = "largemem"
    shell:
        """
        kraken2 \
            --threads {threads} \
            --report-minimizer-data \
            --report {output.report} \
            --output {output.out} \
            --db {input.db} \
            --minimum-hit-groups 3 \
            --paired {input.f_seq} {input.r_seq} 2>&1 | tee {log}

        awk '{{ if($5 >= {params.uniq_minimizer_threshold}) {{ print }}}}' {output.report} | cut --complement -f4,5 > {output.bracken_input}

        bracken -d {input.db} -i {output.bracken_input} -o {output.bracken} -w {output.bracken_report}

        {input.kreport2mpa} -r {output.bracken_report} -o {output.bracken_mpa} --percentages
        """


# Combine the kraken annotations and produce count table
# rule kraken_summarize:
#     input:
#         script = "<code>/merge_bracken.R",
#         kraken_results = expand("data/omics/metagenomes/{sample}/kraken/{database}_{sample}_bracken.txt", database = ["refseq","gtdb"], sample = metaG_samples),
#         combined_tax_info = rules.kraken_database_tax_merge.output.combined_tax_info
#     output:
#         counts = "data/sample_data/bracken_counts.tsv",
#         rel_abund = "data/sample_data/bracken_rel_abund.tsv"
#     resources: mem_mb=5000, time_min=60
#     container: "docker://eandersk/r_microbiome"
#     shell:
#         """
#         {input.script} --taxonomy={input.combined_tax_info} --counts-out={output.counts} --rel-out={output.rel_abund}
#         """


#####################
### FASTP Kraken ####
#####################

rule kraken2_load_gtdb_DB:
    input:
        db = "data/reference/kraken_databases/gtdb_r202"
    output:
        #db = service("/dev/shm/gtdb_r202"),
        db = temp(directory("/dev/shm/gtdb_r202")),
        #loaded = service("/tmp/gtdb_copied")
        #temp(directory("/dev/shm/gtdb_r202"))
    resources: mem_mb=250000, time_min=1440, mem_gb = 250, partition = "largemem"
    shell:
        """
        mkdir {output.db}
        cp -r {input.db} /dev/shm/
        touch /tmp/gtdb_copied
        """

rule kraken2_gtdb_w_uniq_fastp:
    input:
        f_seq = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        # f_seq = "data/omics/{sample_type}/{sample}/reads/raw_fwd_reads.fastq.gz",
        # r_seq = "data/omics/{sample_type}/{sample}/reads/raw_rev_reads.fastq.gz",
        db = ancient(rules.kraken2_load_gtdb_DB.output.db),
        #db_loaded = rules.kraken2_load_gtdb_DB.output.loaded,
        kreport2mpa = "<code>/kreport2mpa.py"
    output:
        report = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_report.txt",
        bracken = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_bracken.txt",
        bracken_report = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_brackenReport.txt",
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_brackenMpa.txt",
        unclass_f = temp("data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_unclassified_1.fasta"),
        unclass_r = temp("data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_unclassified_2.fasta"),
        bracken_input = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_for_bracken.txt"
    params:
        uniq_minimizer_threshold = 150,
        unclass_out = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_unclassified#.fasta",
        out = temp("data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_out.txt"),
    conda: "config/conda_yaml/kraken.yaml"
    benchmark: "benchmarks/kraken2_gtdb_w_uniq_fastp/{sample_type}-{sample}.txt"
    threads: 16
    resources: mem_mb=25000, time_min=1440, mem_gb = 250, partition = "largemem"
    shell:
        """
        kraken2 \
            --threads {threads} \
            --memory-mapping \
            --report-minimizer-data \
            --report {output.report} \
            --output {params.out} \
            --db {input.db} \
            --minimum-hit-groups 3 \
            --unclassified-out {params.unclass_out} \
            --paired {input.f_seq} {input.r_seq}

        echo "Kraken complete, filtering..."

        awk '{{ if($5 >= {params.uniq_minimizer_threshold}) {{ print }}}}' {output.report} | cut --complement -f4,5 > {output.bracken_input}

        echo "Filtering complete, running bracken..."

        bracken -d {input.db} -i {output.bracken_input} -o {output.bracken} -w {output.bracken_report}

        {input.kreport2mpa} -r {output.bracken_report} -o {output.bracken_mpa} --percentages

        echo "Bracken complete. Quitting."
        """

rule kraken2_load_refseq_DB:
    input:
        db = "data/reference/kraken_databases/refseq"
    output:
        #db = service("/dev/shm/refseq"),
        db = temp(directory("/dev/shm/refseq")),
        #loaded = service("/tmp/refseq_copied")
        #temp(directory("/dev/shm/refseq"))
    resources: mem_mb=250000, time_min=1440, mem_gb = 250, partition = "largemem"
    shell:
        """
        mkdir {output.db}
        cp -r {input.db} /dev/shm/
        touch /tmp/refseq_copied
        """

# Any reads not annotated with the GTDB database are then annotated with a RefSeq database
rule kraken2_refseq_w_uniq_fastp: ##Run kraken2
    input:
        f_seq = rules.kraken2_gtdb_w_uniq_fastp.output.unclass_f,
        r_seq = rules.kraken2_gtdb_w_uniq_fastp.output.unclass_r,
        db = ancient(rules.kraken2_load_refseq_DB.output.db),
        #db_loaded = rules.kraken2_load_refseq_DB.output.loaded,
        kreport2mpa = "<code>/kreport2mpa.py"
    output:
        report = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_report.txt",
        out = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_out.txt",
        bracken = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_bracken.txt",
        bracken_report = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_brackenReport.txt",
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_brackenMpa.txt",
        bracken_input = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_for_bracken.txt"
    params:
        uniq_minimizer_threshold = 150
    benchmark: "benchmarks/kraken2_refseq_w_uniq_fastp/{sample_type}-{sample}.txt"
    conda: "config/conda_yaml/kraken.yaml"
    threads: 16
    resources: mem_mb=25000, time_min=1440, mem_gb = 250, partition = "largemem"
    priority: 2
    shell:
        """
        kraken2 \
            --threads {threads} \
            --memory-mapping \
            --report-minimizer-data \
            --report {output.report} \
            --output {output.out} \
            --db {input.db} \
            --minimum-hit-groups 3 \
            --paired {input.f_seq} {input.r_seq}

        awk '{{ if($5 >= {params.uniq_minimizer_threshold}) {{ print }}}}' {output.report} | cut --complement -f4,5 > {output.bracken_input}

        bracken -d {input.db} -i {output.bracken_input} -o {output.bracken} -w {output.bracken_report}

        {input.kreport2mpa} -r {output.bracken_report} -o {output.bracken_mpa} --percentages
        """


rule bracken_metacodeR:
        input:
            script = "<code>/plot_metacoder_single_sample.R",
            bracken_refseq = "data/omics/{sample_type}/{sample}/kraken_fastp/refseq_{sample}_bracken.txt",
            bracken_gtdb = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_bracken.txt",
            tax_ref = "data/reference/kraken_tax_info_merged.tsv"
        output: "data/omics/{sample_type}/{sample}/kraken_fastp/{sample}_braken_metacodeR.pdf"
        resources: mem_mb=8000, time_min=60
        container: "docker://eandersk/r_microbiome"
        priority: 3
        shell:
            """
            {input.script} \
                --abund-refseq={input.bracken_refseq} \
                --abund-gtdb={input.bracken_gtdb} \
                --sample={wildcards.sample} \
                --tax-ref={input.tax_ref} \
                --output={output}
            """

rule contig_abund_metacodeR:
        input:
            contig_abund = "data/omics/{sample_type}/{sample}/{sample}_lca_abund_summarized.tsv"
        output: "data/omics/{sample_type}/{sample}/{sample}_lca_abund_metacoder.pdf"
        resources: mem_mb=8000, time_min=60
        container: "docker://eandersk/r_microbiome"
        priority: 3
        shell:
            """
            $BASE/code/plot_contig_abund_uniref_LCA_single_sample.R \
                --abund={input.contig_abund} \
                --sample={wildcards.sample} \
                --output={output}
            """

rule reads_unirefLCA_mmseqs:
    input:
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output:
        report = "data/omics/{sample_type}/{sample}/{sample}_report"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        #unirefDB = "/home/kiledal/scratch_gdick1/mmseqs_unirefdb/mmseqs2/uniref100",
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/{sample}",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
        # tmp_dir = "/dev/shm/akiledal/mmseqs2",
        # tmp_fwd_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__rev.fastq.gz",
        #tmp_dir = "/tmp/kiledal/mmseqs2/{sample}",
        # tmp_fwd_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__rev.fastq.gz"
        #tmp_dir = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/reads_unirefLCA_mmseqs/{sample_type}-{sample}.txt"
    log: "logs/reads_unirefLCA_mmseqs/{sample_type}-{sample}.log"
    threads: 52
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        #mem_mb = 160000, time_min=20000
        #mem_mb=170000, time_min=19440  # standard for great lakes
        mem_mb=700000, time_min=19440  # geomicro
    shell:
        """
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" || "${{HOSTNAME}}" == "alpena" ]] && export TMPDIR=/scratch/$USER/mmseqs/{wildcards.sample}/tmp

        mkdir -p $TMPDIR

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        # Previous copied reads to temp space, but no longer think this is nescessary. Should be deleted.
        #cp {input.fwd_reads} {params.tmp_fwd_reads}
        #cp {input.rev_reads} {params.tmp_rev_reads}

        #mmseqs touchdb {params.unirefDB} # loads  the database into memory, only use in large memory systems / nodes
        
        nice -n 15 ionice -c 3 mmseqs \
            easy-taxonomy \
            {input.fwd_reads} {input.rev_reads} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit $((({resources.mem_mb} * 8/10) / 1024))G \
            2>&1 | tee -a {log}

            #{params.tmp_fwd_reads} {params.tmp_rev_reads} \
            # --db-load-mode 2 # this loads the database into memory, was an attempt to speed up on Great Lakes but limited memory & scratch space were limiting factors

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r {params.tmp_fwd_reads} {params.tmp_rev_reads} $TMPDIR 2>&1 | tee -a {log}
        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

rule add_lineage_to_unirefLCAtax:
    input:
        db = ancient("data/reference/ncbi_tax"),
        report = "data/omics/{sample_type}/{sample}/{sample}_report"
    output: 
        inspect_w_lineage = "data/omics/{sample_type}/{sample}/{sample}_report_w_full_lineage",
        inspect_w_7_lev_lineage = "data/omics/{sample_type}/{sample}/{sample}_report_w_standardized_lineage"
    conda: "config/conda_yaml/taxonkit.yaml"
    resources: mem_mb=10000, time_min=5440, mem_gb = 10
    log: "logs/unirefLCA_mmseqs_add_lineage/{sample_type}-{sample}.log"
    shell:
        """
        taxonkit lineage \
            {input.report} \
            --data-dir {input.db} \
            -i 5 \
            -o {output.inspect_w_lineage} 2>&1 | tee {log}

        taxonkit reformat \
            {output.inspect_w_lineage} \
            --data-dir {input.db} \
            -i 7 \
            -P \
            -o {output.inspect_w_7_lev_lineage} 2>&1 | tee -a {log}
        """
    
rule contig_unirefLCA_mmseqs:
    input:
        contigs = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa"
    output:
        report = "data/omics/{sample_type}/{sample}/{sample}_contig_report",
        lca = "data/omics/{sample_type}/{sample}/{sample}_contig_lca.tsv"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        #unirefDB = "/home/kiledal/scratch_gdick1/mmseqs_unirefdb/mmseqs2/uniref100",
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/{sample}_contig",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
        # tmp_dir = "/dev/shm/akiledal/mmseqs2",
        # tmp_fwd_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__rev.fastq.gz",
        #tmp_dir = "/tmp/kiledal/mmseqs2/{sample}_contigs",
        # tmp_fwd_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__rev.fastq.gz"
        #tmp_dir = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/contig_unirefLCA_mmseqs/{sample_type}-{sample}.txt"
    log: "logs/contig_unirefLCA_mmseqs/{sample_type}-{sample}.log"
    threads: 32
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        mem_mb = 160000, time_min=7200
        #mem_mb = 160000, time_min=500
    shell:
        """
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/mmseqs2/{wildcards.sample}_contigs
        [[ "${{HOSTNAME}}" == "alpena" ]] && export TMPDIR=/old-geomicro/kiledal-extra/mmseqs_contig/$USER/mmseqs2/{wildcards.sample}_contigs
        
        mkdir -p $TMPDIR

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #mmseqs touchdb {params.unirefDB} # loads the database into memory, only use in large memory systems / nodes

        mmseqs \
            easy-taxonomy \
            {input.contigs} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit $(echo "scale=0;({resources.mem_mb}*0.8)/1024" | bc)G \
            --db-load-mode 1 \
            2>&1 | tee -a {log}

            # --db-load-mode 2 # this loads the database into memory, was an attempt to speed up on Great Lakes but limited memory & scratch space were limiting factors

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r {params.tmp_fwd_reads} {params.tmp_rev_reads} $TMPDIR 2>&1 | tee -a {log}
        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

rule contig_gtdbLCA_mmseqs:
    input:
        contigs = "data/omics/{sample_type}/{sample}/assembly/{assembly}/final.contigs.renamed.fa"
    output:
        report = "data/omics/{sample_type}/{sample}/assembly/{assembly}_annotations/GTDB226_contigLCA/{sample}_contig_report",
        lca = "data/omics/{sample_type}/{sample}/assembly/{assembly}_annotations/GTDB226_contigLCA/{sample}_contig_lca.tsv"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        unirefDB = "data/reference/mmseqs2_GTDB226/gtdb",
        out_prefix = "data/omics/{sample_type}/{sample}/assembly/{assembly}_annotations/GTDB226_contigLCA/{sample}_contig",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/contig_gtdbLCA_mmseqs/{sample_type}-{sample}-{assembly}.txt"
    log: "logs/contig_gtdbLCA_mmseqs/{sample_type}-{sample}-{assembly}.log"
    threads: 32
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        mem_mb = 160000, time_min=7200
        #mem_mb = 160000, time_min=500
    shell:
        """
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" || "${{HOSTNAME}}" == "l-2026010501" ]] && export TMPDIR=/scratch/$USER/mmseqs2/{wildcards.sample}_contigs
        [[ "${{HOSTNAME}}" == "alpena" ]] && export TMPDIR=/old-geomicro/kiledal-extra/mmseqs_contig/$USER/mmseqs2/{wildcards.sample}_contigs
        
        mkdir -p $TMPDIR

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #mmseqs touchdb {params.unirefDB} # loads the database into memory, only use in large memory systems / nodes

        mmseqs \
            easy-taxonomy \
            {input.contigs} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit $(echo "scale=0;({resources.mem_mb}*0.8)/1024" | bc)G \
            --db-load-mode 1 \
            2>&1 | tee -a {log}

            # --db-load-mode 2 # this loads the database into memory, was an attempt to speed up on Great Lakes but limited memory & scratch space were limiting factors

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r {params.tmp_fwd_reads} {params.tmp_rev_reads} $TMPDIR 2>&1 | tee -a {log}
        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

rule tax_abund_summary_from_contigs:
    input: 
        mmseqs_report = "data/omics/{sample_type}/{sample}/{sample}_contig_report",
        script = "<code>/tax_abund_from_contigs.R",
        contig_abund = "data/omics/{sample_type}/{sample}/{sample}_contig_abund.tsv",
        lca = "data/omics/{sample_type}/{sample}/{sample}_contig_lca.tsv"
        #assembly_done = "data/omics/{sample_type}/{sample}/assembly/megahit/.done"
    output:
        abund_summary = "data/omics/{sample_type}/{sample}/{sample}_lca_abund_summarized.tsv"
    params:
        taxonkit_path = "<code>/dependencies/taxonkit",
        taxdump = "data/reference/ncbi_tax"
    benchmark: "benchmarks/tax_abund_summary_from_contigs/{sample_type}-{sample}.txt"
    container: "docker://eandersk/r_microbiome"
    threads: 24
    resources: time_min=1000, mem_mb = 150000
    priority: 2
    shell:
        """
        pwd #check that the proper working directory is being used
        
        {input.script} \
            -l {input.lca} \
            -r {input.contig_abund} \
            -o {output.abund_summary} \
            -c {threads} \
            -t {params.taxonkit_path} \
            -d {params.taxdump}
        """


find_mmseq_reports = """
for filepath in data/omics/metagenomes/*/; do
  sample=$(basename $filepath)
  if [ -f "$filepath/${sample}_report" ]; then
        echo -n $sample" "
  fi
done
"""

rule kofam_scan:
    input:
        genes = "data/omics/{sample_type}/{sample}/proteins/{sample}_PROTEINS.faa",
        profile = "data/reference/kegg/kofamscan/profiles",
        ko_list = "data/reference/kegg/kofamscan/ko_list"
    output:
        ko_annot = "data/omics/{sample_type}/{sample}/kofam_scan/{sample}_kofam_results.txt"
    conda: "config/conda_yaml/kofamscan.yaml"
    #shadow: "shallow"
    benchmark: "benchmarks/kofamscan/{sample_type}-{sample}.txt"
    log: "logs/kofamscan/{sample_type}-{sample}.log"
    threads: 24
    resources: time_min = 20000, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        exec_annotation \
            -o {output.ko_annot} \
            --format=detail-tsv \
            --cpu={threads}  \
            --profile {input.profile} \
            --tmp-dir=/tmp/{wildcards.sample}_kofamscan \
            --ko-list {input.ko_list} {input.genes} | tee {log}
        """
        

rule eggnog_sif_download:
    output:
        sif = "data/reference/singularity/eggnog-mapper-3.0.0-beta6.sif"
    log: "logs/eggnog_sif_download/eggnog-mapper-3.0.0-beta6.log"
    benchmark: "benchmarks/eggnog_sif_download/eggnog-mapper-3.0.0-beta6.txt"
    resources: cpus=1, mem_mb=4000, time_min=120, heavy_network=1
    shell:
        """
        mkdir -p data/reference/singularity logs/eggnog_sif_download
        wget -c -P data/reference/singularity https://data.cgmlab.org/eggnog-mapper/emapper-3.0/eggnog-mapper-3.0.0-beta6.sif 2>&1 | tee {log}
        """

rule eggnog_db_download:
    output:
        database_dir = directory("data/reference/eggnog")
    params:
        base_url = "https://data.cgmlab.org/eggnog-mapper/emapper-3.0/data"
    log: "logs/eggnog_db_download/eggnog-mapper-3.0.0-beta6.log"
    benchmark: "benchmarks/eggnog_db_download/eggnog-mapper-3.0.0-beta6.txt"
    resources: cpus=1, mem_mb=8000, time_min=2880, heavy_network=1
    shell:
        """
        files="eggnog.db eggnog.db.fieldpresence.bin eggnog.db.taxids.bin eggnog.taxa.db eggnog.taxa.db.traverse.pkl eggnog_proteins.dmnd go-basic.obo"
        mkdir -p {output.database_dir} logs/eggnog_db_download
        for f in $files; do
            wget -c -P {output.database_dir} {params.base_url}/$f >> {log} 2>&1 || exit 1
        done
        for f in $files; do
            if [[ ! -s {output.database_dir}/$f ]]; then
                echo "eggNOG db file missing or empty: $f" >&2
                exit 1
            fi
        done
        echo "eggNOG 7 database (emapper-3.0) complete:"
        ls -lh {output.database_dir}
        """

rule eggnog:
    input:
        proteins = "data/omics/{sample_type}/{sample}/proteins/{sample}_PROTEINS.faa",
        db = "data/reference/eggnog",
        sif = "data/reference/singularity/eggnog-mapper-3.0.0-beta6.sif"
    output:
        annotations = "data/omics/{sample_type}/{sample}/eggnog/{sample}.emapper.annotations"
    params:
        out_dir = "data/omics/{sample_type}/{sample}/eggnog"
    singularity: "data/reference/singularity/eggnog-mapper-3.0.0-beta6.sif"
    log: "logs/eggnog/{sample_type}-{sample}.log"
    benchmark: "benchmarks/eggnog/{sample_type}-{sample}.txt"
    threads: 12
    resources: time_min=2880, mem_mb = lambda wildcards, attempt: attempt * 120000
    shell:
        r"""
        # Keep temp files and the eggNOG db copy on node-local disk, off turbo (emapper defaults to the cwd): on Great Lakes the
        # job's private /tmp (node-local, cleared by SLURM); on alpena/cayman/vondamm the node's /scratch/$USER; else /tmp
        if [[ "${{SLURM_CLUSTER_NAME:-}}" == greatlakes ]]; then
            LOCAL_DIR=/tmp/$USER
        elif [[ -d /scratch/$USER ]]; then
            LOCAL_DIR=/scratch/$USER
        else
            LOCAL_DIR=/tmp/$USER
        fi
        TMP_DIR=$LOCAL_DIR/eggnog_tmp/{wildcards.sample}
        rm -rf $TMP_DIR
        mkdir -p logs/eggnog $TMP_DIR
        trap 'rm -rf "$TMP_DIR"' EXIT

        # Many jobs reading one shared 22 GB eggnog.db (SQLite) over NFS slows annotation to a crawl (~2 q/s vs ~100 node-local).
        # Keep a node-local copy, made under a lock (node-local, so flock is reliable) and re-made if the source
        # db changes; shared by jobs on a lab node, per job on Great Lakes. The DIAMOND db is read sequentially, so just link it.
        DB_CACHE=$LOCAL_DIR/eggnog_db
        SRC_STAMP=$(stat -L -c '%s %Y' {input.db}/eggnog.db)
        mkdir -p $DB_CACHE
        (
            flock 9
            if [[ "$(cat $DB_CACHE/.complete 2>/dev/null)" != "$SRC_STAMP" ]]; then
                rm -rf $DB_CACHE/db.partial $DB_CACHE/.complete
                mkdir -p $DB_CACHE/db.partial
                for f in {input.db}/*; do
                    [[ $(basename $f) == eggnog_proteins.dmnd ]] && ln -s $(realpath $f) $DB_CACHE/db.partial/ || cp $f $DB_CACHE/db.partial/
                done
                rm -rf $DB_CACHE/db
                mv $DB_CACHE/db.partial $DB_CACHE/db
                echo "$SRC_STAMP" > $DB_CACHE/.complete
            fi
        ) 9> $DB_CACHE/.lock
        DB_DIR=$DB_CACHE/db

        # emapper 3.0.0-beta6 hard-codes the annotation worker timeout at 2 s/seed (250 s per 125-seed sub-batch), which slow
        # db reads exceed. Run a per-job copy of the package with a 20 s/seed timeout (min 30 min), shadowing the container's.
        EMAPPER_PKG=$(python3 -c 'import eggnogmapper, os; print(os.path.dirname(eggnogmapper.__file__))')
        mkdir -p $TMP_DIR/pylib
        cp -r $EMAPPER_PKG $TMP_DIR/pylib/
        sed -i 's/_TASK_TIMEOUT = max(120, sub_batch_size \* 2)/_TASK_TIMEOUT = max(1800, sub_batch_size * 20)/' $TMP_DIR/pylib/eggnogmapper/annotator/e7/annotate.py
        grep -q '_TASK_TIMEOUT = max(1800, sub_batch_size \* 20)' $TMP_DIR/pylib/eggnogmapper/annotator/e7/annotate.py
        export PYTHONPATH=$TMP_DIR/pylib

        rm -rf {params.out_dir}
        mkdir -p {params.out_dir}
        emapper.py \
            -i {input.proteins} \
            -o {wildcards.sample} \
            --itype proteins \
            --data_dir $DB_DIR \
            --output_dir {params.out_dir} \
            --temp_dir $TMP_DIR \
            --cpu {threads} 2>&1 | tee {log}
        [[ -s {output.annotations} ]]
        """

rule annotate_contigs:
    input:
        genes = rules.prodigal.output.genes,
        gene_alignment = rules.align_to_uniref.output.gene_uniref_alignment,
        gene_rpkm = rules.calc_gene_abundance.output.reads_vs_genes_rpkm,
        contig_rpkm = rules.calc_gene_abundance.output.reads_vs_contigs_rpkm,
        #contigs = rules.MEC.output.corrected_assembly,
        contigs = rules.rename_contigs.output.contigs,
        script = "<code>/Strain-Level_Metagenome_Analysis/AnnotateContigs.pl",
        UMRAD = "data/reference/UMRAD"
    output:
        done = touch("data/omics/{sample_type}/{sample}/.annotation_done"),
    params:
        annotation_dir = directory("data/omics/{sample_type}/{sample}/annotation")
    conda: "config/conda_yaml/main.yaml"
    resources: time_min = 2880, mem_mb = lambda wildcards, attempt: attempt * 170000
    log: "logs/annotate_contigs/{sample_type}-{sample}.log"
    benchmark: "benchmarks/annotate_contigs/{sample_type}-{sample}.log"
    shell:
        """
        rm -r {params.annotation_dir}
        mkdir -p {params.annotation_dir}
        ln {input.genes} {input.gene_alignment} {input.gene_rpkm} {input.contig_rpkm} {input.contigs} {params.annotation_dir}/
        mv  {params.annotation_dir}/$(basename {input.contigs}) {params.annotation_dir}/{wildcards.sample}_MCDD.fa
        proj_dir=$(pwd)

        cp {input.script} {params.annotation_dir}/
        ln {input.UMRAD}/* {params.annotation_dir}/

        cd {params.annotation_dir}
        perl AnnotateContigs.pl -s {wildcards.sample} 2>&1 | tee $proj_dir/{log}
        
        #-d ${{proj_dir}}/{input.UMRAD}
        #> ${{proj_dir}}/{log}
        """


rule download_gtdbtk_refs:
    output:
        dir = directory("/geomicro/data2/kiledal/references/gtdbtk"),
        tar = "/geomicro/data2/kiledal/references/gtdbtk/gtdbtk_data.tar.gz"
    resources: mem_mb=8000, time_min=2880, mem_gb = 8
    shell:
        """
        mkdir -p {output.dir}
        cd {output.dir}
        #wget -c https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_data.tar.gz
        cp ../backup_gtdbtk_data.tar.gz $PWD/gtdbtk_data.tar.gz
        tar xzf gtdbtk_data.tar.gz
        """


rule drep_mag_coverage:
    input:
        fwd_reads = rules.remove_contaminants_fastp.output.decon_fwd,
        rev_reads = rules.remove_contaminants_fastp.output.decon_rev,
        drep_done = "data/projects/{project}/{sample_type}/{sample}/bins/.drep_done"
    output: "data/projects/{project}/{sample_type}/{sample}/bins/coverage_drep_bins.tsv"
    params:
        drep_bins = "data/projects/{project}/{sample_type}/{sample}/bins/drep/dereplicated_genomes"
    conda: "config/conda_yaml/coverm.yaml"
    threads: 24
    resources: mem_mb=150000, time_min=2880
    shell:
        """
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/
        
        coverm genome \
            -t {threads} \
            -m relative_abundance mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-format sparse \
            --min-covered-fraction 0 \
            -1 {input.fwd_reads} \
            -2 {input.rev_reads} \
            --genome-fasta-files {params.drep_bins}/*.fa \
            -o {output}
        """

rule humann:
    input:
        # Sample data #
        f_seq = rules.remove_contaminants.output.cleaned_fwd,
        r_seq = rules.remove_contaminants.output.cleaned_rev,
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken/gtdb_{sample}_brackenMpa.txt",
        # Reference database #
        NUC_DB = "data/reference/humann/genome_reps_filt_annot.fna.gz",
        PROT_DB = "data/reference/humann/protein_database/uniref90_201901b.dmnd",
        NUC_fol = "data/reference/humann/",
        PROT_fol = "data/reference/humann/protein_database/"
    output:
        humann_output = directory("data/omics/{sample_type}/{sample}/humann"),
        concat_unzipped_reads = temp("data/omics/{sample_type}/{sample}/reads/for_humann.fastq")
    params:
        mem_use = "maximum"
    conda: "config/conda_yaml/humann.yaml"
    log: "logs/humann/{sample_type}-{sample}.log"
    benchmark: "benchmarks/humann/{sample_type}-{sample}.txt"
    threads: 36
    #resources: mem_mb=175000, time_min=20160
    resources: time_min=20160, partition = "largemem", mem_mb = lambda wildcards, attempt: attempt * 250000
    shell:
        """
        #Humann needs non-compressed fastqs, and forward and reverse files should be concatenated
        gunzip -c {input.f_seq} > {output.concat_unzipped_reads}
        gunzip -c {input.r_seq} >> {output.concat_unzipped_reads}

        echo "Combined and uncompressed fastq files.\n"

        #proj_dir=$PWD

        humann3 --bypass-nucleotide-index \
            --threads {threads} \
            --memory-use {params.mem_use} \
            --nucleotide-database {input.NUC_fol} \
            --protein-database {input.PROT_fol} \
            --taxonomic-profile {input.bracken_mpa} \
            --input {output.concat_unzipped_reads} \
            --output-basename {wildcards.sample}_humann \
            --output {output.humann_output}/ > {log}
        """

rule humann_fastp:
    input:
        # Sample data #
        f_seq = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        bracken_mpa = "data/omics/{sample_type}/{sample}/kraken_fastp/gtdb_{sample}_brackenMpa.txt",
        # Reference database #
        NUC_DB = humann_ref_dir + "/genome_reps_filt_annot.fna.gz",
        PROT_DB = humann_ref_dir + "/protein_database/uniref90_201901b.dmnd",
        NUC_fol = humann_ref_dir + "/",
        PROT_fol = humann_ref_dir +"/protein_database/"
    output:
        humann_output = directory("data/omics/{sample_type}/{sample}/humann_fastp"),
        concat_unzipped_reads = temp("data/omics/{sample_type}/{sample}/reads/for_humann_fastp.fastq")
    params:
        mem_use = "maximum"
    conda: "config/conda_yaml/humann.yaml"
    log: "logs/humann/{sample_type}-{sample}_fastp.log"
    benchmark: "benchmarks/humann/{sample_type}-{sample}_fastp.txt"
    threads: 36
    #resources: mem_mb=175000, time_min=20160
    #resources: time_min=20160, partition = "largemem", mem_mb = lambda wildcards, attempt: attempt * 250000
    resources: time_min=4320, mem_mb = 175000
    shell:
        """
        #Humann needs non-compressed fastqs, and forward and reverse files should be concatenated
        gunzip -c {input.f_seq} > {output.concat_unzipped_reads}
        gunzip -c {input.r_seq} >> {output.concat_unzipped_reads}

        echo "Combined and uncompressed fastq files.\n"

        #proj_dir=$PWD

        humann3 --bypass-nucleotide-index \
            --threads {threads} \
            --memory-use {params.mem_use} \
            --nucleotide-database {input.NUC_fol} \
            --protein-database {input.PROT_fol} \
            --taxonomic-profile {input.bracken_mpa} \
            --input {output.concat_unzipped_reads} \
            --output-basename {wildcards.sample}_humann \
            --output {output.humann_output}/ > {log}

        rm -r {output.humann_output}/{wildcards.sample}_humann_humann_temp
        """


rule sourmash_sketch:
    input:
       f_seq = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
       r_seq = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output:
       sig = "data/omics/{sample_type}/{sample}/sourmash/{sample}.sig"
    conda: "config/conda_yaml/sourmash.yaml"
    log: "logs/sourmash_sketch/{sample_type}-{sample}.log"
    benchmark: "benchmarks/sourmash_sketch/{sample_type}-{sample}.txt"
    resources: time_min=4320, mem_mb = 20000
    shell:
        """
        sourmash sketch dna -p k=21,k=31,k=51,scaled=1000,abund --merge {wildcards.sample} -o {output.sig} {input.f_seq} {input.r_seq} 2>&1 | tee {log}
        """

rule sourmash_gather:
    input:
       sig = "data/omics/{sample_type}/{sample}/sourmash/{sample}.sig",
       #gtdb_refDB = "data/reference/sourmash/gtdb-rs214-k31.zip",
       gtdb_refDB = "data/reference/sourmash/gtdb-rs207.dna.k31.zip",
       #genbank_fungi = "data/reference/sourmash/genbank-2022.03-fungi-k31.zip",
       #genbank_protozoa = "data/reference/sourmash/genbank-2022.03-protozoa-k31.zip",
       #genbank_viral = "data/reference/sourmash/genbank-2022.03-viral-k31.zip",
       microcystis_refDB = "data/reference/sourmash/Microcystis_sigs.sig",
       taxDB = "data/reference/sourmash/gtdb_and_Microcystis_tax.db"
    output:
       reps = "data/omics/{sample_type}/{sample}/sourmash/{sample}_gather_gtdbrs207_reps.csv",
       tax = "data/omics/{sample_type}/{sample}/sourmash/{sample}_gather_gtdbrs207_reps.with-lineages.csv"
    conda: "config/conda_yaml/sourmash.yaml"
    log: "logs/sourmash/{sample_type}-{sample}.log"
    benchmark: "benchmarks/sourmash/{sample_type}-{sample}.txt"
    resources: time_min=4320, mem_mb = 80000
    shell:
        """
        sourmash gather {input.sig} {input.gtdb_refDB} {input.microcystis_refDB} -o {output.reps} 2>&1 | tee -a {log}

        sourmash tax annotate -g {output.reps} -t {input.taxDB} 2>&1 | tee -a {log}

        mv $(basename {output.tax}) data/omics/{wildcards.sample_type}/{wildcards.sample}/sourmash/
        """

rule sourmash_gather_Microcystis:
    input:
       sig = "data/omics/{sample_type}/{sample}/sourmash/{sample}.sig",
       refDB = "data/reference/sourmash/Microcystis_sigs.sig"
    output:
       reps = "data/omics/{sample_type}/{sample}/sourmash/{sample}_gather_Microcystis.csv",
       #tax = "data/omics/{sample_type}/{sample}/sourmash/{sample}_gather_gtdbrs207_reps.with-lineages.csv"
    conda: "config/conda_yaml/sourmash.yaml"
    log: "logs/sourmash/{sample_type}-{sample}.log"
    benchmark: "benchmarks/sourmash/{sample_type}-{sample}.txt"
    resources: time_min=4320, mem_mb = 20000
    shell:
        """
        sourmash gather {input.sig} {input.refDB} -o {output.reps} 2>&1 | tee -a {log}

        #mv $(basename {output.reps}) data/omics/{wildcards.sample_type}/{wildcards.sample}/sourmash/
        """

## New binning


rule link_reads_w_sample_names:
    input: 
        reads = "data/omics/{sample_type}/{sample}/reads/decon_{dir}_reads_fastp.fastq.gz"
        #"data/projects/{project}/{sample_type}/{sample}/reads/decon_{dir}_reads_fastp.fastq.gz"
    output: 
        touch = touch("data/omics/{sample_type}/{sample}/reads/.linked_{dir}_w_sample_name"),
        linked_reads = "data/omics/{sample_type}/{sample}/reads/fastp_decon/{sample}_{dir}.fastq.gz"
    resources: mem_mb = 500
    shell:
        """
        mkdir -p $(dirname {output.linked_reads})
        cd $(dirname {output.linked_reads})
        ln -sf ../$(basename {input.reads}) $(basename {output.linked_reads})
        """


rule map_to_contigs:
    input:
        #expand("data/projects/{project}/{sample_type}/{sample}/reads/fastp_decon/{sample}_{dir}.fastq.gz", sample = metaG_samples, dir = ["fwd", "rev"], project = "2022_geomicro_JGI_CSP"),
        #expand("data/projects/{project}/{sample_type}/{sample}/reads/fastp_decon/{sample}_{dir}.fastq.gz", sample = metaG_samples, dir = ["fwd", "rev"], project = current_project, sample_type = "metagenomes"),
        #reads_linked = "data/omics/{sample_type}/{sample}/reads/.linked_w_sample_name",
        contigs = rules.rename_contigs.output.contigs
    output: 
        #bam_dir = temp(directory("data/projects/{project}/{sample_type}/{sample}/bins/bam"))
        bam_dir = temp(directory(config["binning_bam_dir"]))
    params:
        mapper = "minimap2-sr",
        #mapper = "strobealign"
    conda: "config/conda_yaml/coverm.yaml"
    benchmark: "benchmarks/map_to_contigs/{sample_type}-{project}__{sample}.txt"
    threads: 32
    resources: mem_mb=150000, time_min=7200, disk_mb=500000, scratch_disk_mb = 1000000
    shell:
        """
        #ulimit -u 1000000 # Increase the number of open files to avoid errors

        # Was running out of space on GL when using the local /tmp drives on each node, so use the /scratch space instead
        export TMPDIR={output.bam_dir}/coverm_tmp
        
        # Different tmp dir if running on lab servers
        #[[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/
        
        # Ensure directory exists
        mkdir -p $TMPDIR

        coverm make -c data/projects/{wildcards.project}/metagenomes/*/reads/fastp_decon/*.fastq.gz \
            -r {input.contigs} \
            --discard-unmapped \
            -t {threads} \
            --mapper {params.mapper} \
            -o {output.bam_dir} 

        #mkdir -p {output.bam_dir}
        #rsync -av -P kiledal@greatlakes-xfer.arc-ts.umich.edu:/scratch/gdick_root/gdick2/kiledal/GLAMR/binning/bams/{wildcards.project}/{wildcards.sample_type}/{wildcards.sample} /scratch/gdick_root/gdick2/kiledal/GLAMR/binning/bams/{wildcards.project}/{wildcards.sample_type}
        """


rule contig_coverage:
    input:
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam"
        bam_dir = config["binning_bam_dir"]
    output: 
        coverage = "data/projects/{project}/{sample_type}/{sample}/bins/contig_coverage.tsv",
        coverage_full = "data/projects/{project}/{sample_type}/{sample}/bins/contig_coverage_all_stats.tsv",
        coverage_metabat = "data/projects/{project}/{sample_type}/{sample}/bins/metabat_style_contig_coverage.tsv"
    params:
        tmpdir = "tmp/coverm_contig_coverage/{sample}"
    benchmark: "benchmarks/contig_coverage/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/coverm.yaml"
    threads: 24
    resources: mem_mb=150000, time_min=10000 # standard assemblies
    #resources: mem_mb=1000000, time_min=14400, partition = "largemem" # coassembly
    #resources: mem_mb=1500000, time_min=14400, partition = "largemem" # XL coassembly
    priority: 2
    shell:
        """
        export TMPDIR={params.tmpdir}
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER
        mkdir -p $TMPDIR

        coverm contig \
            -b {input.bam_dir}/*.bam \
            -t {threads} \
            --output-file {output.coverage}

        coverm contig \
            -b {input.bam_dir}/*.bam \
            -t {threads} \
            -m mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-file {output.coverage_full}

        coverm contig \
            -b {input.bam_dir}/*.bam \
            -t {threads} \
            --methods metabat \
            --output-file {output.coverage_metabat}

        rm -r {params.tmpdir}
        """


rule index_contig_coverage:
    input:
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam"
        bam_dir = config["binning_bam_dir"]
    output: 
        index_done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.bam_indexed")
    params:
        #bam = "data/projects/{project}/{sample_type}/{sample}/bins/bam/final.contigs.renamed.fa.decon_fwd_reads_fastp.fastq.gz.bam"
        bam = config["binning_bam_dir"] + "/final.contigs.renamed.fa.decon_fwd_reads_fastp.fastq.gz.bam"
    benchmark: "benchmarks/index_contig_coverage/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/coverm.yaml"
    threads: 4
    resources: mem_mb=60000, time_min=2880
    priority: 2
    shell:
        """
        parallel -j {threads} samtools index -@ 1 ::: {input.bam_dir}/*.bam
        """

rule concoct:
    input:
        contigs = rules.rename_contigs.output.contigs,
        bam_index = rules.index_contig_coverage.output.index_done,
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam"
        bam_dir = config["binning_bam_dir"] # This is the default
    output:
        cut_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/cut_contigs_10K.fa",
        cut_contigs_bed = "data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/contigs_10K.bed",
        merged_clustering = "data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/output/clustering_merged.csv",
        cut_coverage = "data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/cut_coverage_table.tsv"
    params:
        outdir = "data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/output",
        #bam = "data/projects/{project}/{sample_type}/{sample}/bins/bam/*.bam"
        bam = config["binning_bam_dir"] + "/*.bam" # This is the default
        #bam = "/ssd/GLAMR/binning/bams/bams/{project}/{sample_type}/{sample}/*.bam" #changed just for Paul's coassembly
    benchmark: "benchmarks/concoct/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/concoct.yaml"
    threads: 24
    resources: mem_mb=150000, time_min=10080, mem_gb = 50 # standard samples
    #resources: mem_mb=170000, time_min=10080, mem_gb = 50 # coassembly
    #resources: mem_mb=1200000, time_min=18720, partition = "largemem" # XLcoassembly
    priority: 3
    shell:
        """
        export OMP_THREAD_LIMIT={threads}

        cut_up_fasta.py {input.contigs} -c 10000 -o 0 --merge_last -b {output.cut_contigs_bed} > {output.cut_contigs}
        
        concoct_coverage_table.py {output.cut_contigs_bed} {params.bam} > {output.cut_coverage}

        concoct --threads {threads} --composition_file {output.cut_contigs} --coverage_file {output.cut_coverage} -b {params.outdir}/
        
        merge_cutup_clustering.py {params.outdir}/clustering_gt1000.csv > {output.merged_clustering}

        mkdir -p {params.outdir}/fasta_bins
        extract_fasta_bins.py {input.contigs} {params.outdir}/clustering_merged.csv --output_path {params.outdir}/fasta_bins
        """


rule metabat2:
    input:
        contigs = rules.rename_contigs.output.contigs,
        bam_index = rules.index_contig_coverage.output.index_done,
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam",
        bam_dir = config["binning_bam_dir"],
        coverm_depth = "data/projects/{project}/{sample_type}/{sample}/bins/metabat_style_contig_coverage.tsv"
    output:
        #depth = "data/omics/{sample_type}/{sample}/bins/jgi_depth_summary.txt",
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/METABAT2/.done")
    params:
        bin_name = directory("data/projects/{project}/{sample_type}/{sample}/bins/METABAT2/metabat2")
    benchmark: "benchmarks/metabat2/{sample_type}-{project}__{sample}.txt"
    singularity: "docker://metabat/metabat"
    threads: 16  # 36 for coassembly
    resources: mem_mb=20000, time_min=2880 # standard samples
    #resources: mem_mb=150000, time_min=5880 # coassembly
    priority: 3
    shell:
        """
        pwd
        metabat2 -i {input.contigs} -a {input.coverm_depth} -o {params.bin_name} -m 2000 -t {threads} --unbinned
        """

        #jgi_summarize_bam_contig_depths --outputDepth {output.depth} {input.bam_dir}/*.bam

rule maxbin2_coverage:
    input:
        script = "<code>/create_maxbin_coverage.R",
        coverm_depth = "data/projects/{project}/{sample_type}/{sample}/bins/metabat_style_contig_coverage.tsv"
    output:
        depths_file = "data/projects/{project}/{sample_type}/{sample}/bins/maxbin/depths.txt"
    singularity: "docker://eandersk/r_microbiome"
    resources: mem_mb=50000, time_min=1000 # standard samples
    #resources: mem_mb=120000, time_min=2000 # coassembly
    priority: 3
    shell:
        """
        pwd
        {input.script} {input.coverm_depth}
        """

rule maxbin2:
    input:
        contigs = rules.rename_contigs.output.contigs,
        depth = rules.maxbin2_coverage.output.depths_file
    output:
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/maxbin/.done"),
        summary = "data/projects/{project}/{sample_type}/{sample}/bins/maxbin/maxbin.summary"
    params:
        bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/maxbin/maxbin"
    benchmark: "benchmarks/maxbin/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/maxbin.yaml"
    threads: 16
    resources: mem_mb=20000, time_min=10080 # standard samples
    #resources: mem_mb=80000, time_min=20130 # coassembly
    priority: 3
    shell:
        """
        pwd 
        run_MaxBin.pl -contig {input.contigs} \
            -markerset 107 \
            -thread {threads} \
            -min_contig_length 2000\
	        -out {params.bin_dir} \
	        -abund_list {input.depth}
        """

rule semibin_ref_download:
    output: directory("data/reference/semibin/gtdb")
    params:
    conda: "config/conda_yaml/semibin.yaml"
    resources: mem_mb = 2000, time_min=2880
    shell:
        """
        SemiBin download_GTDB --reference-db {output}
        """


rule semibin:
    input:
        #"data/reference/semibin/.gtdb_downloaded",
        ref_db = "data/reference/semibin/gtdb",
        contigs = rules.rename_contigs.output.contigs,
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam"
        bam_dir = config["binning_bam_dir"]
    output:
        out_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/semibin"),
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/semibin/.done")
    params:
    conda: "config/conda_yaml/semibin.yaml"
    benchmark: "benchmarks/semibin/{sample_type}-{project}__{sample}.txt"
    log: "logs/semibin/{sample_type}-{project}__{sample}.log"
    threads: 16  # 16/32/32
    resources: mem_mb=170000, time_min=2880, mem_gb = 50 # standard samples
    #resources: mem_mb=1250000, time_min=2880, partition = "largemem" # coassembly
    #resources: mem_mb=700000, time_min=2880, partition = "largemem" # coassembly on our servers
    priority: 3
    shell:
        r"""
        WORK_DIR=$PWD

        SemiBin \
            single_easy_bin \
            --threads {threads} \
            --reference-db {input.ref_db}/gtdb \
            -i {input.contigs} \
            -b {input.bam_dir}/*.bam \
            -o {output.out_dir} | tee {log}

            #  --environment mouse_gut ## can only be used for single sample binning

        # Fix permissions on outputs (by default only readable by owner)
        find {output.out_dir} -type f -exec chmod g+r,o+r {{}} \; -o -type d -exec chmod g+rx,o+rx {{}} \;
        """

# SemiBin2 is split into two rules (equivalent to `SemiBin2 single_easy_bin`, self-supervised):
#   semibin2_features: per-sample coverage features from the BAMs (CPU); run where the BAMs are.
#   semibin2: model training (GPU; ~1-2 h vs. 10-22 h on CPU) plus binning (1-3 min); needs only the
#             feature tables, contigs, and model, so it can run on local GPU or HPC GPU node.
rule semibin2_features:
    input:
        contigs = rules.rename_contigs.output.contigs,
        bam_dir = config["binning_bam_dir"]
    output:
        data = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2/data.csv",
        data_split = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2/data_split.csv"
    params:
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2"
    conda: "config/conda_yaml/semibin2.yaml"
    benchmark: "benchmarks/semibin2_features/{sample_type}-{project}__{sample}.txt"
    log: "logs/semibin2_features/{sample_type}-{project}__{sample}.log"
    threads: 36
    resources: mem_mb=100000, time_min=480
    priority: 3
    shell:
        """
        SemiBin2 generate_sequence_features_single \
            --threads {threads} \
            -i {input.contigs} \
            -b {input.bam_dir}/*.bam \
            -o {params.out_dir} 2>&1 | tee {log}

        # Fix permissions on outputs (by default only readable by owner)
        find {params.out_dir} -type f -exec chmod g+r,o+r {{}} \\; -o -type d -exec chmod g+rx,o+rx {{}} \\;
        """

rule semibin2:
    input:
        contigs = rules.rename_contigs.output.contigs,
        data = rules.semibin2_features.output.data,
        data_split = rules.semibin2_features.output.data_split
    output:
        model = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2/model.pt",
        contig_bins = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2/contig_bins.tsv",
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/semibin2/.done")
    params:
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/semibin2"
    conda: "config/conda_yaml/semibin2.yaml"
    benchmark: "benchmarks/semibin2/{sample_type}-{project}__{sample}.txt"
    log: "logs/semibin2/{sample_type}-{project}__{sample}.log"
    threads: 16
    resources: mem_mb=80000, time_min=1440, gpu=1, partition="spgpu" # Great Lakes A40 nodes; on Huron use --resources gpu=1
    #resources: mem_mb=1250000, time_min=2880, partition = "largemem" # coassembly
    #resources: mem_mb=700000, time_min=2880, partition = "largemem" # coassembly on our servers
    priority: 3
    shell:
        """
        # Training is far faster on a GPU; --engine auto falls back to CPU (with a warning in the log) if none is usable
        SemiBin2 train_self \
            --engine auto \
            --threads {threads} \
            --data {input.data} \
            --data-split {input.data_split} \
            -o {params.out_dir} 2>&1 | tee {log}

        SemiBin2 bin_short \
            --engine auto \
            --threads {threads} \
            --compression none \
            -i {input.contigs} \
            --model {output.model} \
            --data {input.data} \
            -o {params.out_dir} 2>&1 | tee -a {log}

        # Fix permissions on outputs (by default only readable by owner)
        find {params.out_dir} -type f -exec chmod g+r,o+r {{}} \\; -o -type d -exec chmod g+rx,o+rx {{}} \\;
        """

rule VAMB:
    input:
        contigs = rules.rename_contigs.output.contigs,
        #coverm_depth = "data/projects/{project}/{sample_type}/{sample}/bins/metabat_style_contig_coverage.tsv"
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam"
        bam_dir = config["binning_bam_dir"]
    output:
        outdir = directory("data/projects/{project}/{sample_type}/{sample}/bins/VAMB")
    #conda: "config/conda_yaml/VAMB.yaml"
    params:
        #bam_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bam" # Should be switched to input after fixing samples that need to be fixed
        bam_dir = config["binning_bam_dir"]
    conda: "vamb"
    #conda: "/home/kiledal/miniconda3/envs/vamb"
    benchmark: "benchmarks/VAMB/{sample_type}-{project}__{sample}.txt"
    log: "logs/VAMB/{sample_type}-{project}__{sample}.log"
    resources: mem_mb=40000, time_min=5000, partition = "gpu", gpu = 1 # standard samples
    #resources: mem_mb=120000, time_min=14400, partition = "gpu", gpu = 1 # coassembly
    priority: 3
    shell:
        """
        vamb -o _ \
            --outdir {output.outdir} \
            --fasta {input.contigs} \
            --bamfiles {params.bam_dir}/*.bam \
            --minfasta 200000 \
            --model vae-aae \
            --cuda
        """

rule format_coverage_for_metadecoder:
    input:
        script = "<code>/make_metadecoder_coverage.R",
        coverage = "data/projects/{project}/{sample_type}/{sample}/bins/contig_coverage.tsv",
        contigs = rules.rename_contigs.output.contigs
    output: "data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/coverage.tsv"
    singularity: "docker://eandersk/r_microbiome"
    resources: mem_mb = 50000, time_min=360 # standard samples
    #resources: mem_mb = 140000, time_min=2000 # coassembly
    priority: 3
    shell:
        """
        pwd
        {input.script} --coverage={input.coverage} --contigs={input.contigs} --out={output}
        """
        
rule metadecoder:
    input:
        contigs = rules.rename_contigs.output.contigs,
        coverage = "data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/coverage.tsv"
    output:
        touch("data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/.done"),
        seed = "data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/seed.txt",
        bins_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/bins")
    params:
        out_prefix = "data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/bins/{sample}"
    #conda: "config/conda_yaml/VAMB.yaml"
    conda: "config/conda_yaml/metadecoder.yaml"
    shadow: "minimal"
    benchmark: "benchmarks/metadecoder/{sample_type}-{project}__{sample}.txt"
    log: "logs/metadecoder/{sample_type}-{project}__{sample}.log"
    threads: 1
    resources: mem_mb=150000, time_min=10080, partition = "gpu", gpu = 1 # standard samples
    #resources: mem_mb=160000, time_min=15080, partition = "gpu", gpu = 1 # coassembly
    priority: 3
    shell:
        """
        mkdir -p {output.bins_dir}
        
        metadecoder seed --threads {threads} -f {input.contigs} -o {output.seed}

        metadecoder cluster -f {input.contigs} -c {input.coverage} -s {output.seed}  -o {params.out_prefix} | tee {log}
        """


rule standardize_bins:
    input:
        #"data/projects/{project}/{sample_type}/{sample}/bins/CONCOCT/cut_contigs_10K.fa",
        #"data/projects/{project}/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
        # SemiBin2 is the default SemiBin for GLAMR; SemiBin 1 (rule semibin) is deprecated but kept in the pipeline, and
        # standardize_bins.R still collects its bins for older samples that have them
        "data/projects/{project}/{sample_type}/{sample}/bins/semibin2/.done",
        "data/projects/{project}/{sample_type}/{sample}/bins/METABAT2/.done/",
        "data/projects/{project}/{sample_type}/{sample}/bins/maxbin/.done", 
        "data/projects/{project}/{sample_type}/{sample}/bins/VAMB",
        "data/projects/{project}/{sample_type}/{sample}/bins/metadecoder/.done",
        script = ancient("<code>/standardize_bins.R"),
        #contig_info = "data/projects/{project}/{sample_type}/{sample}/assembly/megahit_noNORM/contigs_info.tsv"
        assembly = rules.rename_contigs.output.contigs,
        contig_info = rules.rename_contigs.output.contig_info
    output: 
        contig_bin_mapping = "data/projects/{project}/{sample_type}/{sample}/bins/contig_bins.rds",
        bin_info = "data/projects/{project}/{sample_type}/{sample}/bins/bins_prelim_info.tsv",
        bins_linked = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/.bins_linked"
    params: 
        sample = "{sample}",
        sample_dir = "data/projects/{project}/{sample_type}/{sample}"
    benchmark: "benchmarks/standardize_bins/{sample_type}-{project}__{sample}.txt"
    singularity: "docker://eandersk/r_microbiome"
    resources: mem_mb = 50000, time_min=360
    priority: 4
    shell:
        """
        pwd
        {input.script} --sample_dir={params.sample_dir} --contig_info={input.contig_info}
        """

rule checkm_new_per_sample:
    input: "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/.bins_linked"
    output:
        results = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/checkm.txt"
    params:
        in_dir = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/checkm"
    benchmark: "benchmarks/checkm_new_per_sample/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/checkm.yaml"
    threads: 16
    resources: mem_mb=80000, time_min=7200
    priority: 4
    shell:
        """
        checkm lineage_wf --tab_table -f {output.results} -x fa -t {threads} {params.in_dir} {params.out_dir}
        """

rule checkm2:
    input: "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/.bins_linked"
    output:
        results = directory("data/projects/{project}/{sample_type}/{sample}/bins/checkm2")
    params:
        in_dir = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins",
        database = "data/reference/checkm2/CheckM2_database/uniref100.KO.1.dmnd",
        #out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/checkm2"
    benchmark: "benchmarks/checkm2/{sample_type}-{project}__{sample}.txt"
    conda: "config/conda_yaml/checkm2.yaml"
    threads: 16
    resources: mem_mb=80000, time_min=7200
    priority: 4
    shell:
        """
        # Database can be dowloaded with checkm2 database --download --path {{path}}

        checkm2 predict \
            --threads {threads} \
            --input {params.in_dir} \
            --extension fa \
            --database_path {params.database} \
            --output-directory {output.results}
        """


rule make_das_and_drep_inputs:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/.bins_linked",
        "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/checkm.txt",
        contig_bin_mapping = "data/projects/{project}/{sample_type}/{sample}/bins/contig_bins.rds",
        script = "<code>/make_das_and_drep_inputs.R"
    output: 
        drep_bin_info = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/genome_info.csv",
        drep_bins_linked = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked"
    params: 
        sample_dir = "data/projects/{project}/{sample_type}/{sample}",
        metabat2_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/metabat2_contigs.tsv",
        maxbin_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/maxbin_contigs.tsv",
        concoct_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/concoct_contigs.tsv",
        metadecoder_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/metadecoder_contigs.tsv",
        semibin2_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/semibin2_contigs.tsv",
        VAMB_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/VAMB_contigs.tsv"
    singularity: "docker://eandersk/r_microbiome"
    benchmark: "benchmarks/make_das_and_drep_inputs/{sample_type}-{project}__{sample}.txt"
    resources: mem_mb = 50000, time_min=1440
    priority: 4
    shell:
        """
        pwd
        {input.script} --sample_dir={params.sample_dir}
        """

rule checkm_new:
    #input: "data/omics/{sample_type}/metagenome_bins/raw_combined_bins"
    output:
        #dir = temp(directory("data/omics/{sample_type}/metagenome_bins/raw_combined_bins")),
        results = "data/projects/{project}/{sample_type}/metagenome_bins/raw_combined_bins/checkm.txt"
    params:
        in_dir = "data/projects/{project}/{sample_type}/metagenome_bins/raw_combined_bins",
        out_dir = "data/projects/{project}/{sample_type}/metagenome_bins/raw_combined_bins/checkm"
    benchmark: "benchmarks/checkm_new/{sample_type}-{project}.txt"
    conda: "config/conda_yaml/checkm.yaml"
    threads: 24
    resources: mem_mb=120000, time_min=2880
    priority: 4
    shell:
        """
        checkm lineage_wf --tab_table -f {output.results} -x fa -t {threads} {params.in_dir} {params.out_dir}
        """


checkpoint dastool_new:
    input:
        contigs = rules.rename_contigs.output.contigs,
        checkm_res = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/checkm.txt"
    params:
        bin_folder = "data/omics/{sample_type}/{sample}/bins",
        das_prefix = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/output/{sample}",
        metabat2_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/metabat2_contigs.tsv",
        maxbin_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/maxbin_contigs.tsv",
        concoct_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/concoct_contigs.tsv",
        metadecoder_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/metadecoder_contigs.tsv",
        semibin2_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/semibin2_contigs.tsv",
        VAMB_contigs = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/VAMB_contigs.tsv"
    output: 
        #summary = "data/projects/{project}/{sample_type}/{sample}/bins/DASTool/_DASTool_summary.txt",
        das_done = touch("data/projects/{project}/{sample_type}/{sample}/bins/das_tool/.done"),
        #das_bins_folder = directory("data/omics/{sample_type}/{sample}/bins/das_tool/output/_DASTool_bins")
    conda: "config/conda_yaml/das_tool.yaml"
    benchmark: "benchmarks/dastool/{sample_type}-{project}__{sample}.txt"
    log: "logs/dastool/{sample_type}-{project}__{sample}.log"
    threads: 8
    resources: mem_mb=50000, time_min=2880, mem_gb = 50
    priority: 4
    shell:
        """
        mkdir -p $(dirname {params.das_prefix})
        
        DAS_Tool \
            -i {params.metabat2_contigs},{params.maxbin_contigs},{params.concoct_contigs},{params.metadecoder_contigs},{params.semibin2_contigs},{params.VAMB_contigs} \
            -c {input.contigs} \
            -o {params.das_prefix} \
            -l metabat2,maxbin,concoct,metadecoder,semibin2,VAMB \
            --threads {threads} \
            --write_bins \
             | tee {log}
        """


rule drep_new:
    input: 
        "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked"
    output:
        touch("data/projects/{project}/{sample_type}/{sample}/bins/.drep_done")
    params:
        bins_linked = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked",
        input_bins = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/*.fa",
        genome_info = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/genome_info.csv", # Will need to be moved to inputs 
        main_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/drep/"),
        MAGs= directory("data/projects/{project}/{sample_type}/metagenome_bins/derep/dereplicated_genomes"),
        no_bins_marker = "data/projects/{project}/{sample_type}/{sample}/bins/.no_qualifying_bins"
    conda: "config/conda_yaml/drep.yaml"
    benchmark: "benchmarks/drep/{sample_type}-{project}__{sample}.txt"
    threads: 8
    resources: mem_mb=150000, time_min=2880
    priority: 4
    shell:
        """
        rm -rf {params.main_dir} # Clear any old drep output

        # No bins passed the make_das_and_drep_inputs quality filter; nothing to dereplicate
        if ! ls {params.input_bins} > /dev/null 2>&1; then
            echo "No bins passed the quality filter, skipping dRep" | tee {params.no_bins_marker}
            exit 0
        fi
        
        dRep dereplicate \
            {params.main_dir} \
            -p {threads} \
            --contamination 50 \
            --completeness 30 \
            -pa 0.9 \
            -sa 0.99 \
            --length 10000 \
            --genomeInfo {params.genome_info} \
            -g {params.input_bins}
        """        

rule GTDB:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked",
        #"/home/kiledal/geomicro_home/references/.done_gtdb_refs_downloaded"
    params:
        input_bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep",
        refs = "data/reference/GTDBtk/release207_v2",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/GTDB",
        pplacer_cpus = 1
    output:
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.done_GTDB")
    conda: "config/conda_yaml/gtdbtk.yaml"
    benchmark: "benchmarks/GTDB/{sample_type}-{project}__{sample}.txt"
    log: "logs/GTDB/{sample_type}-{project}__{sample}.log"
    threads: 24
    resources: mem_mb=120000, time_min=2880
    priority: 4
    shell:
        """
        export GTDBTK_DATA_PATH={params.refs}

        # When upgrading version of GTDB, set this paramater for mashDB location
        #--mash_db $GTDBTK_DATA_PATH/mash_db

        gtdbtk classify_wf \
            --extension fa \
            --genome_dir {params.input_bin_dir} \
            --out_dir {params.out_dir} \
            --cpus {threads} \
            --pplacer_cpus {params.pplacer_cpus}
        """

rule GTDB_to_NCBI:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/.done_GTDB_r232"
        #"/home/kiledal/geomicro_home/references/.done_gtdb_refs_downloaded"
    params:
        refs = "data/reference/GTDBtk/release232",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/GTDB_r232",
        input_bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep",
        no_bins_marker = "data/projects/{project}/{sample_type}/{sample}/bins/.no_qualifying_bins"
    output: "data/projects/{project}/{sample_type}/{sample}/bins/GTDB_r232/gtdb_to_ncbi_taxonmy.tsv"
    conda: "config/conda_yaml/gtdbtk.yaml"
    benchmark: "benchmarks/GTDB_to_NCBI/{sample_type}-{project}__{sample}.txt"
    log: "logs/GTDB_to_NCBI/{sample_type}-{project}__{sample}.log"
    resources: mem_mb=4000, time_min=240
    priority: 4
    shell:
        """
        export GTDBTK_DATA_PATH={params.refs}

        # No bins passed the quality filter, so GTDB-Tk had nothing to classify; write a header-only table
        if ! ls {params.input_bin_dir}/*.fa > /dev/null 2>&1; then
            echo "No bins passed the quality filter, writing empty GTDB to NCBI table" | tee {params.no_bins_marker}
            mkdir -p {params.out_dir}
            printf "Genome ID\\tGTDB classification\\tMajority vote NCBI classification\\n" > {output}
            exit 0
        fi

        python $BASE/code/GTDBtk_scripts/gtdb_to_ncbi_majority_vote.py \
            --gtdbtk_output_dir {params.out_dir} \
            --output_file {params.out_dir}/gtdb_to_ncbi_taxonmy.tsv \
            --bac120_metadata_file {params.refs}/bac120_metadata_r232.tsv.gz \
            --ar53_metadata_file {params.refs}/ar53_metadata_r232.tsv.gz
        """

rule GTDB_versioned:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked",
        refs = "data/reference/GTDBtk/{database_version}"
    params:
        input_bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/GTDB_{database_version}",
        pplacer_cpus = 1
    output:
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.done_GTDB_{database_version}")
    conda: "config/conda_yaml/gtdbtk_2.4.0.yaml"
    benchmark: "benchmarks/GTDB/{sample_type}-{project}__{sample}_database-{database_version}.txt"
    log: "logs/GTDB/{sample_type}-{project}__{sample}_database-{database_version}.log"
    threads: 16
    resources: mem_mb=100000, time_min=2880
    shell:
        """
        export GTDBTK_DATA_PATH={input.refs}

        gtdbtk classify_wf \
            --extension fa \
            --genome_dir {params.input_bin_dir} \
            --out_dir {params.out_dir} \
            --cpus {threads} \
            --pplacer_cpus {params.pplacer_cpus} \
            --mash_db $GTDBTK_DATA_PATH/mash_db
        """

# GTDB_versioned's .done_GTDB_{database_version} also matches .done_GTDB_r232; use the dedicated r232 rule
ruleorder: GTDB_r232 > GTDB_versioned

rule GTDB_r232:
    input:
        linked = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked",
    params:
        input_bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/GTDB_r232",
        pplacer_cpus = 1,
        refs = "data/reference/GTDBtk/release232",
        no_bins_marker = "data/projects/{project}/{sample_type}/{sample}/bins/.no_qualifying_bins"
    output:
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.done_GTDB_r232")
    conda: "config/conda_yaml/gtdbtk_2.7.2.yaml"
    benchmark: "benchmarks/GTDB/{sample_type}-{project}__{sample}_database-r232.txt"
    log: "logs/GTDB/{sample_type}-{project}__{sample}_database-r232.log"
    threads: 16
    resources: mem_mb=150000, time_min=2880
    shell:
        """
        export GTDBTK_DATA_PATH={params.refs}

        # No bins passed the quality filter; GTDB-Tk errors on an empty genome_dir
        if ! ls {params.input_bin_dir}/*.fa > /dev/null 2>&1; then
            echo "No bins passed the quality filter, skipping GTDB-Tk" | tee {params.no_bins_marker}
            exit 0
        fi

        # R232's reference package is the pre-sketched skani "split" package;
        gtdbtk classify_wf \
            --extension fa \
            --genome_dir {params.input_bin_dir} \
            --out_dir {params.out_dir} \
            --cpus {threads} \
            --pplacer_cpus {params.pplacer_cpus}
        """


rule gunc_GTDB_db_download:
    output: directory("data/reference/gunc_gtdb")
    resources: time_min=2880
    conda: "config/conda_yaml/gunc.yaml"
    shell:
        """
        mkdir -p {output}
        gunc download_db -db gtdb {output}
        """

rule gunc:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep/.bins_linked",
        ref_file = "data/reference/gunc_gtdb/gunc_db_gtdb95.dmnd",
        ref_dir = "data/reference/gunc_gtdb"
    output: 
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.done_gunc")
    params: 
        bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bins_for_drep",
        out_dir = "data/projects/{project}/{sample_type}/{sample}/bins/gunc"
    threads: 24
    resources: mem_mb = 120000, time_min = 2880
    conda: "config/conda_yaml/gunc.yaml"
    benchmark: "benchmarks/gunc/{sample_type}-{project}__{sample}.txt"
    log: "logs/gunc/{sample_type}-{project}__{sample}.log"
    priority: 4
    shell:
        """
        mkdir -p {params.out_dir}
        gunc run \
            --input_dir {params.bin_dir} \
            -r {input.ref_file} \
            --threads {threads} \
            --temp_dir /tmp \
            --out_dir {params.out_dir}
        """


rule kofam_scan_bins:
    input:
        genes = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{bin}.faa",
        profile = "data/reference/kegg/kofamscan/profiles",
        ko_list = "data/reference/kegg/kofamscan/ko_list"
    output:
        ko_annot = "data/projects/{project}/{sample_type}/{sample}/bins/kofamscan/{bin}_kofam_results.txt"
    conda: "config/conda_yaml/kofamscan.yaml"
    #shadow: "shallow"
    benchmark: "benchmarks/kofamscan/{project}_{sample}_{sample_type}-{bin}.txt"
    log: "logs/kofamscan/{project}_{sample}_{sample_type}-{bin}.log"
    threads: 12
    resources: time_min = 20000, mem_mb = lambda wildcards, attempt: attempt * 50000
    shell:
        """
        exec_annotation \
            -o {output.ko_annot} \
            --format=detail-tsv \
            --cpu={threads}  \
            --profile {input.profile} \
            --tmp-dir=/tmp/{wildcards.bin}_kofamscan \
            --ko-list {input.ko_list} {input.genes}
        """

rule traitar:
    input:
        #bin_genes = expand("data/omics/{sample_type}/metagenome_bins/prodigal/{bin}.faa", bin = glob_wildcards("data/omics/{sample_type}/metagenome_bins/{BIN,[^/]+}.fa").BIN),
        pfam_db = "data/reference/traitar_pfamDB",
        #bin_dir = "data/omics/{sample_type}/metagenome_bins",
        sample_file = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/traitar_sample_list.tsv"
    params:
        bin_dir = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes",
        gene_dir = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/prodigal",
        out_dir = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/traitar"
    output: 
        #directory("data/omics/{sample_type}/metagenome_bins/traitar")
        touch("data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/traitar/.done")
    benchmark: "logs/traitar_coassembly/{sample_type}-benchmark.txt"
    container: "library://a_gihawi/traitar3/traitar3"
    threads: 16
    resources: mem_mb = 170000, time_min=20000 #, partition = "largemem"
    shell:
        """
        #mkdir -p {params.out_dir}

        pwd
        cd ~/scratch_gdick1/GVHD/
        pwd

        traitar phenotype --overwrite -c {threads} /db {params.gene_dir} {input.sample_file} from_genes {params.out_dir}
        """

rule prodigal_mags_DREP:
    input:
        bin = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/{bin}.fa"
    output: 
        proteins = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/prodigal/{bin}.faa",
        genes = "data/omics/{sample_type}/coassembly/bins/drep_ALL_SAMPLES/dereplicated_genomes/prodigal/{bin}.gff"
    conda: "config/conda_yaml/main.yaml"
    resources: mem_mb = 10000
    shell:
        """
        prodigal -p meta -i {input.bin} -a {output.proteins} -d {output.genes} #1>{log} 2>&1
        """

rule prodigal_MAGs_generic:
    input:
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/{genome}.fa"
    output: 
        proteins = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.faa",
        genes = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.gff"
    conda: "config/conda_yaml/main.yaml"
    resources: mem_mb = 10000
    shell:
        """
        prodigal -p meta -i {input.genome} -a {output.proteins} -d {output.genes} #1>{log} 2>&1
        """

rule prodigal_MAGs:
    input:
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/output/{sample}_DASTool_bins/{genome}.fa"
    output: 
        proteins = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.faa",
        genes = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.gff"
    conda: "config/conda_yaml/main.yaml"
    resources: mem_mb = 10000
    shell:
        """
        prodigal -p meta -i {input.genome} -a {output.proteins} -d {output.genes} #1>{log} 2>&1
        """

ruleorder: prodigal_MAGs_generic > prodigal_MAGs

rule bakta_das_bins:
    input:
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/das_tool/output/{sample}_DASTool_bins/{genome}.fa"
    output:
        dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}")
    params:
        db = "data/reference/bakta/db6"
    conda: "config/conda_yaml/bakta.yaml"
    log: "logs/bakta/{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/bakta/{sample_type}-{project}__{sample}__{genome}.tsv"
    threads: 8
    resources: mem_mb=32000, time_min=5000,
    shell:
        """
        bakta --db {params.db} \
            --keep-contig-headers \
            --output {output.dir} \
            --threads {threads} \
            {input.genome} | tee {log}
        """

ruleorder: bakta_generic > bakta_das_bins

rule bakta_generic:
    input:
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/{genome}.fa"
    output:
        dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}")
    params:
        db = "data/reference/bakta/db6"
    conda: "config/conda_yaml/bakta.yaml"
    log: "logs/bakta/{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/bakta/{sample_type}-{project}__{sample}__{genome}.tsv"
    threads: 8
    resources: mem_mb=32000, time_min=5000,
    shell:
        """
        bakta --db {params.db} \
            --keep-contig-headers \
            --output {output.dir} \
            --threads {threads} \
            {input.genome} | tee {log}
        """

rule antismash:
    input:
        #dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}",
        gff = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.gff",
        #genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff",
        bakta_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}"
    output:
        dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/antismash/{genome}")
    params:
        db = "data/reference/antismash",
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff"
    conda: "config/conda_yaml/antismash.yaml"
    log: "logs/antismash/{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/antismash/{sample_type}-{project}__{sample}__{genome}.tsv"
    threads: 8
    resources: mem_mb=10000, time_min=5000,
    shell:
        """
        antismash \
            --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees \
            --databases {params.db} \
            --genefinding-tool none \
            --output-dir {output.dir} \
            --cpus {threads} \
            {params.genome} | tee {log}
        """

rule antismash7:
    input:
        #dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}",
        gff = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.gff",
        #genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff",
        bakta_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}"
    output:
        dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/antismash7/{genome}")
    params:
        db = "/local/databases",
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff"
    singularity: "docker://antismash/standalone"
    log: "logs/antismash7/{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/antismash7/{sample_type}-{project}__{sample}__{genome}.tsv"
    threads: 16
    resources: mem_mb=10000, time_min=5000,
    shell:
        """
        pwd 
        antismash \
            --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees --cc-mibig --tfbs \
            -t bacteria \
            --databases {params.db} \
            --genefinding-tool none \
            --output-dir {output.dir} \
            --cpus {threads} \
            {params.genome} | tee {log}
        """

rule antismash8_db_download:
    output:
        database_dir = directory("data/reference/antismash8")
    conda: "config/conda_yaml/antismash8.yaml"
    log: "logs/antismash8_db_download.txt"
    benchmark: "benchmarks/antismash8_db_download.txt"
    threads: 4
    resources: mem_mb=10000, time_min=10000
    shell:
        """
        pwd 
        download-antismash-databases --database-dir {output.database_dir} | tee {log}

        #antismash --prepare-data --databases {output.database_dir}
        """

rule antismash8_db_prep:
    input:
        database_dir = "data/reference/antismash8"
    output:
        database_prep = touch("data/reference/.antismash8_dbPrep")
    conda: "config/conda_yaml/antismash8.yaml"
    log: "logs/antismash8_db_prep.txt"
    benchmark: "benchmarks/antismash8_db_prep.txt"
    threads: 4
    resources: mem_mb=10000, time_min=10000
    shell:
        """
        antismash --prepare-data --databases {input.database_dir} | tee {log}
        """

rule antismash8:
    input:
        #dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}",
        gff = "data/projects/{project}/{sample_type}/{sample}/bins/prodigal/{genome}.gff",
        #genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff",
        bakta_dir = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}"
    output:
        dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/antismash8/{genome}")
    params:
        db = "data/reference/antismash8",
        genome = "data/projects/{project}/{sample_type}/{sample}/bins/bakta/{genome}/{genome}.gbff"
    conda: "config/conda_yaml/antismash8.yaml"
    log: "logs/antismash8/{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/antismash8/{sample_type}-{project}__{sample}__{genome}.tsv"
    threads: 16
    resources: mem_mb=10000, time_min=5000,
    shell:
        """
        antismash \
            --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees --cc-mibig --tfbs \
            -t bacteria \
            --databases {params.db} \
            --genefinding-tool none \
            --output-dir {output.dir} \
            --cpus {threads} \
            {params.genome} | tee {log}
        """

rule antismash_summary:
    input:
        "data/projects/{project}/{sample_type}/{sample}/bins/antismash{version}/{genome}"
    output:
        counts = "data/projects/{project}/{sample_type}/{sample}/bins/antismash{version}/summaries/{genome}-counts.tsv",
        region_summary = "data/projects/{project}/{sample_type}/{sample}/bins/antismash{version}/summaries/{genome}-region_summary.tsv"
    params:
        count_script = "code/multismash/workflow/scripts/count_regions_single.py",
        summarize_script = "code/multismash/workflow/scripts/tabulate_regions_single.py"
    log: "logs/antismash_summary/AS{version}-{sample_type}-{project}__{sample}__{genome}.tsv"
    benchmark: "benchmarks/antismash_summary/AS{version}-{sample_type}-{project}__{sample}__{genome}.tsv"
    resources: mem_mb=4000, time_min=120
    shell:
        """
        python3 $BASE/{params.count_script} {input} {output.counts} | tee {log}
        python3 $BASE/{params.summarize_script} {input} {output.region_summary} | tee -a {log}
        """

rule get_bigscape_db:
    output: directory("data/reference/bigscape")
    conda: "config/conda_yaml/bigscape.yaml"
    resources:
    shell:
        """
        mkdir -p {output}
        cd {output}
        wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz && gunzip Pfam-A.hmm.gz
        hmmpress Pfam-A.hmm
        """

rule setup_bigscape:
    output: directory("data/reference/BiG-SCAPE")
    resources: mem_mb=4000, time_min=100
    conda: "config/conda_yaml/bigscape.yaml"
    log: "logs/setup_bigscape.txt"
    shell:
        """
        logto {log}
        cd data/reference

        git clone -b release_v1 https://github.com/medema-group/BiG-SCAPE.git
        
        chmod +x BiG-SCAPE/*py
        chmod a+w BiG-SCAPE/domains_color_file.tsv
        chmod a+w BiG-SCAPE/Annotated_MIBiG_reference/
        """

rule bigscape:
    input: 
        antismash_gbk_dir = "data/projects/{project}/{sample_type}/coassembly/bins/bigscape/input_gbks",
        db = "data/reference/bigscape",
        bigscape_repo = "data/reference/BiG-SCAPE"
    output:
        #dir = directory("data/projects/{project}/{sample_type}/coassembly/bins/bigscape/output")
        done = touch("data/projects/{project}/{sample_type}/coassembly/bins/bigscape/.done")
    params:
        dir = "data/projects/{project}/{sample_type}/coassembly/bins/bigscape/output"
    conda: "config/conda_yaml/bigscape.yaml"
    #singularity: "docker://eandersk/big-scape"
    log: "logs/bigscape/{sample_type}-{project}.log"
    benchmark: "benchmarks/bigscape/{sample_type}-{project}.tsv"
    threads: 24
    resources: mem_mb=100000, time_min=20000
    shell:
        """
        PATH={input.bigscape_repo}:$PATH

        bigscape.py \
            --inputdir {input.antismash_gbk_dir} \
            --outputdir {params.dir} \
            --pfam_dir {input.db} \
            --cores {threads} | tee {log}
        """

rule bakta_assembly:
    input:
        genome = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
        prodigal = rules.prodigal.output.gbk
    output:
        dir = directory("data/omics/{sample_type}/{sample}/bakta_assembly")
    params:
        db = "data/reference/bakta/db6"
    conda: "config/conda_yaml/bakta.yaml"
    log: "logs/bakta_assembly/{sample_type}-{sample}.tsv"
    benchmark: "benchmarks/bakta_assembly/{sample_type}-{sample}.tsv"
    threads: 32
    resources: mem_mb=120000, time_min=10000
    priority: 4 
    shell:
        """
        bakta --db {params.db} \
            --keep-contig-headers \
            --min-contig-length 1000 \
            --meta \
            --skip-trna \
            --skip-tmrna \
            --skip-crispr \
            --skip-pseudo \
            --skip-plot \
            --regions {input.prodigal} \
            --output {output.dir} \
            --threads {threads} \
            {input.genome} | tee {log}
        """

# rule antismash_assembly:
#     input:
#         #"data/omics/{sample_type}/{sample}/bakta_assembly",
#         genome = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
#         #gbk = "data/omics/{sample_type}/{sample}/genes/{sample}_GENES.gbk"
#     output:
#         dir = directory("data/omics/{sample_type}/{sample}/antismash_assembly")
#     params:
#         db = "data/reference/antismash",
#         #genome = "data/omics/{sample_type}/{sample}/bakta_assembly/{sample}.gbff"
#     conda: "config/conda_yaml/antismash.yaml"
#     log: "logs/antismash_assembly/{sample_type}-{sample}.tsv"
#     benchmark: "benchmarks/antismash_assembly/{sample_type}-{sample}.tsv"
#     threads: 8
#     resources: mem_mb=90000, time_min=20000
#     shell:
#         """
#         antismash \
#             --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees \
#             --databases {params.db} \
#             --genefinding-tool prodigal-m \
#             --output-dir {output.dir} \
#             --cpus {threads} \
#             {input.genome} | tee {log}

#             #--genefinding-tool none \
#         """

rule antismash8_assembly:
    input:
        "data/omics/{sample_type}/{sample}/bakta_assembly",
        genome = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
        #gbk = "data/omics/{sample_type}/{sample}/genes/{sample}_GENES.gbk"
    output:
        dir = directory("data/omics/{sample_type}/{sample}/antismash8_assembly")
    params:
        db = "data/reference/antismash8_mibig4",
        genome = "data/omics/{sample_type}/{sample}/bakta_assembly/final.contigs.renamed.gbff"
    conda: "config/conda_yaml/antismash8.yaml"
    log: "logs/antismash8_assembly/{sample_type}__{sample}.tsv"
    benchmark: "benchmarks/antismash8_assembly/{sample_type}-{sample}.tsv"
    threads: 1
    resources: mem_mb=100000, time_min=14400
    priority: 5
    shell:
        """
        antismash \
            --cb-general --cb-knownclusters --cb-subclusters --asf --pfam2go --smcog-trees --cc-mibig --tfbs \
            -t bacteria \
            --databases {params.db} \
            --output-dir {output.dir} \
            --cpus {threads} \
            --genefinding-tool none \
            --no-abort-on-invalid-records \
            {params.genome} | tee {log}

            #--genefinding-tool error \
            #--genefinding-gff3  \
            #--genefinding-tool prodigal-m \
            
        """

rule antismash_assembly_summary:
    input:
        "data/omics/{sample_type}/{sample}/antismash{version}_assembly"
    output:
        done = touch("data/omics/{sample_type}/{sample}/.done-antismash{version}_assembly_summary")
    params:
        count_script = "code/multismash/workflow/scripts/count_regions_single.py",
        summarize_script = "code/multismash/workflow/scripts/tabulate_regions_single.py",
        counts = "data/omics/{sample_type}/{sample}/antismash{version}_assembly/summaries/counts.tsv",
        region_summary = "data/omics/{sample_type}/{sample}/antismash{version}_assembly/summaries/region_summary.tsv"
    log: "logs/antismash_assembly_summary/AS{version}-{sample_type}-{sample}.tsv"
    benchmark: "benchmarks/antismash_assembly_summary/AS{version}-{sample_type}-{sample}.tsv"
    resources: mem_mb=16000, time_min=120
    priority: 6
    shell:
        """
        mkdir -p $(dirname {params.counts})

        python3 $BASE/{params.count_script} {input} {params.counts} | tee {log}
        python3 $BASE/{params.summarize_script} {input} {params.region_summary} | tee -a {log}
        """

rule ref_read_mapping:
    input:
        f_reads = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_reads = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        ref = "data/reference/blast_queries/{ref_seqs}.fasta"
    output:
        temp_bam = temp("data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_mapped_temp.bam"),
        sam = temp("data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_mapped.sam"),
        unsorted_bam = temp("data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_mapped_unsorted.bam"),
        bam = "data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_mapped.bam"
    conda: "config/conda_yaml/minimap2.yaml"
    log: "logs/ref_read_mapping/{sample_type}-{sample}.{ref_seqs}.log"
    benchmark: "benchmarks/ref_read_mapping/{sample_type}-{sample}.{ref_seqs}.tsv"
    threads: 8
    resources:
    shell:
        """
        minimap2 \
            -ax sr \
            -t {threads} \
            --secondary=no \
            {input.ref} \
            {input.f_reads} {input.r_reads} > {output.sam}

        samtools view -bS {output.sam} > {output.temp_bam}
        
        filterBam \
            --in {output.temp_bam} \
            --out {output.unsorted_bam} \
            --minCover 50 \
            --minId 80
        
        samtools sort -o {output.bam} -@ {threads} {output.unsorted_bam}
        samtools index -@ {threads} {output.bam}
        """

rule ref_read_mapping_pileup:
    input:
        bam = "data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_mapped.bam",
        ref = "data/reference/blast_queries/{ref_seqs}.fasta"
    output:
        pileup = "data/omics/{sample_type}/{sample}/ref_read_mapping/{ref_seqs}_pileup.txt"
    conda: "config/conda_yaml/minimap2.yaml"
    log: "logs/ref_read_mapping_pileup/{sample_type}-{sample}.{ref_seqs}.log"
    benchmark: "benchmarks/ref_read_mapping_pileup/{sample_type}-{sample}.{ref_seqs}.tsv"
    resources:
    shell:
        """
        samtools mpileup -f {input.ref} -o {output.pileup} {input.bam}
        """

rule contig_search:
    input:
        query="data/reference/blast_queries/{ref_seqs}.fasta",
        contigs="data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa"
    output:
        "data/omics/{sample_type}/{sample}/contig_search/{ref_seqs}.m8"
    params:
        tmp_results = "/tmp/{sample_type}/{sample}/contig_search/tmp_results_{ref_seqs}"
    conda: "config/conda_yaml/mmseqs.yaml"
    benchmark: "benchmarks/contig_search/{sample_type}_{sample}--{ref_seqs}.txt"
    log: "logs/contig_search/{sample_type}_{sample}--{ref_seqs}.log"
    threads: 24
    resources: mem_mb=120000, time_min=20000
    shell:
        """
        mkdir -p {params.tmp_results}

        mmseqs easy-search {input.query} {input.contigs} {output} {params.tmp_results} \
        --threads {threads} \
        --exhaustive-search \
        --search-type 3
        """

rule map_reads_to_microcystis_markers:
    input:
        f_reads = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_reads = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        ref = "data/reference/microcystis_markers/{marker}.fasta"
    output:
        temp_bam = temp("data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_mapped_temp.bam"),
        sam = temp("data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_mapped.sam"),
        bam = "data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_mapped.bam",
        unsorted_bam = temp("data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_mapped_unsorted.bam")
    params:
        min_cover = 25,
        min_id = 95
    conda: "config/conda_yaml/bwa.yaml"
    benchmark: "benchmarks/map_reads_to_microcystis_markers/{sample_type}_{sample}--{marker}.txt"
    log: "logs/map_reads_to_microcystis_markers/{sample_type}_{sample}--{marker}.log"
    threads: 4
    resources: mem_mb=16000
    shell:
        """
        mkdir -p $(dirname {output.bam})

        minimap2 \
            -ax sr \
            -t {threads} \
            --secondary=no \
            --sam-hit-only \
            {input.ref} \
            {input.f_reads} {input.r_reads} > {output.sam}

        samtools view -bS {output.sam} > {output.temp_bam}
        
        filterBam \
            --in {output.temp_bam} \
            --out {output.unsorted_bam} \
            --minCover {params.min_cover} \
            --minId {params.min_id}
        
        samtools sort -o {output.bam} -@ {threads} {output.unsorted_bam}
        samtools index -@ {threads} {output.bam}
        """

rule summarize_marker_mapping:
    input:
        bam = "data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_mapped.bam",
        read_counts = "data/omics/{sample_type}/{sample}/reads/{sample}_read_count_fastp.tsv",
        marker_info = "data/reference/microcystis_markers/info/20240709_groupings.tsv"
    output:
        marker_summary = "data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_summary.tsv",
        clade_summary = "data/omics/{sample_type}/{sample}/microcystis_markers/{sample}--{marker}_clade-summary.tsv"
    params:
    resources: mem_mb=5000, time_min=60
    benchmark: "benchmarks/summarize_marker_mapping/{sample_type}_{sample}--{marker}.txt"
    log: "logs/summarize_marker_mapping/{sample_type}_{sample}--{marker}.log"
    container: "docker://eandersk/r_microbiome"
    shell:
        """
        $BASE/code/summarize_marker_gene_read_mapping.R \
            -i {input.bam} \
            --clade-summary {output.clade_summary} \
            --marker-summary {output.marker_summary} \
            --prefix {wildcards.sample} \
            --info {input.marker_info} \
            --read-counts {input.read_counts}
        """


rule build_coi_hmm:
    """
    Build a nucleotide HMM of the full-length COI gene from MIDORI2, for
    detecting COI amplicons.  Gets added to the combined amplicon HMM by
    code/make_amplicon_hmm_combined.sh.
    """
    input: "data/reference/midori2/GB273/MIDORI2_LONGEST_NUC_GB273_CO1_DADA2.fasta.gz"
    output: "data/reference/hmm_amplicons/coi/COI_mito.hmm"
    log: "logs/build_coi_hmm/COI_mito.log"
    conda: "config/conda_yaml/hmmer.yaml"
    threads: 16
    resources: mem_mb=16000, time_min=120
    shell:
        """
        logto {log}
        $BASE/code/build_coi_hmm.sh {input} {output} {threads}
        """


rule amplicon_hmm:
    input: "data/omics/amplicons/{sample}/reads/raw_{direc}_reads.fastq.gz"
    output:
        hmm_tbl = "data/omics/amplicons/{sample}/detect_region/tbl_{direc}.txt",
        full_out = "data/omics/amplicons/{sample}/detect_region/full_{direc}.txt",
    params:
        amplicon_hmm_db ="data/reference/hmm_amplicons/combined.hmm",
        outdir = subpath(input[0], parent=True),
    threads: 4
    resources: mem_mb=1000, time_min=60
    benchmark: "benchmarks/amplicon_hmm/{sample}_{direc}.txt"
    log: "logs/amplicon_hmm/{sample}_{direc}.log"
    conda: "config/conda_yaml/hmmer.yaml"
    shell:
        """
        logto {log}
        mkdir -p -- {params.outdir}
        num_workers=$(({threads} - 1))

        seqkit head -n 1000 {input} |
            seqkit fq2fa |
            nhmmscan --cpu ${{num_workers}} --tblout {output.hmm_tbl} {params.amplicon_hmm_db} - > {output.full_out}
        """

rule amplicon_hmm_summarize_r:
    """
    The original R-implemented hmm summary

    This is not used downstream but its output may be of interest for
    debugging.  So needs to be triggered manually.
    """
    input: rules.amplicon_hmm.output.hmm_tbl
    output: "data/omics/amplicons/{sample}/detect_region/{direc}_summary.tsv"
    resources: mem_mb=10000, time_min=500
    benchmark: "benchmarks/amplicon_hmm_summarize_r/{sample}_{direc}.txt"
    log: "logs/amplicon_hmm_summarize_r/{sample}_{direc}.log"
    container: "docker://eandersk/r_microbiome"
    shell:
        """
        logto {log}
        $BASE/code/summarize_hmmscan.R --input {input} --output {output}
        """

rule amplicon_hmm_summarize:
    input: rules.amplicon_hmm.output.hmm_tbl
    output: "data/omics/amplicons/{sample}/detect_region/{direc}_summary.json"
    resources: mem_mb=100, time_min=1
    benchmark: "benchmarks/amplicon_hmm_summarize/{sample}_{direc}.txt"
    log: "logs/amplicon_hmm_summarize/{sample}_{direc}.log"
    run: pypelib.amplicon.hmm_summarize.main(input[0], output[0], log=log)


def get_hmm_summaries(wc):
    """
    Input function to get the hmm summaries

    Wildcards need to contain sample_type and sample
    """
    runinfo = checkpoints.get_runinfo.get(**wc).output[0]
    match parse_runinfo(runinfo, 'library_layout'):
        case 'PAIRED':
            # This MUST have fwd first and rev second, this is what guess_target expects!
            return [
                str(rules.amplicon_hmm_summarize.output).format(direc='fwd', sample=wc['sample']),
                str(rules.amplicon_hmm_summarize.output).format(direc='rev', sample=wc['sample']),
            ]
        case 'SINGLE':
            return str(rules.amplicon_hmm_summarize.output).format(direc='single', sample=wc['sample'])
        case _:
            raise ValueError(f'unsupported library layout: {_}')

def get_guess_target_reads(wc):
    """
    Input function: raw paired reads (fwd, rev) for detecting targets by their
    primer sequences (ITS), nothing for single-ended data
    """
    runinfo = checkpoints.get_runinfo.get(**wc).output[0]
    if parse_runinfo(runinfo, 'library_layout') == 'PAIRED':
        return [
            f"data/omics/{wc.sample_type}/{wc.sample}/reads/raw_{direc}_reads.fastq.gz"
            for direc in ['fwd', 'rev']
        ]
    return []


rule amplicon_guess_target:
    input:
        summaries=get_hmm_summaries,
        stats = rules.raw_reads_stats.output.stats,
        reads = get_guess_target_reads,
    output:
        target_info = "data/omics/{sample_type}/{sample}/detect_region/target_info.json"
    resources: mem_mb=500, time_min=5
    log: "logs/amplicon_guess_target/{sample_type}_{sample}.log"
    run: pypelib.amplicon.guess_target.main(input.summaries, input.stats, output.target_info, fastqs=input.reads, log=log)


def get_target_info_files(wc):
    """
    input function for amplicon_collect_target_guesses

    Collects target info files for each amplicon sample in given dataset.
    """
    assignments=Path(str(rules.amplicon_dispatch.output.assignments).format(dataset=wc.dataset))
    if assignments.exists():
        # check for manual overrides
        skips = [
            sample for sample, group
            in pypelib.amplicon.dispatch.get_assignments(path=assignments).items()
            if group == pypelib.amplicon.dispatch.SKIP
        ]
    else:
        skips = []

    project_samples = Path("data/projects/") / wc.dataset / 'amplicons'
    target_info = rules.amplicon_guess_target.output.target_info
    ret = []
    for i in project_samples.glob("samp_*"):
        sample = i.name
        if sample in skips:
            continue

        accession_file = rules.get_sra_metadata.input.accession.format(sample_type='amplicons', sample=sample)
        try:
            with open(accession_file) as ifile:
                accn = parse_accession(ifile)
        except FileNotFoundError as e:
            pass
        else:
            if accn == 'missing':
                # accession is unavailable and not forthcoming, skip this
                # TODO: There may be other indicators for this condition e.g.
                # "NF" -- need to be standardized and documented
                continue

        ret.append(target_info.format(sample_type='amplicons', sample=i.name))
    if not ret:
        print(f'[WARNING] there are no symlinks to sample data at: {project_samples}')
    return ret

checkpoint amplicon_collect_target_guesses:
    input:
        get_target_info_files
    output:
        target_tab="data/projects/{dataset}/target_info.tsv"
    resources: mem_mb=100, time_min=5
    log: "logs/amplicon_collect_target_guesses/{dataset}.log"
    run: pypelib.amplicon.tabulate_targets.main(input, output=output.target_tab, log=log, **wildcards)

rule remove_primers_pe:
    input:
        target_info=rules.amplicon_guess_target.output.target_info,
        fwd=rules.get_reads_paired.output.fwd_reads,
        rev=rules.get_reads_paired.output.rev_reads,
    output:
        fwd="data/omics/{sample_type}/{sample}/reads/clean.fwd_reads.fastq.gz",
        rev="data/omics/{sample_type}/{sample}/reads/clean.rev_reads.fastq.gz",
    params:
        reads_dir = subpath(output.fwd, parent=True)
    resources: mem_mb=6000, time_min=20
    conda: "config/conda_yaml/cutadapt.yaml"
    benchmark: "benchmarks/remove_primers/{sample_type}_{sample}.tsv"
    log: "logs/remove_primers/{sample_type}-{sample}.log"
    run:
        pypelib.amplicon.remove_primers.main_paired(
            input.target_info,
            input.fwd,
            input.rev,
            output.fwd,
            output.rev,
            log=log,
            conda_env=conda_env,
        )

rule remove_primers_se:
    input:
        target_info=rules.amplicon_guess_target.output.target_info,
        single=rules.get_reads_single.output.single_reads,
    output:
        single="data/omics/{sample_type}/{sample}/reads/clean.single_reads.fastq.gz"
    params:
        reads_dir = subpath(output.single, parent=True)
    resources: mem_mb=6000, time_min=20
    conda: "config/conda_yaml/cutadapt.yaml"
    benchmark: "benchmarks/remove_primers/{sample_type}_{sample}.tsv"
    log: "logs/remove_primers/{sample_type}-{sample}.log"
    run:
        pypelib.amplicon.remove_primers.main_single(
            input.target_info,
            input.single,
            output.single,
            log=log,
            conda_env=conda_env,
        )

checkpoint amplicon_dispatch:
    input:
        target_tab = rules.amplicon_collect_target_guesses.output.target_tab
    output:
        assignments=update("data/projects/{dataset}/amplicon_target_assignments.tsv"),
        dada2_input="data/projects/{dataset}/amplicon_dada2_input.tsv",
    params:
        project_dir = subpath(output.assignments, parent=True)
    resources: mem_mb=100, time_min=2
    log: "logs/amplicon_dispatch/{dataset}.log"
    run:
        with logme(log):
            pypelib.amplicon.dispatch.make(
                input.target_tab,
                params.project_dir,
                out_assignments=output.assignments,
                out_dada2_input=output.dada2_input,
            )


rule hmm_summary_plots:
    input: rules.amplicon_dispatch.output.assignments
    output: pdf = "data/projects/{dataset}/hmm_summary_plots.pdf"
    params:
        project_dir = subpath(output.pdf, parent=True)
    run: pypelib.amplicon.hmm_summarize.multiplot(input[0], output=output.pdf)


# Splitting 16S and 18S reads of primer pairs that amplify both (515F-Y/926R),
# see config['amplicon_split_18S'] and pypelib/amplicon/split18S.py.  The 16S
# target is processed as usual, the split 18S reads as an extra dada2 target.
SPLIT_18S = config.get('amplicon_split_18S') or {}
SPLIT_18S_SPEC = (
    pypelib.amplicon.dispatch.target2spec(SPLIT_18S['target_18S']) if SPLIT_18S else None
)
SPLIT_18S_DIR = "data/projects/{dataset}/split_18S"


def get_split_18S_samples(wc):
    """ Samples of a dataset with reads to split, empty if none """
    if not SPLIT_18S:
        return []
    assignments = checkpoints.amplicon_dispatch.get(dataset=wc.dataset).output.assignments
    return pypelib.amplicon.split18S.get_split_samples(assignments, SPLIT_18S['targets'])


def get_split_18S_input(wc):
    """ Primer-trimmed reads of a sample, as dispatched for its 16S target """
    samples_file = checkpoints.amplicon_dispatch.get(dataset=wc.dataset).output.samples
    with open(samples_file) as ifile:
        for row in csv.DictReader(ifile, delimiter='\t'):
            if row['sample'] == wc.sample:
                return {'fwd': row['fwd_fastq'], 'rev': row['rev_fastq']}
    raise ValueError(f'{wc.sample} not in {samples_file}')


rule bbsplit_16S_18S_refs:
    """ Small 16S and 18S reference sets (one per genus) for read splitting """
    input:
        silva = config['amplicon_taxonomy_dbs']['16S_rRNA_bac'],
        pr2 = config['amplicon_taxonomy_dbs']['18S_rRNA_euk'],
    output:
        ref_16S = "data/reference/bbsplit/16S_18S/16S.fasta.gz",
        ref_18S = "data/reference/bbsplit/16S_18S/18S.fasta.gz",
    log: "logs/bbsplit_16S_18S_refs/refs.log"
    conda: "config/conda_yaml/hmmer.yaml"
    resources: mem_mb=4000, time_min=30
    shell:
        """
        logto {log}
        $BASE/code/build_bbsplit_16S_18S_refs.sh {input.silva} {input.pr2} {output.ref_16S} {output.ref_18S}
        """


rule bbsplit_16S_18S_index:
    input: rules.bbsplit_16S_18S_refs.output
    output: "data/reference/bbsplit/16S_18S/ref/genome/1/summary.txt"
    params: path = "data/reference/bbsplit/16S_18S"
    log: "logs/bbsplit_16S_18S_refs/index.log"
    conda: "config/conda_yaml/main.yaml"
    threads: 4
    resources: mem_mb=8000, time_min=30
    shell:
        """
        logto {log}
        bbsplit.sh -Xmx6g threads={threads} build=1 path={params.path} \
            ref_16S={input[0]} ref_18S={input[1]}
        """


rule amplicon_split_16S_18S:
    """
    Split the primer-trimmed reads of a sample into 16S and 18S, keeping the
    18S reads (the 16S target uses all reads as usual, 18S pairs don't merge)
    """
    input:
        unpack(get_split_18S_input),
        index = rules.bbsplit_16S_18S_index.output,
    output:
        fwd = SPLIT_18S_DIR + "/reads/{sample}_fwd.fastq.gz",
        rev = SPLIT_18S_DIR + "/reads/{sample}_rev.fastq.gz",
        refstats = SPLIT_18S_DIR + "/reads/{sample}_refstats.txt",
    params:
        path = rules.bbsplit_16S_18S_index.params.path,
    log: "logs/amplicon_split_16S_18S/{dataset}_{sample}.log"
    conda: "config/conda_yaml/main.yaml"
    threads: 4
    resources: mem_mb=4000, time_min=30
    shell:
        """
        logto {log}
        # local tmp dir, the split 16S reads are not kept (and NFS can't always rm -rf)
        tmp_dir=$(mktemp -d)
        trap 'rm -rf "$tmp_dir"' EXIT
        bbsplit.sh -Xmx3g threads={threads} path={params.path} \
            in={input.fwd} in2={input.rev} \
            basename=$tmp_dir/%_#.fastq.gz \
            ambiguous2=best refstats={output.refstats}
        # bbsplit writes no file if no reads go to a reference
        if [[ -f $tmp_dir/18S_1.fastq.gz ]]; then
            mv $tmp_dir/18S_1.fastq.gz {output.fwd}
            mv $tmp_dir/18S_2.fastq.gz {output.rev}
        else
            echo -n | gzip > {output.fwd}
            echo -n | gzip > {output.rev}
        fi
        """


def get_split_18S_reads(wc):
    files = {}
    for sample in get_split_18S_samples(wc):
        for key in ['fwd', 'rev', 'refstats']:
            path = getattr(rules.amplicon_split_16S_18S.output, key)
            files[f'{sample}_{key}'] = path.format(dataset=wc.dataset, sample=sample)
    return files


rule amplicon_split_18S_dispatch:
    """ Dispatch files (as by amplicon_dispatch) for the split 18S reads """
    input:
        unpack(get_split_18S_reads),
        assignments = rules.amplicon_dispatch.output.assignments,
        target_tab = rules.amplicon_collect_target_guesses.output.target_tab,
    output:
        assignments = SPLIT_18S_DIR + "/amplicon_target_assignments.tsv",
        samples = SPLIT_18S_DIR + "/amplicon_sample_info.tsv",
        target_tab = SPLIT_18S_DIR + "/target_info.tsv",
    resources: mem_mb=1000, time_min=10
    run:
        samples = get_split_18S_samples(wildcards)
        pypelib.amplicon.split18S.make(
            input.assignments,
            input.target_tab,
            SPLIT_18S['targets'],
            SPLIT_18S['target_18S'],
            reads_files={i: (input[f'{i}_fwd'], input[f'{i}_rev']) for i in samples},
            refstats_files={i: input[f'{i}_refstats'] for i in samples},
            min_pairs=int(SPLIT_18S.get('min_pairs', 100)),
            out_assignments=output.assignments,
            out_samples=output.samples,
            out_target_tab=output.target_tab,
        )


def concatenate_pairs(target_spec):
    """
    Should dada2 concatenate rather than merge read pairs for this target?

    Yes for the split 18S reads of 515F-Y/926R and for models listed in
    config['amplicon_concatenate_models'] (e.g. ITS, whose length varies and is
    often too long for the read pairs to overlap).
    """
    if target_spec == SPLIT_18S_SPEC:
        return True
    return target_spec.split('.')[0] in (config.get('amplicon_concatenate_models') or [])


def get_dada2_input(wc):
    """ collect input files needed for a dada2 job, those of the split 18S reads if applicable """
    dada2_input = checkpoints.amplicon_dispatch.get(**wc).output.dada2_input
    assignments = checkpoints.amplicon_dispatch.get(**wc).output.assignments
    fastq_files = pypelib.amplicon.dispatch.get_fastq_files(dada2_input, assignments, **wc)

    if wc.target_spec == SPLIT_18S_SPEC:
        split_out = rules.amplicon_split_18S_dispatch.output
        return {
            'assignments': split_out.assignments.format(dataset=wc.dataset),
            'dada2_input': split_out.samples.format(dataset=wc.dataset),  # FIXME: this won't have right format
            'fastq_files': fastq_files,
        }
    return {
        'assignments': rules.amplicon_dispatch.output.assignments.format(dataset=wc.dataset),
        'dada2_input': rules.amplicon_dispatch.output.dada2_input.format(dataset=wc.dataset),
        'fastq_files': fastq_files,
    }


rule amplicon_dada2_target:
    input: unpack(get_dada2_input)
    output:
        seqs = "data/projects/{dataset}/dada2.{target_spec}/rep_seqs.fasta",
        abund = "data/projects/{dataset}/dada2.{target_spec}/asv_table.tsv",
    params:
        outdir = subpath(output.abund, parent=True),
        quality_threshold=25,
        concatenate = lambda wc: '--concatenate' if concatenate_pairs(wc.target_spec) else '',
    log: "logs/dada2/{dataset}_{target_spec}.log"
    benchmark: "benchmarks/amplicon_dada2_target/{dataset}_{target_spec}.txt"
    container: "docker://eandersk/r_microbiome"
    threads: 16
    resources: mem_mb=50000, time_min=240
    shell:
        """
        logto {log}
        $BASE/code/ampliconTrunc.R \
            --quality {params.quality_threshold} \
            --outdir {params.outdir} \
            --assignments {input.assignments} \
            --input {input.dada2_input} \
            --cpus {threads} \
            {params.concatenate} \
            {wildcards.target_spec}
        status=$?
        if [[ $status -ne 0 ]]; then
            mv -v --backup=numbered -T -- {params.outdir} {params.outdir}_ERROR
            exit $?
        fi
        """

rule amplicon_asv_check:
    input: asvs = rules.amplicon_dada2_target.output.seqs
    output:
        alignments = "data/projects/{dataset}/dada2.{target_spec}/rep_seqs_hmm.txt",
        asvs = "data/projects/{dataset}/dada2.{target_spec}/asvs.fasta",
    params: hmm_db = "data/reference/hmm_amplicons/combined.hmm"
    log: "logs/dada2/{dataset}_{target_spec}_check.log"
    threads: 3
    resources: mem_mb=4000, time_min=30
    benchmark: "benchmarks/amplicon_asv_test/{dataset}_{target_spec}.txt"
    run:
        with logme(log):
            pypelib.amplicon.hmm_check_asvs.main(
                params.hmm_db,
                input.asvs,
                wildcards.target_spec,
                output.alignments,
                output.asvs,
                hmmr_threads=threads,
            )


rule amplicon_coi_asv_check:
    """
    Flag COI ASVs that are likely pseudogenes (NUMTs) or errors, by stop codons
    and length (frame shifts).  Does not filter the ASV table.
    """
    input: asvs = rules.amplicon_asv_check.output.asvs
    output: checks = "data/projects/{dataset}/dada2.{target_spec}/asv_coi_check.tsv"
    wildcard_constraints:
        target_spec = r"COI_mito\..+",
    log: "logs/amplicon_coi_asv_check/{dataset}_{target_spec}.log"
    container: "docker://eandersk/r_microbiome"
    resources: mem_mb=4000, time_min=30
    shell:
        """
        logto {log}
        $BASE/code/coi_asv_check.R --seqs {input.asvs} --out {output.checks}
        """


def get_taxonomy_db(target_spec):
    """
    Return the taxonomy reference DB path for a given target spec.

    Looks up the HMM model name prefix in config['amplicon_taxonomy_dbs'].
    To add taxonomy for a new marker (18S, ITS, COI, etc.) add an entry to
    config.yaml:

        amplicon_taxonomy_dbs:
          16S_rRNA_bac: data/reference/dada2/silva_nr99_v138.2_toSpecies_trainset.fa.gz
          18S_rRNA_euk: data/reference/dada2/pr2_version_5.1.1_SSU_dada2.fasta.gz

    If the DB's ranks differ from DADA2's default (Kingdom..Species), also add
    the rank names to config['amplicon_taxonomy_levels'], see get_taxonomy_levels().

    To avoid raising exceptions, in case of error return a non-existing path.
    """
    dbs = config.get('amplicon_taxonomy_dbs', {})
    for model_prefix, db_path in dbs.items():
        if target_spec.startswith(model_prefix + '.'):
            return db_path

    print(f'[ERROR] No matching amplicon taxonomy DB for {target_spec}')
    return '/doesnotexist'


def get_taxonomy_levels(target_spec):
    """
    Return comma-separated taxonomic rank names for a given target spec.

    Looks up the HMM model name prefix in config['amplicon_taxonomy_levels'],
    e.g. PR2 (18S) has 9 ranks:

        amplicon_taxonomy_levels:
          18S_rRNA_euk: Domain,Supergroup,Division,Subdivision,Class,Order,Family,Genus,Species

    Defaults to DADA2's Kingdom,Phylum,Class,Order,Family,Genus,Species.
    """
    levels = config.get('amplicon_taxonomy_levels') or {}
    for model_prefix, tax_levels in levels.items():
        if target_spec.startswith(model_prefix + '.'):
            return tax_levels
    return 'Kingdom,Phylum,Class,Order,Family,Genus,Species'


def get_taxonomy_mem_mb(target_spec):
    """
    Return memory (MB) for assigning taxonomy with the DB for a given target spec.

    DADA2's assignTaxonomy memory scales with the number of distinct lineages in
    the reference, e.g. MIDORI2 CO1 needed ~67 GB.  Looks up the HMM model name
    prefix in config['amplicon_taxonomy_mem_mb'], default 16000.
    """
    mems = config.get('amplicon_taxonomy_mem_mb') or {}
    for model_prefix, mem_mb in mems.items():
        if target_spec.startswith(model_prefix + '.'):
            return int(mem_mb)
    return 16000


def get_vsearch_taxonomy_setting(target_spec, key):
    """
    Get a setting from config['amplicon_taxonomy_vsearch'] for a target spec,
    by its HMM model name prefix
    """
    for model_prefix, settings in (config.get('amplicon_taxonomy_vsearch') or {}).items():
        if target_spec.startswith(model_prefix + '.'):
            return settings[key]
    raise ValueError(f'no vsearch taxonomy settings for {target_spec}')


# target specs (by model) that get taxonomy from vsearch instead of assignTaxonomy
VSEARCH_TAXONOMY_MODELS = '(?:{})\\.'.format(
    '|'.join(map(re.escape, config.get('amplicon_taxonomy_vsearch') or {})) or '(?!)'
)
VSEARCH_TAXONOMY_SPECS = VSEARCH_TAXONOMY_MODELS + '[^/]+'


rule amplicon_dada2_taxonomy:
    """Assign taxonomy to DADA2 ASVs using a configured reference database."""
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
    output:
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.seqs.tsv",
    wildcard_constraints:
        target_spec = f'(?!{VSEARCH_TAXONOMY_MODELS})[^/]+',
    params:
        ref = lambda wc: get_taxonomy_db(wc.target_spec),
        tax_levels = lambda wc: get_taxonomy_levels(wc.target_spec),
    log: "logs/amplicon_dada2_taxonomy/{dataset}_{target_spec}.log"
    benchmark: "benchmarks/amplicon_dada2_taxonomy/{dataset}_{target_spec}.txt"
    container: "docker://eandersk/r_microbiome"
    threads: 8
    resources:
        mem_mb = lambda wc: get_taxonomy_mem_mb(wc.target_spec),
        time_min = 120,
    shell:
        """
        logto {log}
        [[ -f "{params.ref}" ]] || {{ echo "[ERROR] No such file: {params.ref}"; exit 1; }}
        $BASE/code/dada2_assign_taxonomy.R \
            --ref {params.ref} \
            --seqs {input.seqs} \
            --out {output.taxonomy} \
            --cpus {threads} \
            --tax-levels {params.tax_levels}
        """

rule amplicon_vsearch_hits:
    """
    Global alignment of ASVs to the taxonomy DB, keeping the top hits, for
    targets where assignTaxonomy does poorly (e.g. COI, see
    amplicon_taxonomy_vsearch in the config)
    """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
    output:
        hits = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.vsearch_hits.tsv",
    wildcard_constraints:
        target_spec = VSEARCH_TAXONOMY_SPECS,
    params:
        ref = lambda wc: get_taxonomy_db(wc.target_spec),
        queries = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.vsearch_queries.fasta",
    log: "logs/amplicon_vsearch_hits/{dataset}_{target_spec}.log"
    benchmark: "benchmarks/amplicon_vsearch_hits/{dataset}_{target_spec}.txt"
    conda: "config/conda_yaml/hmmer.yaml"
    threads: 16
    resources: mem_mb=8000, time_min=120
    shell:
        """
        logto {log}
        [[ -f "{params.ref}" ]] || {{ echo "[ERROR] No such file: {params.ref}"; exit 1; }}
        # Search the parts of concatenated ASVs (joined by 10 Ns) separately, as
        # <ASV>|<part>, otherwise the Ns and the unsequenced gap between the
        # parts count against the identity
        seqkit seq -w 0 {input.seqs} \
            | awk '/^>/ {{id = substr($1, 2); next}}
                   {{n = split($0, parts, "NNNNNNNNNN")
                    for (i = 1; i <= n; i++) print ">" (n > 1 ? id "|" i : id) "\\n" parts[i]}}' \
            > {params.queries}
        vsearch --usearch_global {params.queries} \
            --db {params.ref} \
            --id 0.7 \
            --strand both \
            --maxaccepts 100 \
            --maxrejects 500 \
            --top_hits_only \
            --notrunclabels \
            --threads {threads} \
            --userfields query+id+target \
            --userout {output.hits}
        rm {params.queries}
        """


rule amplicon_vsearch_taxonomy:
    """ Consensus taxonomy of the vsearch top hits, with per-rank identity thresholds """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
        hits = rules.amplicon_vsearch_hits.output.hits,
    output:
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.seqs.tsv",
    wildcard_constraints:
        target_spec = VSEARCH_TAXONOMY_SPECS,
    params:
        tax_levels = lambda wc: get_taxonomy_levels(wc.target_spec),
        min_identity = lambda wc: get_vsearch_taxonomy_setting(wc.target_spec, 'min_identity'),
    log: "logs/amplicon_vsearch_taxonomy/{dataset}_{target_spec}.log"
    container: "docker://eandersk/r_microbiome"
    resources: mem_mb=4000, time_min=20
    shell:
        """
        logto {log}
        $BASE/code/vsearch_lca_taxonomy.R \
            --seqs {input.seqs} \
            --hits {input.hits} \
            --out {output.taxonomy} \
            --tax-levels {params.tax_levels} \
            --min-identity {params.min_identity}
        """


rule amplicon_dada2_taxonomy_polish:
    """
    Replace the sequences in the first column of the taxonomy assignment with ASV IDs
    """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.seqs.tsv",
    output:
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy.tsv",
    resources: mem_mb=1000, time_min=1
    # conda: "config/conda_yaml/snakemake.yaml"
    run: pypelib.amplicon.fix_taxonomy.main(input.seqs, input.taxonomy, output.taxonomy)


def get_organelle_setting(organelle, key):
    """ Get a setting for an organelle from config['amplicon_organelle_taxonomy'] """
    return config['amplicon_organelle_taxonomy'][organelle][key]


rule pr2_organelle_dada2_db:
    """
    Build a DADA2 training set of organelle (plastid or mitochondria) 16S
    sequences, labeled with their host taxonomy, from the PR2 merged table
    """
    input:
        merged = "data/reference/pr2/v{pr2_version}/pr2_version_{pr2_version}_merged.xlsx",
    output:
        db = "data/reference/dada2/pr2_version_{pr2_version}_{organelle}16S_dada2.fasta.gz",
    wildcard_constraints:
        organelle = "plastid|mitochondria",
    params:
        pr2_organelles = lambda wc: get_organelle_setting(wc.organelle, 'pr2_organelles'),
    log: "logs/pr2_organelle_dada2_db/{pr2_version}_{organelle}.log"
    container: "docker://eandersk/r_microbiome"
    resources: mem_mb=8000, time_min=30
    shell:
        """
        logto {log}
        $BASE/code/build_pr2_organelle_dada2.R \
            --merged {input.merged} \
            --organelles {params.pr2_organelles} \
            --out {output.db}
        """


rule amplicon_dada2_organelle_taxonomy:
    """
    Re-classify ASVs that SILVA calls chloroplast or mitochondria against PR2's
    organelle 16S sequences to get the eukaryotic host taxonomy
    """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
        taxonomy = rules.amplicon_dada2_taxonomy_polish.output.taxonomy,
        ref = lambda wc: get_organelle_setting(wc.organelle, 'db'),
    output:
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy_{organelle}.seqs.tsv",
    wildcard_constraints:
        organelle = "plastid|mitochondria",
    params:
        silva_rank = lambda wc: get_organelle_setting(wc.organelle, 'silva_rank'),
        silva_value = lambda wc: get_organelle_setting(wc.organelle, 'silva_value'),
        tax_levels = lambda wc: get_organelle_setting(wc.organelle, 'tax_levels'),
        subset = "data/projects/{dataset}/dada2.{target_spec}/taxonomy_{organelle}.query.fasta",
    log: "logs/amplicon_dada2_organelle_taxonomy/{dataset}_{target_spec}_{organelle}.log"
    benchmark: "benchmarks/amplicon_dada2_organelle_taxonomy/{dataset}_{target_spec}_{organelle}.txt"
    container: "docker://eandersk/r_microbiome"
    threads: 8
    resources: mem_mb=8000, time_min=60
    shell:
        """
        logto {log}
        # ASVs with the organelle assignment in the SILVA taxonomy
        awk -F'\\t' -v rank={params.silva_rank} -v val={params.silva_value} \
            'NR==1 {{for (i=1; i<=NF; i++) if ($i == rank) col = i; next}} col && $col == val {{print $1}}' \
            {input.taxonomy} \
            | awk 'NR==FNR {{keep[$1]; next}} /^>/ {{p = (substr($1, 2) in keep)}} p' - {input.seqs} \
            > {params.subset}

        if [[ -s {params.subset} ]]; then
            $BASE/code/dada2_assign_taxonomy.R \
                --ref {input.ref} \
                --seqs {params.subset} \
                --out {output.taxonomy} \
                --cpus {threads} \
                --tax-levels {params.tax_levels}
        else
            echo "No {params.silva_value} ASVs, writing empty taxonomy"
            echo "asv_id,{params.tax_levels}" | tr ',' '\\t' > {output.taxonomy}
        fi
        rm -f {params.subset}
        """


rule amplicon_dada2_organelle_taxonomy_polish:
    """
    Replace the sequences in the first column of the organelle taxonomy assignment with ASV IDs
    """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
        taxonomy = rules.amplicon_dada2_organelle_taxonomy.output.taxonomy,
    output:
        taxonomy = "data/projects/{dataset}/dada2.{target_spec}/taxonomy_{organelle}.tsv",
    wildcard_constraints:
        organelle = "plastid|mitochondria",
    resources: mem_mb=1000, time_min=1
    run: pypelib.amplicon.fix_taxonomy.main(input.seqs, input.taxonomy, output.taxonomy)


def get_dada2_output(wc):
    """
    input function: get dada2 output files for given dataset

    Derives output directory names from the distinct target (from first column)
    in sample listing.

    This will also check for missing target assignments and may raise a
    RuntimeError prompting to manually curate the target assignment file.
    """
    assignment_file = Path(checkpoints.amplicon_dispatch.get(**wc).output.assignments)
    assignments = pypelib.amplicon.dispatch.get_assignments(path=assignment_file)

    wc_str = ' '.join(f'{k}={v}' for k, v in wc.items())
    target_stats = Counter(assignments.values())
    print(f'[INFO] target assignments {target_stats}')
    if bad_count := target_stats.pop(pypelib.amplicon.dispatch.UNKNOWN, 0):
        print(
            f'[WARNING] ({wc_str}) There are {bad_count} samples that do not '
            f'have an amplicon target assigned.  Manual curation required for '
            f'{assignment_file}'
        )
    if skip_count := target_stats.pop(pypelib.amplicon.dispatch.SKIP, 0):
        print(f'[INFO]: [{wc_str}] {skip_count} samples got excluded from analysis')

    specs = sorted(set(target_stats))
    if SPLIT_18S and set(specs) & set(SPLIT_18S['targets']):  # FIXME: targets is now in specs format
        # extra dada2 job for the 18S reads of 16S+18S primer pairs
        specs.append(SPLIT_18S_SPEC)  # FIXME: convert into spec fmt first?
    if specs:
        print(f'{len(specs)} dada2 job(s) for wildcards: {wc_str}:')
        for i in specs:
            print(' ', i)
    else:
        print(f'[WARNING] no dada2 jobs for wildcards {wc_str} ???')
    files = {}
    for i in specs:
        files[i] = []
        for j in rules.amplicon_dada2_target.output:
            files[i].append(j.format(dataset=wc.dataset, target_spec=i))
        for j in rules.amplicon_asv_check.output:
            files[i].append(j.format(dataset=wc.dataset, target_spec=i))
        for j in rules.amplicon_dada2_taxonomy_polish.output:
            files[i].append(j.format(dataset=wc.dataset, target_spec=i))
        if i.startswith('COI_mito.'):
            for j in rules.amplicon_coi_asv_check.output:
                files[i].append(j.format(dataset=wc.dataset, target_spec=i))
        if i.startswith('16S_rRNA_bac.'):
            for organelle in config.get('amplicon_organelle_taxonomy') or {}:
                for j in rules.amplicon_dada2_organelle_taxonomy_polish.output:
                    files[i].append(j.format(dataset=wc.dataset, target_spec=i, organelle=organelle))
    return files

rule amplicon_pipeline_dataset:
    """ The top rule for the amplicon pipeline """
    input:
        unpack(get_dada2_output),
        assignments = rules.amplicon_dispatch.output.assignments,
    output: "data/projects/{dataset}/amplicon_pipeline_done"
    resources: mem_mb=100, time_min=2
    run:
        assignments = pypelib.amplicon.dispatch.get_assignments(path=input['assignments'])

        if pypelib.amplicon.dispatch.UNKNOWN in assignments.values():
            # got UNKNOWN -- rule will fail with missing output file
            out_suffix = '.INCOMPLETE'
        else:
            # OK -- make correct output file
            out_suffix = ''

        with open(output[0] + out_suffix, 'w') as ofile:
            ofile.write('** Target Accounting **\nassigned:\n')
            for k, v in Counter(assignments.values()).items():
                ofile.write(f'  {k}: {v}\n')
            ofile.write('dada2 out:\n')
            if target_specs := [i for i in input.keys() if i != 'assignments']:
                for target_spec in target_specs:
                    if target_spec == 'assignments':
                        continue
                    abund = rules.amplicon_dada2_target.output.abund.format(
                        dataset=wildcards.dataset,
                        target_spec=target_spec
                    )
                    with open(abund) as ifile:
                        # count rows (one per sample) w/o table header
                        num_rows = sum(1 for _ in ifile) - 1
                    ofile.write(f'  {target_spec}: {num_rows}\n')
            else:
                raise RuntimeError(
                    f'there is nothing to do; dispatch for {wildcards.dataset} '
                    f'did not make any target assignments'
                )


PICRUST2_TARGET_PREFIXES = ('16S_rRNA_bac', '16S_rRNA_arc')
""" target specs eligible for PICRUSt2 functional prediction """


rule amplicon_picrust2_prep:
    """ Make PICRUSt2 inputs: ASV fasta w/o header descriptions and ASV x sample table """
    input:
        seqs = rules.amplicon_asv_check.output.asvs,
        abund = rules.amplicon_dada2_target.output.abund,
    output:
        seqs = "data/projects/{dataset}/dada2.{target_spec}/picrust2/input/asvs.fasta",
        abund = "data/projects/{dataset}/dada2.{target_spec}/picrust2/input/asv_table.tsv",
    wildcard_constraints: target_spec = "16S_rRNA_(bac|arc)[^/]*"
    log: "logs/amplicon_picrust2_prep/{dataset}_{target_spec}.log"
    benchmark: "benchmarks/amplicon_picrust2_prep/{dataset}_{target_spec}.txt"
    container: "docker://eandersk/r_microbiome"
    resources: mem_mb=8000, time_min=30
    shell:
        """
        logto {log}
        $BASE/code/picrust2_prep.R \
            --seqs {input.seqs} \
            --abund {input.abund} \
            --out-seqs {output.seqs} \
            --out-abund {output.abund}
        """

rule amplicon_picrust2:
    """ PICRUSt2 functional prediction (EC, KO, MetaCyc pathways) for 16S ASVs """
    input:
        seqs = rules.amplicon_picrust2_prep.output.seqs,
        abund = rules.amplicon_picrust2_prep.output.abund,
    output:
        nsti = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/combined_marker_predicted_and_nsti.tsv.gz",
        ec = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz",
        ec_contrib = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/EC_metagenome_out/pred_metagenome_contrib.tsv.gz",
        ko = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
        ko_contrib = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/KO_metagenome_out/pred_metagenome_contrib.tsv.gz",
        path = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/pathways_out/path_abun_unstrat.tsv.gz",
        path_contrib = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/pathways_out/path_abun_contrib.tsv.gz",
        path_per_seq = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out/pathways_out/path_abun_unstrat_per_seq.tsv.gz",
    params:
        outdir = "data/projects/{dataset}/dada2.{target_spec}/picrust2/out",
    wildcard_constraints: target_spec = "16S_rRNA_(bac|arc)[^/]*"
    log: "logs/amplicon_picrust2/{dataset}_{target_spec}.log"
    benchmark: "benchmarks/amplicon_picrust2/{dataset}_{target_spec}.txt"
    conda: "config/conda_yaml/picrust2.yaml"
    threads: 16
    resources: mem_mb=64000, time_min=1440
    shell:
        """
        logto {log}
        # picrust2 refuses to write into an existing output directory
        rm -rf {params.outdir}
        status=0
        picrust2_pipeline.py \
            -s {input.seqs} \
            -i {input.abund} \
            -o {params.outdir} \
            -p {threads} \
            --stratified \
            --per_sequence_contrib \
            --verbose || status=$?
        if [[ $status -ne 0 ]]; then
            mv -v --backup=numbered -T -- {params.outdir} {params.outdir}_ERROR
            exit $status
        fi
        """


def get_picrust2_output(wc):
    """
    input function: get PICRUSt2 output files for the 16S targets of given dataset
    """
    specs = [
        i for i in get_dada2_output(wc)
        if i.startswith(PICRUST2_TARGET_PREFIXES)
    ]
    if not specs:
        print(f'[WARNING] no 16S bacterial/archaeal targets for PICRUSt2 in {wc.dataset}')
    return [
        j.format(dataset=wc.dataset, target_spec=i)
        for i in specs
        for j in rules.amplicon_picrust2.output
    ]

rule amplicon_picrust2_dataset:
    """ Target rule: PICRUSt2 for all 16S targets of a dataset """
    input: get_picrust2_output
    output: "data/projects/{dataset}/amplicon_picrust2_done"
    resources: mem_mb=100, time_min=2
    shell:
        """
        touch {output}  # datasets w/o 16S targets have no inputs
        for i in {input:q}; do echo "$i" >> {output}; done
        """

rule deeparg_ls: #this rule is using LS mode and annotated genes  
    input:
        genes="data/omics/{sample_type}/{sample}/genes/{sample}_GENES.fna"  # For sets 35, 41, 42
    output:
        predictions = "data/omics/{sample_type}/{sample}/deeparg/predictions.out.mapping.ARG"
    params:
        reference="data/reference/deeparg",
        output_prefix="data/omics/{sample_type}/{sample}/deeparg/predictions.out"
    benchmark: "benchmarks/deeparg_ls/{sample_type}_{sample}.txt"
    log: "logs/deeparg_ls/{sample_type}_{sample}.log"
    conda:
        "config/conda_yaml/deeparg.yml"
    resources:
        mem_mb=20000, time_min=10000
    shell:
        """
        deeparg predict \
            --model LS \
            -i {input.genes} \
            -o {params.output_prefix} \
            -d {params.reference} \
            --type nucl \
            --min-prob 0.8 \
            --arg-alignment-identity 30 \
            --arg-alignment-evalue 1e-10 \
            --arg-num-alignments-per-entry 1000 | tee {log}
        """


rule metaEuk:
    input:
        assembly = "data/omics/{sample_type}/{sample}/assembly/RNAspades/contigs.renamed.fasta"
    output: 
        done = touch("data/omics/{sample_type}/{sample}/metaeuk/.done"),
        aa_seqs = "data/omics/{sample_type}/{sample}/metaeuk/{sample}.fas",
        header_map = "data/omics/{sample_type}/{sample}/metaeuk/{sample}.headersMap.tsv",
        tax_res = "data/omics/{sample_type}/{sample}/metaeuk/{sample}_tax"
    conda:  "config/conda_yaml/metaeuk.yaml"
    params:
        #unirefDB = "/home/kiledal/scratch_gdick1/mmseqs_unirefdb/mmseqs2/uniref100",
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/metaeuk/{sample}",
        tmp_dir = "/home/kiledal/scratch_gdick1/metaEuk/{sample}",
        # tmp_dir = "/dev/shm/akiledal/mmseqs2",
        # tmp_fwd_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__rev.fastq.gz",
        #tmp_dir = "/scratch/kiledal/metaEuk/{sample}",
        # tmp_fwd_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__rev.fastq.gz"
        #tmp_dir = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/metaEuk/{sample_type}-{sample}.txt"
    log: "logs/metaEuk/{sample_type}-{sample}.log"
    threads: 32
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        mem_mb = 160000, time_min=20000
    shell:
        """
        export MMSEQS_NUM_THREADS={threads}
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/metaEuk/{wildcards.sample}
        
        mkdir -p $TMPDIR

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}
        
        metaeuk \
            easy-predict \
            --threads {threads} \
            --split-memory-limit 50G \
            {input.assembly} \
            {params.unirefDB} \
            {params.out_prefix} \
            $TMPDIR
            2>&1 | tee -a {log} &&

        metaeuk taxtocontig \
            $TMPDIR/latest/contigs \
            {output.aa_seqs} \
            {output.header_map} \
            {params.unirefDB} \
            {output.tax_res} \
            $TMPDIR \
            --majority 0.5 \
            --tax-lineage 1 \
            --lca-mode 2

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r $TMPDIR 2>&1 | tee -a {log}
        #printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

rule reads_unirefLCA_mmseqs_metaT:
    input:
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    output:
        report = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}_report"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        #unirefDB = "/home/kiledal/scratch_gdick1/mmseqs_unirefdb/mmseqs2/uniref100",
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
        # tmp_dir = "/dev/shm/akiledal/mmseqs2",
        # tmp_fwd_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__rev.fastq.gz",
        #tmp_dir = "/tmp/kiledal/mmseqs2/{sample}",
        # tmp_fwd_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__rev.fastq.gz"
        #tmp_dir = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}",
        #tmp_dir = "/scratch/kiledal/mmseqs_tmp/{sample}",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/reads_unirefLCA_mmseqs/{sample_type}-{sample}.txt"
    log: "logs/reads_unirefLCA_mmseqs/{sample_type}-{sample}.log"
    threads: 32
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        mem_mb = 160000, time_min=20000
    shell:
        """
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/mmseqs2/{wildcards.sample}
        
        mkdir -p $TMPDIR
        mkdir $(basename {params.out_prefix})

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        # Previous copied reads to temp space, but no longer think this is nescessary. Should be deleted.
        #cp {input.fwd_reads} {params.tmp_fwd_reads}
        #cp {input.rev_reads} {params.tmp_rev_reads}

        #mmseqs touchdb {params.unirefDB} # loads  the database into memory, only use in large memory systems / nodes
        
        mmseqs \
            easy-taxonomy \
            {input.fwd_reads} {input.rev_reads} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit 300G \
            2>&1 | tee -a {log}

            #{params.tmp_fwd_reads} {params.tmp_rev_reads} \
            # --db-load-mode 2 # this loads the database into memory, was an attempt to speed up on Great Lakes but limited memory & scratch space were limiting factors

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r {params.tmp_fwd_reads} {params.tmp_rev_reads} $TMPDIR 2>&1 | tee -a {log}
        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

# Single-end twin of reads_unirefLCA_mmseqs_metaT (easy-taxonomy treats the
# fwd/rev files as separate queries anyway, so this just passes one file)
rule reads_unirefLCA_mmseqs_metaT_single:
    input:
        single_end = single_end_gate,
        reads = "data/omics/{sample_type}/{sample}/reads/noDedup_decon_single_reads_fastp.fastq.gz"
    output:
        report = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}_report"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
    benchmark: "benchmarks/reads_unirefLCA_mmseqs/{sample_type}-{sample}.txt"
    log: "logs/reads_unirefLCA_mmseqs/{sample_type}-{sample}.log"
    threads: 32
    resources:
        mem_mb = 160000, time_min=20000
    shell:
        """
        export TMPDIR={params.tmp_dir}

        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/mmseqs2/{wildcards.sample}

        mkdir -p $TMPDIR
        mkdir $(basename {params.out_prefix})

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        mmseqs \
            easy-taxonomy \
            {input.reads} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit 300G \
            2>&1 | tee -a {log}

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

ruleorder: reads_unirefLCA_mmseqs_metaT_single > reads_unirefLCA_mmseqs_metaT

rule add_lineage_to_unirefLCAtax_metaT:
    input:
        db = ancient("data/reference/ncbi_tax"),
        report = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}_report"
    output: 
        inspect_w_lineage = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}_report_w_full_lineage",
        inspect_w_7_lev_lineage = "data/omics/{sample_type}/{sample}/uniref_readmap_noDedup/{sample}_report_w_standardized_lineage"
    conda: "config/conda_yaml/taxonkit.yaml"
    resources: mem_mb=10000, time_min=5440, mem_gb = 10
    log: "logs/unirefLCA_mmseqs_add_lineage/{sample_type}-{sample}.log"
    shell:
        """
        taxonkit lineage \
            {input.report} \
            --data-dir {input.db} \
            -i 5 \
            -o {output.inspect_w_lineage} 2>&1 | tee {log}

        taxonkit reformat \
            {output.inspect_w_lineage} \
            --data-dir {input.db} \
            -i 7 \
            -P \
            -o {output.inspect_w_7_lev_lineage} 2>&1 | tee -a {log}
        """

rule contig_unirefLCA_mmseqs_generic:
    input:
        contigs = "data/omics/{sample_type}/{sample}/assembly/{assembly}/contigs.renamed.fasta"
    output:
        report = "data/omics/{sample_type}/{sample}/assembly/{assembly}/{sample}_contig_report"
    conda:  "config/conda_yaml/mmseqs.yaml"
    params:
        #unirefDB = "/home/kiledal/scratch_gdick1/mmseqs_unirefdb/mmseqs2/uniref100",
        unirefDB = "data/reference/mmseqs2/uniref100",
        out_prefix = "data/omics/{sample_type}/{sample}/assembly/{assembly}/{sample}_contig",
        tmp_dir = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/tmp",
        # tmp_dir = "/dev/shm/akiledal/mmseqs2",
        # tmp_fwd_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/home/kiledal/scratch_gdick1/mmseqs/{sample}/{sample}__rev.fastq.gz",
        #tmp_dir = "/tmp/kiledal/mmseqs2/{sample}_contigs",
        #tmp_dir = "/scratch/kiledal/mmseqs2/{sample}_contigs",
        # tmp_fwd_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__fwd.fastq.gz",
        # tmp_rev_reads = "/tmp/kiledal/mmseqs2/{sample}/{sample}__rev.fastq.gz"
        #tmp_dir = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}",
        tmp_fwd_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__fwd.fastq.gz",
        tmp_rev_reads = "/old-geomicro/kiledal-extra/mmseqs_tmp/{sample}/{sample}__rev.fastq.gz"
    benchmark: "benchmarks/contig_unirefLCA_mmseqs_generic/{sample_type}-{sample}--{assembly}.txt"
    log: "logs/contig_unirefLCA_mmseqs_generic/{sample_type}-{sample}--{assembly}.log"
    threads: 32
    resources:
        #mem_mb = 1450000, time_min=20000, partition = "largemem"
        mem_mb = 160000, time_min=7200
    shell:
        """
        export TMPDIR={params.tmp_dir}
        
        # Different tmp dir if running on lab servers
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" || "${{HOSTNAME}}" == "alpena" ]] && export TMPDIR=/scratch/$USER/mmseqs2/{wildcards.sample}_contigs

        mkdir -p $TMPDIR

        # easy-taxonomy skips writing _lca.tsv if it already exists, so remove one left from a previous assembly
        rm -f {params.out_prefix}_lca.tsv

        # Log how much temp space is available, can cause job to fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #mmseqs touchdb {params.unirefDB} # loads the database into memory, only use in large memory systems / nodes

        mmseqs \
            easy-taxonomy \
            {input.contigs} \
            {params.unirefDB} \
            ./{params.out_prefix} \
            $TMPDIR \
            --lca-mode 3 \
            --orf-filter 1 \
            --orf-filter-s 3.5 \
            -s 4 \
            --tax-lineage 1 \
            --threads {threads} \
            --split-memory-limit $(echo "scale=0;({resources.mem_mb}*0.8)/1024" | bc)G \
            --db-load-mode 1 \
            2>&1 | tee -a {log}

            # --db-load-mode 2 # this loads the database into memory, was an attempt to speed up on Great Lakes but limited memory & scratch space were limiting factors

        # Prior to clearing temp files, log temp space to see if potential reason for fail
        printf "\nTemp directory storage available:\n" 2>&1 | tee -a {log}
        df -h $TMPDIR 2>&1 | tee -a {log}
        printf "\n\n" 2>&1 | tee -a {log}

        #rm -r {params.tmp_fwd_reads} {params.tmp_rev_reads} $TMPDIR 2>&1 | tee -a {log}
        rm -r $TMPDIR 2>&1 | tee -a {log}
        printf "Done, and deleted temp dir" 2>&1 | tee -a {log}
        """

rule plass:
    input:
        fwd_reads = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz"
    output:
        assembly = "data/omics/{sample_type}/{sample}/assembly/plass/assembly.faa",
    params:
        tmpdir = "/home/kiledal/scratch_gdick1/plass/{sample}"
    conda: "config/conda_yaml/plass.yaml"
    log: "logs/plass/{sample}-{sample_type}.log"
    benchmark: "benchmarks/plass/{sample}-{sample_type}.txt"
    threads: 24
    resources: mem_mb=120000, time_min=2880 # standard assemblies
    shell:
        """
        export TMPDIR={params.tmpdir}
        [[ "${{HOSTNAME}}" == "cayman" || "${{HOSTNAME}}" == "vondamm" ]] && export TMPDIR=/scratch/$USER/plass/{wildcards.sample}
        mkdir -p $TMPDIR

        plass assemble \
            --threads {threads} \
            {input.fwd_reads} \
            {input.rev_reads} \
            {output.assembly} \
            $TMPDIR
        """

rule kofam_scan_plass:
    input:
        genes = "data/omics/metatranscriptomes/{sample}/assembly/plass/assembly.faa",
        profile = "data/reference/kegg/kofamscan/profiles",
        ko_list = "data/reference/kegg/kofamscan/ko_list"
    output:
        ko_annot = "data/omics/metatranscriptomes/{sample}/assembly/plass/{sample}_kofam_results.txt"
    conda: "config/conda_yaml/kofamscan.yaml"
    #shadow: "shallow"
    benchmark: "benchmarks/kofam_scan_plass/{sample}.txt"
    log: "logs/kofam_scan_plass/{sample}.log"
    threads: 24
    resources: time_min = 20000, mem_mb = lambda wildcards, attempt: attempt * 100000
    shell:
        """
        exec_annotation \
            -o {output.ko_annot} \
            --format=detail-tsv \
            --cpu={threads}  \
            --profile {input.profile} \
            --tmp-dir=/tmp/{wildcards.sample}_kofamscan \
            --ko-list {input.ko_list} {input.genes} | tee {log}
        """


rule map_reads_to_plass:
    input:
        plass = "data/omics/metatranscriptomes/{sample}/assembly/plass/assembly.faa",
        fwd_reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_fwd_reads_fastp.fastq.gz",
        rev_reads = "data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_rev_reads_fastp.fastq.gz"
    output:
        interleaved = temp("data/omics/metatranscriptomes/{sample}/reads/noDedup_decon_interleaved_reads_fastp.fastq.gz"),
        temp_bam = temp("data/omics/metatranscriptomes/{sample}/assembly/plass/mapped_temp.bam"),
        sam = temp("data/omics/metatranscriptomes/{sample}/assembly/plass/mapped.sam"),
        unsorted_bam = temp("data/omics/metatranscriptomes/{sample}/assembly/plass/mapped_unsorted.bam"),
        bam = "data/omics/metatranscriptomes/{sample}/assembly/plass/mapped.bam",
        diamond_db = temp("data/omics/metatranscriptomes/{sample}/assembly/plass/diamond_db")
    conda: "config/conda_yaml/diamond_read_map.yaml"
    benchmark: "benchmarks/map_reads_to_plass/{sample}.txt"
    log: "logs/map_reads_to_plass/{sample}.log"
    threads: 24
    resources: time_min = 20000, mem_mb = lambda wildcards, attempt: attempt * 150000
    shell:
        """
        seqtk mergepe {input.fwd_reads} {input.rev_reads} > {output.interleaved}

        diamond makedb --in {input.plass} --db {output.diamond_db}

        # Step 2: Map metatranscriptomic reads to the PLASS assembly using DIAMOND (blastx mode) and output to SAM format
        diamond blastx -d {output.diamond_db} \
               -q {output.interleaved} \
               -o {output.sam} \
               --outfmt 101 \
               --max-target-seqs 1 \
               --evalue 1e-5 \
               --threads 8 \
               --sensitive

        # Convert sam to bam
        samtools view -bS {output.sam} > {output.temp_bam}
        
        # Filter mappings
        filterBam \
            --in {output.temp_bam} \
            --out {output.unsorted_bam} \
            --minCover 50 \
            --minId 80
        
        samtools sort -o {output.bam} -@ {threads} {output.unsorted_bam}
        samtools index -@ {threads} {output.bam}
        """

rule virsorter2:
    input:
        contigs = rules.rename_contigs.output.contigs
    output:
        #virsorter_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/virsorter2"),
        virsorter_done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.virsorter2_done")
    params:
        virsorter_dir = "data/projects/{project}/{sample_type}/{sample}/bins/virsorter2"
    #conda: "config/conda_yaml/virsorter.yaml"
    container: "docker://jiarong/virsorter:latest"
    benchmark: "benchmarks/virsorter2/{sample_type}-{project}__{sample}.txt"
    log: "logs/virsorter2/{sample_type}-{project}__{sample}.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 24000, time_min=4320 # standard samples
    priority: 3
    shell:
        """
        pwd
        virsorter run \
            -w {params.virsorter_dir} \
            -i {input.contigs} \
            --include-groups "dsDNAphage,ssDNA" \
            --min-length 1000 \
            -j {threads} \
            all > {log} 2>&1
        """

rule genomad:
    input:
        contigs = rules.rename_contigs.output.contigs
    output:
        genomad_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/genomad"),
        genomad_done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.genomad_done")
    params:
        db_path = "data/reference/genomad/genomad_db",
        splits = "8",
        out_prefix = "data/projects/{project}/{sample_type}/{sample}/bins/genomad"
    conda: "config/conda_yaml/genomad.yaml"
    benchmark: "benchmarks/genomad/{sample_type}-{project}__{sample}.txt"
    log: "logs/genomad/{sample_type}-{project}__{sample}.log"
    threads: 16
    resources: mem_mb = lambda wildcards, attempt: attempt * 32000, time_min=4320 # standard samples
    priority: 3
    shell:
        """
        genomad end-to-end \
            --splits {params.splits} \
            --threads {threads} \
            {input.contigs} \
            {output.genomad_dir} \
            {params.db_path} > {log} 2>&1

        # Remove the intermediates that --cleanup would have. geNomad's own cleanup (shutil.rmtree) crashes on NFS when
        # mmseqs2 still holds a file open (.nfs* placeholder -> "Directory not empty"), so do it here, retry once, and
        # never fail the job over leftover scratch files.
        pre=$(basename {input.contigs} .fa)
        out={output.genomad_dir}/$pre
        tmp="${{out}}_annotate/${{pre}}_mmseqs2
             ${{out}}_find_proviruses/${{pre}}_provirus_mmseqs2
             ${{out}}_find_proviruses/${{pre}}_provirus_mmseqs2_input.faa
             ${{out}}_find_proviruses/${{pre}}_provirus_aragorn_input.fna
             ${{out}}_nn_classification/${{pre}}_encoded_sequences
             ${{out}}_nn_classification/${{pre}}_encoded_proviruses"
        rm -rf $tmp 2>/dev/null || {{ sleep 60; rm -rf $tmp || echo "WARNING: could not remove all geNomad intermediates" >> {log}; }}
        """

rule gutsmash:
    input:
        "data/omics/{sample_type}/{sample}/bakta_assembly",
        genome = "data/omics/{sample_type}/{sample}/assembly/megahit_noNORM/final.contigs.renamed.fa",
    output:
        dir = directory("data/omics/{sample_type}/{sample}/gutsmash_assembly")
    params:
        db = "data/reference/antismash8_mibig4",
        genome = "data/omics/{sample_type}/{sample}/bakta_assembly/final.contigs.renamed.gbff"
    singularity: "docker://nmendozam/gutsmash"
    log: "logs/gutsmash/{sample_type}__{sample}.tsv"
    benchmark: "benchmarks/gutsmash/{sample_type}-{sample}.tsv"
    threads: 1
    resources: mem_mb=100000, time_min=14400
    shell:
        """
        run_gutsmash.py \
            --minimal \
            --cb-knownclusters \
            --enable-genefunctions \
            --cpus {threads} \
            --output-dir {output.dir} \
            {params.genome} | tee {log}
        """
        
rule seqkit_stats:
    input:
        fastq = "data/omics/{sample_type}/{sample}/reads/{reads}.fastq.gz"
    output:
        stats = "data/omics/{sample_type}/{sample}/reads/read_stats/{reads}.txt"
    conda: "config/conda_yaml/seqkit.yaml"
    benchmark: "benchmarks/seqkit_stats/{sample_type}-{sample}__{reads}.txt"
    log: "logs/seqkit_stats/{sample_type}_{sample}__{reads}.log"
    threads: 4
    resources: mem_mb=16000, time_min=1000 # standard samples
    priority: 3
    shell:
        """
        seqkit stats --all --tabular --threads {threads} {input.fastq} > {output.stats}
        """



rule sylph:
    input:
        f_seq = "data/omics/{sample_type}/{sample}/reads/decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/{sample_type}/{sample}/reads/decon_rev_reads_fastp.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = "data/omics/{sample_type}/{sample}/sylph/profile-{database}.tsv"
    params:
        mpa_prefix = "data/omics/{sample_type}/{sample}/sylph/"
    conda: "config/conda_yaml/sylph.yaml"
    benchmark: "benchmarks/sylph/{sample_type}-{sample}__{database}.txt"
    log: "logs/sylph/{sample_type}_{sample}__{database}.log"
    threads: 30
    resources: mem_mb=50000, time_min=1440, mem_gb = 40
    shell:
        """
        # Record metadata to the log file
        exec 2> {log}               # Redirect all stderr for this block to the log
        echo "Starting sylph for {wildcards.sample} using {wildcards.database}" >&2
        echo "Input reads: {input.f_seq}, {input.r_seq}" >&2
        
        # Run sylph profile
        sylph profile \
            {input.db} \
            -1 {input.f_seq} \
            -2 {input.r_seq} \
            -t {threads} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            > {output.profile} 2>> {log}

        # Run sylph-tax
        sylph-tax taxprof \
            {output.profile} \
            -t GTDB_r232 \
            -o {params.mpa_prefix}  2>> {log}
            
        echo "Finished sylph for {wildcards.sample}" >&2
        """

rule sylph_ribodeplete:
    input:
        f_seq = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_fwd_reads_fastp.fastq.gz",
        r_seq = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_rev_reads_fastp.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = "data/omics/{sample_type}/{sample}/sylph/ribodeplete_profile-{database}.tsv"
    params:
        mpa_prefix = "data/omics/{sample_type}/{sample}/sylph/"
    conda: "config/conda_yaml/sylph.yaml"
    benchmark: "benchmarks/sylph_ribodeplete/{sample_type}-{sample}__{database}.txt"
    log: "logs/sylph_ribodeplete/{sample_type}_{sample}__{database}.log"
    threads: 30
    resources: mem_mb=50000, time_min=1440, mem_gb = 40
    shell:
        """
        # Record metadata to the log file
        exec 2> {log}               # Redirect all stderr for this block to the log
        echo "Starting sylph (rRNA-depleted, non-deduplicated reads) for {wildcards.sample} using {wildcards.database}" >&2
        echo "Input reads: {input.f_seq}, {input.r_seq}" >&2

        # Run sylph profile
        sylph profile \
            {input.db} \
            -1 {input.f_seq} \
            -2 {input.r_seq} \
            -t {threads} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            > {output.profile} 2>> {log}

        # Run sylph-tax (output is named after the read file, so it won't collide with the standard sylph rule)
        sylph-tax taxprof \
            {output.profile} \
            -t GTDB_r232 \
            -o {params.mpa_prefix}  2>> {log}

        echo "Finished sylph for {wildcards.sample}" >&2
        """

# Single-end twins of sylph and sylph_ribodeplete (same profile names)
rule sylph_single:
    input:
        single_end = single_end_gate,
        reads = "data/omics/{sample_type}/{sample}/reads/decon_single_reads_fastp.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = "data/omics/{sample_type}/{sample}/sylph/profile-{database}.tsv"
    params:
        mpa_prefix = "data/omics/{sample_type}/{sample}/sylph/"
    conda: "config/conda_yaml/sylph.yaml"
    benchmark: "benchmarks/sylph/{sample_type}-{sample}__{database}.txt"
    log: "logs/sylph/{sample_type}_{sample}__{database}.log"
    threads: 30
    resources: mem_mb=50000, time_min=1440, mem_gb = 40
    shell:
        """
        # Record metadata to the log file
        exec 2> {log}               # Redirect all stderr for this block to the log
        echo "Starting sylph (single-end) for {wildcards.sample} using {wildcards.database}" >&2
        echo "Input reads: {input.reads}" >&2

        # Run sylph profile
        sylph profile \
            {input.db} \
            -r {input.reads} \
            -t {threads} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            > {output.profile} 2>> {log}

        # Run sylph-tax
        sylph-tax taxprof \
            {output.profile} \
            -t GTDB_r232 \
            -o {params.mpa_prefix}  2>> {log}

        echo "Finished sylph for {wildcards.sample}" >&2
        """

ruleorder: sylph_single > sylph

rule sylph_ribodeplete_single:
    input:
        single_end = single_end_gate,
        reads = "data/omics/{sample_type}/{sample}/reads/ribodeplete_noDedup_decon_single_reads_fastp.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = "data/omics/{sample_type}/{sample}/sylph/ribodeplete_profile-{database}.tsv"
    params:
        mpa_prefix = "data/omics/{sample_type}/{sample}/sylph/"
    conda: "config/conda_yaml/sylph.yaml"
    benchmark: "benchmarks/sylph_ribodeplete/{sample_type}-{sample}__{database}.txt"
    log: "logs/sylph_ribodeplete/{sample_type}_{sample}__{database}.log"
    threads: 30
    resources: mem_mb=50000, time_min=1440, mem_gb = 40
    shell:
        """
        # Record metadata to the log file
        exec 2> {log}               # Redirect all stderr for this block to the log
        echo "Starting sylph (single-end, rRNA-depleted, non-deduplicated reads) for {wildcards.sample} using {wildcards.database}" >&2
        echo "Input reads: {input.reads}" >&2

        # Run sylph profile
        sylph profile \
            {input.db} \
            -r {input.reads} \
            -t {threads} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            > {output.profile} 2>> {log}

        # Run sylph-tax (output is named after the read file, so it won't collide with the standard sylph rule)
        sylph-tax taxprof \
            {output.profile} \
            -t GTDB_r232 \
            -o {params.mpa_prefix}  2>> {log}

        echo "Finished sylph for {wildcards.sample}" >&2
        """

ruleorder: sylph_ribodeplete_single > sylph_ribodeplete

rule sylph_hifi:
    input:
        reads = "data/omics/{sample_type}/{sample}/reads/pacbio-hifi_reads.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = "data/omics/{sample_type}/{sample}/sylph/hifi_profile-{database}.tsv"
    params:
        mpa_prefix = "data/omics/{sample_type}/{sample}/sylph/"
    conda: "config/conda_yaml/sylph.yaml"
    benchmark: "benchmarks/sylph_hifi/{sample_type}-{sample}__{database}.txt"
    log: "logs/sylph_hifi/{sample_type}_{sample}__{database}.log"
    threads: 30
    resources: mem_mb=50000, time_min=1440, mem_gb = 40
    shell:
        """
        # Record metadata to the log file
        exec 2> {log}               # Redirect all stderr for this block to the log
        echo "Starting sylph (PacBio HiFi) for {wildcards.sample} using {wildcards.database}" >&2
        echo "Input reads: {input.reads}" >&2

        # Run sylph profile, single-end / long-read mode
        sylph profile \
            {input.db} \
            -r {input.reads} \
            -t {threads} \
            --estimate-unknown \
            --read-seq-id 99.5 \
            > {output.profile} 2>> {log}

        # Run sylph-tax
        sylph-tax taxprof \
            {output.profile} \
            -t GTDB_r232 \
            -o {params.mpa_prefix} \
            --overwrite 2>> {log}

        echo "Finished sylph (PacBio HiFi) for {wildcards.sample}" >&2
        """

rule eukcc:
    input:
        bins_linked = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins/.bins_linked",
        ref_db = "data/reference/eukccdb/eukcc2_db_ver_1.2"
    output:
        out_dir = directory("data/projects/{project}/{sample_type}/{sample}/bins/eukcc"),
        done = touch("data/projects/{project}/{sample_type}/{sample}/bins/.done_eukcc")
    params:
        bin_dir = "data/projects/{project}/{sample_type}/{sample}/bins/all_raw_bins"
    conda: "config/conda_yaml/eukcc.yaml" # Or your dedicated eukaryotic bin assessment environment
    benchmark: "benchmarks/eukcc/{sample_type}-{project}__{sample}.txt"
    log: "logs/eukcc/{sample_type}-{project}__{sample}.log"
    threads: 16
    resources: 
        mem_mb = 80000, 
        time_min = 1440
    priority: 4
    shell:
        """
        rm -rf {output.out_dir}
        
        eukcc folder \
            --threads {threads} \
            --db {input.ref_db} \
            --out {output.out_dir} \
            --suffix .fa \
            {params.bin_dir} > {log} 2>&1

        rm -rf {output.out_dir}/refine_workdir
        """
