###############################################################################
## Long-read metagenomes
##
## Read classes (PacBio HiFi/CLR, ONT R9/R10, ...) are defined in
## config/long_read_profiles.yaml; every class-specific setting comes from there,
## so a new sequencing technology is a new row in that table.
##
## Routing: a sample is long-read if it has reads/long_read_info.yaml (written by
## code/import.Rmd from the sample sheet's sequencing_type column) or a
## reads/{read_class}_reads.fastq.gz file. The read class is part of every path
## below, so Snakemake routes on file names alone (no checkpoints).
##
##   raw reads -> lr_class_check -> adapter trim -> chopper -> decontaminate
##     -> metaFlye / myloasm (per profile) -> polishing (legacy profiles)
##     -> rename -> assembly QC (QUAST, CheckM2 on long contigs, summary)
##     -> primary assembly: prodigal, kofam, eggNOG, geNomad, long-read mapping,
##        binning (incl. single-contig bins), CheckM/CheckM2, dRep, GTDB-Tk
##
## Main targets:
##   data/projects/{project}/{sample_type}/{sample}/.lr_{read_class}.done   one sample
##   data/projects/{project}/.lr_{sample_type}.done                         every long-read sample in a project
##   data/omics/{sample_type}/{sample}/assembly/{read_class}_assembly_summary.tsv  assemblies + QC only
###############################################################################

import yaml

LR_PROFILES_FILE = base_dir / "config" / "long_read_profiles.yaml"
LR_ASSEMBLERS = ["metaflye", "myloasm"]
_LR_REQUIRED = ["platform", "adapter_trim", "chopper_args", "minimap2_preset", "flye_flags", "assemblers",
                "primary_assembler", "polish"]
_LR_OPTIONAL = ["median_q", "myloasm_flags", "medaka_model", "spikein_ref", "sylph_args"]

with open(LR_PROFILES_FILE) as _f:
    LR_PROFILES = yaml.safe_load(_f)

for _rc, _p in LR_PROFILES.items():
    _where = f"{LR_PROFILES_FILE.name}: {_rc}"
    if _missing := [k for k in _LR_REQUIRED if k not in _p]:
        raise ValueError(f"{_where}: missing {', '.join(_missing)}")
    if _unknown := [k for k in _p if k not in _LR_REQUIRED + _LR_OPTIONAL]:
        raise ValueError(f"{_where}: unknown field(s) {', '.join(_unknown)}")
    if "median_q" in _p and not (isinstance(_p["median_q"], list) and len(_p["median_q"]) == 2):
        raise ValueError(f"{_where}: median_q must be [min, max]")
    if not isinstance(_p["assemblers"], list):
        raise ValueError(f"{_where}: assemblers must be a list, e.g. [metaflye, myloasm]")
    for _a in _p["assemblers"]:
        if _a not in LR_ASSEMBLERS:
            raise ValueError(f"{_where}: unknown assembler '{_a}'")
    if _p["primary_assembler"] not in _p["assemblers"]:
        raise ValueError(f"{_where}: primary assembler is not in its assemblers")
    # Optional text settings default to empty, so rules can pass them straight to the shell
    for _k in _LR_OPTIONAL:
        if _k != "median_q":
            _p[_k] = str(_p.get(_k) or "")

config.setdefault("long_read_binning_bam_dir", "/nosuchdirectory/no-such-file-{sample_type}-{project}-{sample}-{lr_assembly}")
config.setdefault("long_read_class_check", "fail")
config.setdefault("long_read_binners", ["metabat2", "maxbin", "semibin2"])
config.setdefault("long_read_multi_sample_coverage", True)
config.setdefault("chimera_check_min_contig_len", 300000)
config.setdefault("single_contig_bin_min_completeness", 70)
config.setdefault("single_contig_bin_max_contamination", 10)

wildcard_constraints:
    read_class = "|".join(re.escape(i) for i in LR_PROFILES),
    assembler = "|".join(LR_ASSEMBLERS),
    lr_assembly = "(?:{})_(?:{})".format("|".join(LR_ASSEMBLERS), "|".join(re.escape(i) for i in LR_PROFILES)),
    # Assemblies that get assembly QC: ours, plus JGI's metaFlye assembly when JGI delivered one
    lr_qc_assembly = "(?:{})_(?:{})|jgi_metaflye".format("|".join(LR_ASSEMBLERS), "|".join(re.escape(i) for i in LR_PROFILES)),

LR_SAMPLE = "data/omics/{sample_type}/{sample}"
LR_READS = LR_SAMPLE + "/reads"
LR_ASM = LR_SAMPLE + "/assembly/{assembler}_{read_class}"
LR_BINS = "data/projects/{project}/{sample_type}/{sample}/bins_{lr_assembly}"
LR_CONTIGS = LR_SAMPLE + "/assembly/{lr_assembly}/final.contigs.renamed.fa"


def lr_param(key):
    """Input/params function returning a profile setting for the read_class wildcard"""
    return lambda wc: LR_PROFILES[wc.read_class][key]


def lr_split_assembly(lr_assembly):
    assembler, read_class = lr_assembly.split("_", 1)
    return assembler, read_class


def lr_assembly_param(key):
    """Like lr_param, for rules that have the combined {lr_assembly} wildcard"""
    return lambda wc: LR_PROFILES[lr_split_assembly(wc.lr_assembly)[1]][key]


def lr_read_classes(sample_type, sample):
    """Long-read classes of a sample, from long_read_info.yaml and/or the raw read files present"""
    reads_dir = f"data/omics/{sample_type}/{sample}/reads"
    classes = set()
    info = f"{reads_dir}/long_read_info.yaml"
    if exists(info):
        with open(info) as f:
            classes.update((yaml.safe_load(f) or {}).get("read_classes", []))
    classes.update(rc for rc in LR_PROFILES if exists(f"{reads_dir}/{rc}_reads.fastq.gz"))
    unknown = classes - set(LR_PROFILES)
    if unknown:
        raise ValueError(f"{sample}: read class(es) {unknown} are not in config/long_read_profiles.yaml")
    return sorted(classes)


def lr_project_samples(project, sample_type="metagenomes"):
    """(sample, read_class) pairs for the long-read samples linked into a project"""
    pairs = []
    for sample_dir in sorted(glob(f"data/projects/{project}/{sample_type}/*")):
        sample = os.path.basename(sample_dir)
        for rc in lr_read_classes(sample_type, sample):
            pairs.append((sample, rc))
    return pairs


def lr_assemblies(wc):
    """All assemblies made for a sample's read class (assembler order as in the profile)"""
    return [f"{a}_{wc.read_class}" for a in LR_PROFILES[wc.read_class]["assemblers"]]


def lr_primary_assembly(read_class):
    return f"{LR_PROFILES[read_class]['primary_assembler']}_{read_class}"


###############################################################################
## Reads: download (SRA), class check, QC
###############################################################################

rule lr_get_sra_reads:
    """
    Download all long-read runs of an SRA sample (several flowcells/SMRT cells are allowed) and concatenate them.
    Only used when reads/accession exists; locally imported reads are placed by code/import.Rmd.
    """
    input:
        sra_metadata = lambda wc: ancient(rules.get_sra_metadata.output[0].format(**wc)) if exists(rules.get_sra_metadata.input.accession.format(**wc)) else [],
        info = ancient(LR_READS + "/long_read_info.yaml")
    output:
        reads = LR_READS + "/{read_class}_reads.fastq.gz",
        runs = LR_READS + "/{read_class}_sra_runs.json"
    params:
        tmp_dir = LR_READS + "/tmp_long_read_downloads_{read_class}"
    conda: "config/conda_yaml/kingfisher.yaml"
    log: "logs/lr_get_sra_reads/{sample_type}-{sample}-{read_class}.log"
    threads: 4
    resources: mem_mb=8000, time_min=2880, ncbi_api=1
    run:
        if not input.sra_metadata:
            raise RuntimeError(f"{output.reads} is missing and {wildcards.sample} has no reads/accession to download it from")
        pypelib.sra.set_api_key(config.get('ncbi_api_key'))
        data = pypelib.sra.get_entry(file=str(input.sra_metadata), multi=True, slow=True)
        runs = pypelib.sra.list_long_read_runs(data)
        if not runs:
            raise RuntimeError(f"{wildcards.sample}: no OXFORD_NANOPORE or PACBIO_SMRT runs in {input.sra_metadata}")
        expected = LR_PROFILES[wildcards.read_class]["platform"]
        for run in runs:
            if (expected == "ont") != ("NANOPORE" in run["platform"]):
                raise RuntimeError(f"{wildcards.sample}: SRA run {run['run']} is {run['platform']}, "
                                   f"but the sample's read class is {wildcards.read_class}")
        with open(output.runs, "w") as f:
            json.dump(runs, f, indent=4)
        run_ids = " ".join(r["run"] for r in runs)
        ncbi_api_key = config.get('ncbi_api_key', '')
        shell("""
            logto {log}
            [[ -n "{ncbi_api_key:q}" ]] && export NCBI_API_KEY={ncbi_api_key:q}
            rm -rf {params.tmp_dir}
            for run in {run_ids}; do
                kingfisher get \
                    --download-threads {threads} \
                    --extraction-threads {threads} \
                    --hide-download-progress \
                    -r $run \
                    -m ena-ftp prefetch aws-http aws-cp \
                    --output-format-possibilities fastq.gz \
                    --output-directory {params.tmp_dir}/$run \
                    --check-md5sums
            done
            # Long reads are single-ended; concatenate every run (gzip members concatenate into a valid gzip)
            cat {params.tmp_dir}/*/*.fastq.gz > {output.reads}.tmp
            mv {output.reads}.tmp {output.reads}
            rm -rf {params.tmp_dir}
        """)


# seqkit_stats' {reads}.txt pattern also matches read_stats/{read_class}_headers.txt; SLURM jobs that re-resolve
# a single job's DAG see both rules, so make the choice explicit
ruleorder: lr_read_stats > seqkit_stats

rule lr_read_stats:
    """Read length and quality summary (nanoq; read quality is the mean of per-base error probabilities) and a sample of
    read headers, for lr_class_check"""
    input:
        reads = LR_READS + "/{read_class}_reads.fastq.gz"
    output:
        stats = LR_READS + "/read_stats/{read_class}_nanoq.json",
        headers = LR_READS + "/read_stats/{read_class}_headers.txt"
    conda: "config/conda_yaml/nanoq.yaml"
    log: "logs/lr_read_stats/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_read_stats/{sample_type}-{sample}-{read_class}.txt"
    threads: 2
    resources: mem_mb=8000, time_min=1440
    shell:
        """
        logto {log}
        nanoq -i {input.reads} --stats --json > {output.stats}

        # First 1000 headers: basecaller model (ONT) and read naming (PacBio ccs vs. subreads)
        (set +o pipefail; zcat {input.reads} | head -n 4000 | awk 'NR % 4 == 1' > {output.headers})
        """


rule lr_class_check:
    """
    Check the declared read class against the reads themselves (median read quality, header platform and
    basecaller model, SRA platform). Fails on a mismatch unless config long_read_class_check is "warn", so
    mislabelled reads never reach an assembler with the wrong settings.
    """
    input:
        script = ancient("<code>/suggest_long_read_class.R"),
        profiles = ancient(str(LR_PROFILES_FILE)),
        stats = rules.lr_read_stats.output.stats,
        headers = rules.lr_read_stats.output.headers
    output:
        check = LR_READS + "/read_stats/{read_class}_class_check.tsv"
    params:
        info = lambda wc: f"--info=data/omics/{wc.sample_type}/{wc.sample}/reads/long_read_info.yaml" if exists(f"data/omics/{wc.sample_type}/{wc.sample}/reads/long_read_info.yaml") else "",
        mode = config["long_read_class_check"]
    container: "docker://eandersk/r_microbiome"
    log: "logs/lr_class_check/{sample_type}-{sample}-{read_class}.log"
    resources: mem_mb=16000, time_min=60
    shell:
        """
        logto {log}
        {input.script} \
            --stats={input.stats} \
            --headers={input.headers} \
            --profiles={input.profiles} \
            --declared={wildcards.read_class} \
            --sample={wildcards.sample} \
            {params.info} \
            --mode={params.mode} \
            --out={output.check}
        """


rule lr_trim_filter:
    """Adapter removal, then length/quality filtering (chopper), as the profile specifies:
      hifiadapterfilt  PacBio HiFi: drop reads that still contain SMRTbell adapter sequence
      porechop_abi     ONT: trim adapters (inferred ab initio, so older kits are handled) and split reads at middle adapters
      none             e.g. PacBio CLR subreads"""
    input:
        reads = LR_READS + "/{read_class}_reads.fastq.gz",
        check = rules.lr_class_check.output.check
    output:
        reads = temp(LR_READS + "/{read_class}_filtered_reads.fastq.gz")
    params:
        adapter_trim = lr_param("adapter_trim"),
        chopper_args = lr_param("chopper_args"),
        tmp_dir = LR_READS + "/.trim_filter_{read_class}"
    conda: "config/conda_yaml/long_read_qc.yaml"
    log: "logs/lr_trim_filter/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_trim_filter/{sample_type}-{sample}-{read_class}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 64000, time_min=4320
    shell:
        """
        logto {log}
        tmp={params.tmp_dir}
        rm -rf $tmp; mkdir -p $tmp
        case "{params.adapter_trim}" in
            hifiadapterfilt)
                # works on <prefix>.fastq.gz in the working directory
                ln -s $(realpath {input.reads}) $tmp/reads.fastq.gz
                (cd $tmp && hifiadapterfilt.sh -p reads -t {threads} -o filtered)
                cat $tmp/filtered/reads.stats
                trimmed=$tmp/filtered/reads.filt.fastq.gz ;;
            porechop_abi)
                # prints its ab initio progress to stdout, so the reads go to a file
                porechop_abi --ab_initio -i {input.reads} -t {threads} --temp_dir $tmp/abi_tmp --format fastq -o $tmp/trimmed.fastq
                trimmed=$tmp/trimmed.fastq ;;
            ""|none)
                trimmed={input.reads} ;;
            *)
                echo "long_read_profiles.yaml: unknown adapter_trim '{params.adapter_trim}'" >&2; exit 1 ;;
        esac
        chopper -i $trimmed {params.chopper_args} --threads {threads} | pigz -p {threads} > {output.reads}
        rm -rf $tmp
        """


def lr_contaminant_ref(wc):
    spike = LR_PROFILES[wc.read_class]["spikein_ref"]
    if not spike:
        return rules.get_contaminants.output.human_genome
    return f"data/reference/contaminants/human_and_{spike}.fa.gz"


rule lr_contaminant_ref_with_spikein:
    """Human genome plus a spike-in genome from NCBI nucleotide (e.g. NC_001416.1, lambda phage, which covers ONT's DNA
    control strand)"""
    input:
        human = rules.get_contaminants.output.human_genome
    output: "data/reference/contaminants/human_and_{accession}.fa.gz"
    wildcard_constraints:
        accession = r"[A-Z]{1,2}_?[0-9]+\.[0-9]+"
    resources: mem_mb=2000, time_min=60
    shell:
        """
        wget -O {output}.spike.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={wildcards.accession}&rettype=fasta&retmode=text"
        grep -q '^>' {output}.spike.fa
        (cat {input.human}; gzip -c {output}.spike.fa) > {output}
        rm {output}.spike.fa
        """


rule lr_remove_contaminants:
    """Remove human (and spike-in) reads with minimap2, using the profile's preset"""
    input:
        reads = rules.lr_trim_filter.output.reads,
        ref = lr_contaminant_ref
    output:
        reads = LR_READS + "/{read_class}_decon_reads.fastq.gz"
    params:
        preset = lr_param("minimap2_preset")
    conda: "config/conda_yaml/minimap2.yaml"
    log: "logs/lr_remove_contaminants/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_remove_contaminants/{sample_type}-{sample}-{read_class}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 32000, time_min=2880
    shell:
        """
        # Keep only unmapped primary records (-f 4, and -F 0x900 to drop secondary/supplementary)
        minimap2 -t {threads} -ax {params.preset} {input.ref} {input.reads} 2> {log} | \
            samtools fastq -f 4 -F 0x900 - 2>> {log} | \
            bgzip -@ {threads} > {output.reads}
        """


rule lr_read_qc:
    """Read QC target: class check plus seqkit stats on the raw and decontaminated reads"""
    input:
        check = rules.lr_class_check.output.check,
        raw_stats = LR_READS + "/read_stats/{read_class}_reads.txt",
        decon_stats = LR_READS + "/read_stats/{read_class}_decon_reads.txt"
    output: touch(LR_READS + "/read_stats/.{read_class}_qc.done")
    localrule: True


###############################################################################
## Assembly
###############################################################################

def lr_check_assembler(assembler):
    def fn(wc):
        if assembler not in LR_PROFILES[wc.read_class]["assemblers"]:
            raise ValueError(f"{assembler} is not an assembler for {wc.read_class} reads (config/long_read_profiles.yaml)")
        return f"data/omics/{wc.sample_type}/{wc.sample}/reads/{wc.read_class}_decon_reads.fastq.gz"
    return fn


rule lr_assemble_metaflye:
    input:
        reads = lr_check_assembler("metaflye")
    output:
        contigs = LR_SAMPLE + "/assembly/metaflye_{read_class}/assembly.fasta",
        assembly_info = LR_SAMPLE + "/assembly/metaflye_{read_class}/assembly_info.txt",
        graph = LR_SAMPLE + "/assembly/metaflye_{read_class}/assembly_graph.gfa"
    params:
        out_dir = LR_SAMPLE + "/assembly/metaflye_{read_class}",
        # The read-type flag (first word of flye_flags) takes the read files as its argument, so it goes last; any other
        # flags (e.g. --read-error) go before it
        read_type = lambda wc: LR_PROFILES[wc.read_class]["flye_flags"].split()[0],
        extra = lambda wc: " ".join(LR_PROFILES[wc.read_class]["flye_flags"].split()[1:])
    conda: "config/conda_yaml/flye.yaml"
    log: "logs/lr_assemble_metaflye/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_assemble_metaflye/{sample_type}-{sample}-{read_class}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 100000, time_min=7200
    shell:
        """
        logto {log}
        flye --meta \
            --out-dir {params.out_dir} \
            --threads {threads} \
            {params.extra} \
            {params.read_type} {input.reads}
        """


rule lr_assemble_myloasm:
    input:
        reads = lr_check_assembler("myloasm")
    output:
        contigs = LR_SAMPLE + "/assembly/myloasm_{read_class}/assembly_primary.fa",
        graph = LR_SAMPLE + "/assembly/myloasm_{read_class}/final_contig_graph.gfa"
    params:
        out_dir = LR_SAMPLE + "/assembly/myloasm_{read_class}",
        flags = lr_param("myloasm_flags")
    conda: "config/conda_yaml/myloasm.yaml"
    log: "logs/lr_assemble_myloasm/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_assemble_myloasm/{sample_type}-{sample}-{read_class}.txt"
    threads: 32
    # samp_12123 (2.6 GB HiFi reads) peaked at 32 GB in the pilot; scale up on retry
    resources: mem_mb=lambda wc, attempt: attempt * 60000, time_min=4320
    shell:
        """
        logto {log}
        # --clean-dir skips the large binary_temp/ dump, which is only needed to resume a failed run
        myloasm {input.reads} \
            -o {params.out_dir} \
            -t {threads} \
            {params.flags} \
            --clean-dir
        """


LR_RAW_ASSEMBLY = {
    "metaflye": "assembly.fasta",
    "myloasm": "assembly_primary.fa",
}


def lr_polish_input(wc):
    """Racon round 1 polishes the assembler's output; later rounds polish the previous round"""
    round_n = int(wc.round)
    asm = f"data/omics/{wc.sample_type}/{wc.sample}/assembly/{wc.assembler}_{wc.read_class}"
    if round_n == 1:
        return f"{asm}/{LR_RAW_ASSEMBLY[wc.assembler]}"
    return f"{asm}/polish/racon_{round_n - 1}.fasta"


rule lr_polish_racon:
    input:
        contigs = lr_polish_input,
        reads = LR_READS + "/{read_class}_decon_reads.fastq.gz"
    output:
        contigs = LR_ASM + "/polish/racon_{round}.fasta",
        paf = temp(LR_ASM + "/polish/racon_{round}.paf")
    wildcard_constraints:
        round = "[12]"
    params:
        preset = lr_param("minimap2_preset")
    conda: "config/conda_yaml/racon.yaml"
    log: "logs/lr_polish_racon/{sample_type}-{sample}-{assembler}_{read_class}-{round}.log"
    benchmark: "benchmarks/lr_polish_racon/{sample_type}-{sample}-{assembler}_{read_class}-{round}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 120000, time_min=4320
    shell:
        """
        logto {log}
        minimap2 -t {threads} -x {params.preset} {input.contigs} {input.reads} > {output.paf}
        # -u keeps contigs that no reads aligned to, so polishing never drops contigs
        racon -t {threads} -u {input.reads} {output.paf} {input.contigs} > {output.contigs}
        """


rule lr_polish_medaka:
    input:
        contigs = LR_ASM + "/polish/racon_2.fasta",
        reads = LR_READS + "/{read_class}_decon_reads.fastq.gz"
    output:
        contigs = LR_ASM + "/polish/medaka/consensus.fasta"
    params:
        out_dir = LR_ASM + "/polish/medaka",
        model = lr_param("medaka_model")
    conda: "config/conda_yaml/medaka.yaml"
    log: "logs/lr_polish_medaka/{sample_type}-{sample}-{assembler}_{read_class}.log"
    benchmark: "benchmarks/lr_polish_medaka/{sample_type}-{sample}-{assembler}_{read_class}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 64000, time_min=7200
    shell:
        """
        logto {log}
        # Run on CPU: a shared or busy GPU runs out of memory (and the SLURM nodes have none)
        export CUDA_VISIBLE_DEVICES=""
        medaka_consensus \
            -i {input.reads} \
            -d {input.contigs} \
            -o {params.out_dir} \
            -t {threads} \
            -m {params.model} \
            -f
        """


def lr_final_contigs(wc):
    """The assembly to rename: polished when the profile asks for polishing; JGI's as delivered"""
    if wc.lr_qc_assembly == "jgi_metaflye":
        return f"data/omics/{wc.sample_type}/{wc.sample}/assembly/jgi_metaflye/assembly.contigs.fa"
    assembler, read_class = lr_split_assembly(wc.lr_qc_assembly)
    asm = f"data/omics/{wc.sample_type}/{wc.sample}/assembly/{wc.lr_qc_assembly}"
    match LR_PROFILES[read_class]["polish"]:
        case "" | "none":
            return f"{asm}/{LR_RAW_ASSEMBLY[assembler]}"
        case "racon":
            return f"{asm}/polish/racon_2.fasta"
        case "racon_medaka":
            return f"{asm}/polish/medaka/consensus.fasta"
        case other:
            raise ValueError(f"long_read_profiles.yaml: unknown polish setting '{other}' for {read_class}")


def lr_flye_info(wc):
    """metaFlye's assembly_info.txt (coverage, circularity, multiplicity), joined into contigs_info.tsv"""
    if wc.lr_qc_assembly.startswith("metaflye_"):
        return f"data/omics/{wc.sample_type}/{wc.sample}/assembly/{wc.lr_qc_assembly}/assembly_info.txt"
    return []


use rule rename_contigs as lr_rename_contigs with:
    input:
        script = ancient("<code>/rename_contigs.R"),
        contigs = lr_final_contigs,
        flye_info = lr_flye_info
    output:
        contigs = LR_SAMPLE + "/assembly/{lr_qc_assembly}/final.contigs.renamed.fa",
        contig_info = LR_SAMPLE + "/assembly/{lr_qc_assembly}/contigs_info.tsv"
    params:
        extra_args = lambda wc, input: f"-f {input.flye_info}" if input.flye_info else ""
    log: "logs/lr_rename_contigs/{sample_type}-{sample}-{lr_qc_assembly}.log"


###############################################################################
## Assembly QC (every assembly, not only the primary)
###############################################################################

def lr_assemblies_for_quast(wc):
    """Renamed contigs of each assembly for the sample's read class, plus JGI's metaFlye if delivered"""
    base = f"data/omics/{wc.sample_type}/{wc.sample}/assembly"
    assemblies = {a: f"{base}/{a}/final.contigs.renamed.fa" for a in lr_assemblies(wc)}
    if exists(f"{base}/jgi_metaflye/assembly.contigs.fa"):
        assemblies["jgi_metaflye"] = f"{base}/jgi_metaflye/final.contigs.renamed.fa"
    return assemblies


rule lr_quast:
    input:
        assemblies = lambda wc: list(lr_assemblies_for_quast(wc).values())
    output:
        report = LR_SAMPLE + "/assembly/quast_{read_class}/report.tsv"
    params:
        out_dir = LR_SAMPLE + "/assembly/quast_{read_class}",
        labels = lambda wc: ",".join(lr_assemblies_for_quast(wc).keys())
    conda: "config/conda_yaml/quast.yaml"
    log: "logs/lr_quast/{sample_type}-{sample}-{read_class}.log"
    benchmark: "benchmarks/lr_quast/{sample_type}-{sample}-{read_class}.txt"
    threads: 8
    resources: mem_mb=60000, time_min=1440
    shell:
        """
        logto {log}
        quast.py {input.assemblies} \
            --labels {params.labels} \
            --min-contig 500 \
            -t {threads} \
            -o {params.out_dir}
        """


# The myloasm docs recommend running CheckM2 on individual long contigs to find strain chimeras, which show up as high
# contamination from duplicated marker genes. Contigs that score as near-complete genomes become single-contig bins.
rule lr_long_contigs_checkm2:
    input:
        contigs = LR_SAMPLE + "/assembly/{lr_qc_assembly}/final.contigs.renamed.fa",
        database = "data/reference/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
    output:
        contig_dir = directory(LR_SAMPLE + "/assembly/{lr_qc_assembly}/long_contigs"),
        report = LR_SAMPLE + "/assembly/{lr_qc_assembly}/checkm2_long_contigs/quality_report.tsv"
    params:
        min_len = config["chimera_check_min_contig_len"],
        out_dir = LR_SAMPLE + "/assembly/{lr_qc_assembly}/checkm2_long_contigs"
    conda: "config/conda_yaml/checkm2.yaml"
    log: "logs/lr_long_contigs_checkm2/{sample_type}-{sample}-{lr_qc_assembly}.log"
    benchmark: "benchmarks/lr_long_contigs_checkm2/{sample_type}-{sample}-{lr_qc_assembly}.txt"
    threads: 16
    resources: mem_mb=80000, time_min=1440
    shell:
        """
        logto {log}
        # One FASTA per contig >= min_len, named for the contig so CheckM2 reports it by name
        rm -rf {output.contig_dir}; mkdir -p {output.contig_dir}
        awk -v outdir={output.contig_dir} -v min_len={params.min_len} '
            function flush() {{ if (name != "" && length(seq) >= min_len) {{
                f = outdir "/" name ".fasta"; print ">" name > f; print seq > f; close(f) }} }}
            /^>/ {{ flush(); name = substr($1, 2); seq = ""; next }}
            {{ seq = seq $0 }}
            END {{ flush() }}' {input.contigs}
        echo "Contigs >= {params.min_len} bp: $(ls {output.contig_dir} | wc -l)"

        # CheckM2 errors out on an empty input dir, which is a legitimate result here
        if ls {output.contig_dir}/*.fasta >/dev/null 2>&1; then
            checkm2 predict \
                --threads {threads} \
                --input {output.contig_dir} \
                --extension .fasta \
                --database_path {input.database} \
                --force \
                --output-directory {params.out_dir}
        else
            mkdir -p {params.out_dir}
            printf 'Name\\tCompleteness\\tContamination\\n' > {output.report}
        fi
        """


# Gene calling runs on every assembly (it is cheap), so the summary can compare coding density between assemblies:
# indel errors in noisy reads cause frameshifts, which lower coding density and shorten proteins.
use rule prodigal as lr_prodigal with:
    input:
        assembly = LR_SAMPLE + "/assembly/{lr_qc_assembly}/final.contigs.renamed.fa"
    output:
        proteins = LR_SAMPLE + "/assembly/{lr_qc_assembly}/proteins/{sample}_PROTEINS.faa",
        genes = LR_SAMPLE + "/assembly/{lr_qc_assembly}/genes/{sample}_GENES.fna",
        gbk = LR_SAMPLE + "/assembly/{lr_qc_assembly}/genes/{sample}_GENES.gbk"
    log: "logs/lr_prodigal/{sample_type}-{sample}-{lr_qc_assembly}.log"
    benchmark: "benchmarks/lr_prodigal/{sample_type}-{sample}-{lr_qc_assembly}.txt"


rule lr_assembly_summary:
    input:
        script = ancient("<code>/summarize_long_read_assemblies.R"),
        quast = rules.lr_quast.output.report,
        contig_info = lambda wc: [f"{os.path.dirname(p)}/contigs_info.tsv" for p in lr_assemblies_for_quast(wc).values()],
        checkm2 = lambda wc: [f"{os.path.dirname(p)}/checkm2_long_contigs/quality_report.tsv" for p in lr_assemblies_for_quast(wc).values()],
        proteins = lambda wc: [f"{os.path.dirname(p)}/proteins/{wc.sample}_PROTEINS.faa" for p in lr_assemblies_for_quast(wc).values()]
    output:
        summary = LR_SAMPLE + "/assembly/{read_class}_assembly_summary.tsv",
        long_contigs = LR_SAMPLE + "/assembly/{read_class}_long_contig_quality.tsv"
    params:
        assemblies = lambda wc: ",".join(lr_assemblies_for_quast(wc).keys()),
        primary = lambda wc: lr_primary_assembly(wc.read_class),
        assembly_dir = LR_SAMPLE + "/assembly",
        min_completeness = config["single_contig_bin_min_completeness"],
        max_contamination = config["single_contig_bin_max_contamination"]
    container: "docker://eandersk/r_microbiome"
    log: "logs/lr_assembly_summary/{sample_type}-{sample}-{read_class}.log"
    resources: mem_mb=32000, time_min=120
    shell:
        """
        logto {log}
        {input.script} \
            --sample={wildcards.sample} \
            --read_class={wildcards.read_class} \
            --assembly_dir={params.assembly_dir} \
            --assemblies={params.assemblies} \
            --primary={params.primary} \
            --quast={input.quast} \
            --min_completeness={params.min_completeness} \
            --max_contamination={params.max_contamination} \
            --out={output.summary} \
            --long_contigs_out={output.long_contigs}
        """


###############################################################################
## Primary assembly: annotation (existing rules, scoped to the assembly)
###############################################################################

use rule kofam_scan as lr_kofam_scan with:
    input:
        genes = LR_SAMPLE + "/assembly/{lr_assembly}/proteins/{sample}_PROTEINS.faa",
        profile = "data/reference/kegg/kofamscan/profiles",
        ko_list = "data/reference/kegg/kofamscan/ko_list"
    output:
        ko_annot = LR_SAMPLE + "/assembly/{lr_assembly}/kofam_scan/{sample}_kofam_results.txt"
    benchmark: "benchmarks/lr_kofamscan/{sample_type}-{sample}-{lr_assembly}.txt"
    log: "logs/lr_kofamscan/{sample_type}-{sample}-{lr_assembly}.log"


use rule eggnog as lr_eggnog with:
    input:
        proteins = LR_SAMPLE + "/assembly/{lr_assembly}/proteins/{sample}_PROTEINS.faa",
        db = "data/reference/eggnog",
        sif = "data/reference/singularity/eggnog-mapper-3.0.0-beta6.sif"
    output:
        annotations = LR_SAMPLE + "/assembly/{lr_assembly}/eggnog/{sample}.emapper.annotations"
    params:
        out_dir = LR_SAMPLE + "/assembly/{lr_assembly}/eggnog"
    log: "logs/lr_eggnog/{sample_type}-{sample}-{lr_assembly}.log"
    benchmark: "benchmarks/lr_eggnog/{sample_type}-{sample}-{lr_assembly}.txt"


use rule bakta_proteins as lr_bakta_proteins with:
    input:
        proteins = LR_SAMPLE + "/assembly/{lr_assembly}/proteins/{sample}_PROTEINS.faa"
    output:
        dir = directory(LR_SAMPLE + "/assembly/{lr_assembly}/proteins/bakta")
    log: "logs/lr_bakta_proteins/{sample_type}-{sample}-{lr_assembly}.txt"
    benchmark: "benchmarks/lr_bakta_proteins/{sample_type}-{sample}-{lr_assembly}.tsv"


use rule genomad as lr_genomad with:
    input:
        contigs = LR_CONTIGS
    output:
        genomad_dir = directory(LR_BINS + "/genomad"),
        genomad_done = touch(LR_BINS + "/.genomad_done")
    params:
        db_path = "data/reference/genomad/genomad_db",
        splits = "8",
        out_prefix = LR_BINS + "/genomad"
    benchmark: "benchmarks/lr_genomad/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    log: "logs/lr_genomad/{sample_type}-{project}__{sample}-{lr_assembly}.log"


###############################################################################
## Primary assembly: read mapping and binning
###############################################################################

def lr_mapping_reads(wc):
    """
    Decontaminated long reads to map to an assembly: the sample's own reads, plus (by default) those of every other
    long-read sample in the project, for differential coverage. Each read set is mapped with its own class's preset,
    so projects mixing HiFi and ONT samples work.
    """
    if config["long_read_multi_sample_coverage"]:
        pairs = lr_project_samples(wc.project, wc.sample_type)
    else:
        pairs = [(wc.sample, rc) for rc in lr_read_classes(wc.sample_type, wc.sample)]
    return {f"{s}__{rc}": f"data/omics/{wc.sample_type}/{s}/reads/{rc}_decon_reads.fastq.gz" for s, rc in pairs}


rule lr_map_to_contigs:
    input:
        contigs = LR_CONTIGS,
        reads = lambda wc: list(lr_mapping_reads(wc).values())
    output:
        bam_dir = temp(directory(config["long_read_binning_bam_dir"]))
    params:
        # "name:preset:reads" triples, one BAM per read set
        jobs = lambda wc: " ".join(f"{name}:{LR_PROFILES[name.split('__')[1]]['minimap2_preset']}:{path}"
                                   for name, path in lr_mapping_reads(wc).items())
    conda: "config/conda_yaml/minimap2.yaml"
    log: "logs/lr_map_to_contigs/{sample_type}-{project}__{sample}-{lr_assembly}.log"
    benchmark: "benchmarks/lr_map_to_contigs/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    threads: 32
    resources: mem_mb=lambda wc, attempt: attempt * 64000, time_min=7200
    shell:
        """
        logto {log}
        mkdir -p {output.bam_dir}
        for job in {params.jobs}; do
            IFS=: read name preset reads <<< "$job"
            echo "Mapping $reads ($preset)"
            minimap2 -t {threads} -ax $preset {input.contigs} $reads | \
                samtools view -@ 4 -b -F 4 - | \
                samtools sort -@ 8 -m 2G -T {output.bam_dir}/$name.tmp -o {output.bam_dir}/$name.bam -
        done
        """


use rule index_contig_coverage as lr_index_contig_coverage with:
    input:
        bam_dir = config["long_read_binning_bam_dir"]
    output:
        index_done = touch(LR_BINS + "/.bam_indexed")
    params:
        bam = ""
    benchmark: "benchmarks/lr_index_contig_coverage/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


rule lr_contig_coverage:
    """Contig coverage across the project's long-read samples. Like contig_coverage, except for the MetaBAT-style table:
    coverm's metabat method (like jgi_summarize_bam_contig_depths) ignores reads under 97% identity, which drops nearly
    all PacBio CLR and much of ONT R9, so the table is built from coverm mean and variance instead (minimap2's alignment
    already filters spurious hits). MetaBAT2 and MaxBin2 both use it."""
    input:
        bam_dir = config["long_read_binning_bam_dir"],
        bam_index = rules.lr_index_contig_coverage.output.index_done
    output:
        coverage = LR_BINS + "/contig_coverage.tsv",
        coverage_full = LR_BINS + "/contig_coverage_all_stats.tsv",
        coverage_metabat = LR_BINS + "/metabat_style_contig_coverage.tsv"
    params:
        tmpdir = "tmp/coverm_contig_coverage/{sample}_{lr_assembly}"
    conda: "config/conda_yaml/coverm.yaml"
    log: "logs/lr_contig_coverage/{sample_type}-{project}__{sample}-{lr_assembly}.log"
    benchmark: "benchmarks/lr_contig_coverage/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    threads: 24
    resources: mem_mb=lambda wc, attempt: attempt * 50000, time_min=4320
    shell:
        """
        logto {log}
        export TMPDIR={params.tmpdir}
        mkdir -p $TMPDIR

        coverm contig -b {input.bam_dir}/*.bam -t {threads} --output-file {output.coverage}

        coverm contig -b {input.bam_dir}/*.bam -t {threads} \
            -m mean trimmed_mean covered_bases variance length count reads_per_base rpkm tpm \
            --output-file {output.coverage_full}

        # MetaBAT layout: contigName contigLen totalAvgDepth, then per BAM <bam> and <bam>-var
        coverm contig -b {input.bam_dir}/*.bam -t {threads} -m length mean variance --output-file $TMPDIR/len_mean_var.tsv
        awk -F'\\t' 'BEGIN {{OFS = "\\t"}}
            NR == 1 {{
                printf "contigName\\tcontigLen\\ttotalAvgDepth"
                for (i = 2; i <= NF; i += 3) {{ b = $(i + 1); sub(/ Mean$/, "", b); printf "\\t%s.bam\\t%s.bam-var", b, b }}
                printf "\\n"; next
            }}
            {{
                tot = 0; line = ""
                for (i = 2; i <= NF; i += 3) {{ tot += $(i + 1); line = line "\\t" $(i + 1) "\\t" $(i + 2) }}
                print $1, $2, tot line
            }}' $TMPDIR/len_mean_var.tsv > {output.coverage_metabat}

        rm -r {params.tmpdir}
        """


use rule metabat2 as lr_metabat2 with:
    input:
        contigs = LR_CONTIGS,
        bam_index = rules.lr_index_contig_coverage.output.index_done,
        bam_dir = config["long_read_binning_bam_dir"],
        coverm_depth = rules.lr_contig_coverage.output.coverage_metabat
    output:
        done = touch(LR_BINS + "/METABAT2/.done")
    params:
        bin_name = LR_BINS + "/METABAT2/metabat2"
    benchmark: "benchmarks/lr_metabat2/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule maxbin2_coverage as lr_maxbin2_coverage with:
    input:
        script = "<code>/create_maxbin_coverage.R",
        coverm_depth = rules.lr_contig_coverage.output.coverage_metabat
    output:
        depths_file = LR_BINS + "/maxbin/depths.txt"


use rule maxbin2 as lr_maxbin2 with:
    input:
        contigs = LR_CONTIGS,
        depth = rules.lr_maxbin2_coverage.output.depths_file
    output:
        done = touch(LR_BINS + "/maxbin/.done"),
        summary = LR_BINS + "/maxbin/maxbin.summary"
    params:
        bin_dir = LR_BINS + "/maxbin/maxbin"
    benchmark: "benchmarks/lr_maxbin/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule concoct as lr_concoct with:
    input:
        contigs = LR_CONTIGS,
        bam_index = rules.lr_index_contig_coverage.output.index_done,
        bam_dir = config["long_read_binning_bam_dir"]
    output:
        cut_contigs = LR_BINS + "/CONCOCT/cut_contigs_10K.fa",
        cut_contigs_bed = LR_BINS + "/CONCOCT/contigs_10K.bed",
        merged_clustering = LR_BINS + "/CONCOCT/output/clustering_merged.csv",
        cut_coverage = LR_BINS + "/CONCOCT/cut_coverage_table.tsv"
    params:
        outdir = LR_BINS + "/CONCOCT/output",
        bam = config["long_read_binning_bam_dir"] + "/*.bam"
    benchmark: "benchmarks/lr_concoct/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule semibin2_features as lr_semibin2_features with:
    input:
        contigs = LR_CONTIGS,
        bam_dir = config["long_read_binning_bam_dir"]
    output:
        data = LR_BINS + "/semibin2/data.csv",
        data_split = LR_BINS + "/semibin2/data_split.csv"
    params:
        out_dir = LR_BINS + "/semibin2"
    benchmark: "benchmarks/lr_semibin2_features/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    log: "logs/lr_semibin2_features/{sample_type}-{project}__{sample}-{lr_assembly}.log"


use rule semibin2 as lr_semibin2 with:
    input:
        contigs = LR_CONTIGS,
        data = rules.lr_semibin2_features.output.data,
        data_split = rules.lr_semibin2_features.output.data_split
    output:
        model = LR_BINS + "/semibin2/model.pt",
        contig_bins = LR_BINS + "/semibin2/contig_bins.tsv",
        done = touch(LR_BINS + "/semibin2/.done")
    params:
        out_dir = LR_BINS + "/semibin2",
        bin_mode = "bin_long"
    benchmark: "benchmarks/lr_semibin2/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    log: "logs/lr_semibin2/{sample_type}-{project}__{sample}-{lr_assembly}.log"


rule lr_single_contig_bins:
    """Long contigs that CheckM2 scores as near-complete genomes on their own, as a 'binner' for DAS_Tool and dRep"""
    input:
        contig_dir = LR_SAMPLE + "/assembly/{lr_assembly}/long_contigs",
        checkm2 = LR_SAMPLE + "/assembly/{lr_assembly}/checkm2_long_contigs/quality_report.tsv"
    output:
        done = touch(LR_BINS + "/singlecontig/.done"),
        bins = LR_BINS + "/singlecontig/single_contig_bins.tsv"
    params:
        bin_dir = LR_BINS + "/singlecontig",
        min_completeness = config["single_contig_bin_min_completeness"],
        max_contamination = config["single_contig_bin_max_contamination"]
    resources: mem_mb=4000, time_min=30
    shell:
        """
        rm -f {params.bin_dir}/*.fa
        mkdir -p {params.bin_dir}
        # CheckM2 rows passing the thresholds, looked up by column name
        awk -F'\\t' -v min_comp={params.min_completeness} -v max_cont={params.max_contamination} '
            NR == 1 {{ for (i = 1; i <= NF; i++) col[$i] = i; print; next }}
            $col["Completeness"] >= min_comp && $col["Contamination"] <= max_cont
            ' {input.checkm2} > {output.bins}
        # Copies, not links: standardize_bins.R hard-links bins into all_raw_bins
        tail -n +2 {output.bins} | cut -f1 | while read contig; do
            cp {input.contig_dir}/$contig.fasta {params.bin_dir}/$contig.fa
        done
        echo "Single-contig bins: $(tail -n +2 {output.bins} | wc -l)"
        """


LR_BINNER_DONE = {
    "metabat2": LR_BINS + "/METABAT2/.done",
    "maxbin": LR_BINS + "/maxbin/.done",
    "semibin2": LR_BINS + "/semibin2/.done",
    "concoct": LR_BINS + "/CONCOCT/output/clustering_merged.csv",
}
for _b in config["long_read_binners"]:
    if _b not in LR_BINNER_DONE:
        raise ValueError(f"config long_read_binners: unsupported binner '{_b}' (choose from {list(LR_BINNER_DONE)})")


use rule standardize_bins as lr_standardize_bins with:
    input:
        binners = [LR_BINNER_DONE[b] for b in config["long_read_binners"]] + [rules.lr_single_contig_bins.output.done],
        script = ancient("<code>/standardize_bins.R"),
        assembly = LR_CONTIGS,
        contig_info = LR_SAMPLE + "/assembly/{lr_assembly}/contigs_info.tsv"
    output:
        contig_bin_mapping = LR_BINS + "/contig_bins.rds",
        bin_info = LR_BINS + "/bins_prelim_info.tsv",
        bins_linked = LR_BINS + "/all_raw_bins/.bins_linked"
    params:
        sample = "{sample}",
        sample_dir = "data/projects/{project}/{sample_type}/{sample}",
        bins_dir = LR_BINS
    benchmark: "benchmarks/lr_standardize_bins/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule checkm_new_per_sample as lr_checkm with:
    input: rules.lr_standardize_bins.output.bins_linked
    output:
        results = LR_BINS + "/all_raw_bins/checkm.txt"
    params:
        in_dir = LR_BINS + "/all_raw_bins",
        out_dir = LR_BINS + "/all_raw_bins/checkm"
    benchmark: "benchmarks/lr_checkm/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule checkm2 as lr_checkm2 with:
    input: rules.lr_standardize_bins.output.bins_linked
    output:
        results = directory(LR_BINS + "/checkm2")
    params:
        in_dir = LR_BINS + "/all_raw_bins",
        database = "data/reference/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
    benchmark: "benchmarks/lr_checkm2/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule make_das_and_drep_inputs as lr_make_das_and_drep_inputs with:
    input:
        rules.lr_standardize_bins.output.bins_linked,
        rules.lr_checkm.output.results,
        contig_bin_mapping = rules.lr_standardize_bins.output.contig_bin_mapping,
        script = "<code>/make_das_and_drep_inputs.R"
    output:
        drep_bin_info = LR_BINS + "/bins_for_drep/genome_info.csv",
        drep_bins_linked = LR_BINS + "/bins_for_drep/.bins_linked"
    params:
        sample_dir = "data/projects/{project}/{sample_type}/{sample}",
        bins_dir = LR_BINS
    benchmark: "benchmarks/lr_make_das_and_drep_inputs/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule dastool_new as lr_dastool with:
    input:
        contigs = LR_CONTIGS,
        drep_inputs = rules.lr_make_das_and_drep_inputs.output.drep_bin_info
    output:
        das_done = touch(LR_BINS + "/das_tool/.done")
    params:
        das_dir = LR_BINS + "/das_tool",
        das_prefix = LR_BINS + "/das_tool/output/{sample}",
        binners = config["long_read_binners"] + ["singlecontig"]
    benchmark: "benchmarks/lr_dastool/{sample_type}-{project}__{sample}-{lr_assembly}.txt"
    log: "logs/lr_dastool/{sample_type}-{project}__{sample}-{lr_assembly}.log"


use rule drep_new as lr_drep with:
    input:
        rules.lr_make_das_and_drep_inputs.output.drep_bins_linked
    output:
        touch(LR_BINS + "/.drep_done")
    params:
        bins_linked = LR_BINS + "/bins_for_drep/.bins_linked",
        input_bins = LR_BINS + "/bins_for_drep/*.fa",
        genome_info = LR_BINS + "/bins_for_drep/genome_info.csv",
        main_dir = LR_BINS + "/drep/",
        MAGs = "",
        no_bins_marker = LR_BINS + "/.no_qualifying_bins"
    benchmark: "benchmarks/lr_drep/{sample_type}-{project}__{sample}-{lr_assembly}.txt"


use rule GTDB_r232 as lr_GTDB_r232 with:
    input:
        linked = rules.lr_make_das_and_drep_inputs.output.drep_bins_linked
    params:
        input_bin_dir = LR_BINS + "/bins_for_drep",
        out_dir = LR_BINS + "/GTDB_r232",
        pplacer_cpus = 1,
        refs = "data/reference/GTDBtk/release232",
        no_bins_marker = LR_BINS + "/.no_qualifying_bins"
    output:
        done = touch(LR_BINS + "/.done_GTDB_r232")
    benchmark: "benchmarks/lr_GTDB/{sample_type}-{project}__{sample}-{lr_assembly}_database-r232.txt"
    log: "logs/lr_GTDB/{sample_type}-{project}__{sample}-{lr_assembly}_database-r232.log"


###############################################################################
## Read-based profiling
###############################################################################

use rule sylph_hifi as lr_sylph with:
    input:
        reads = LR_READS + "/{read_class}_decon_reads.fastq.gz",
        db = "data/reference/sylph/{database}.syldb"
    output:
        profile = LR_SAMPLE + "/sylph/{read_class}_profile-{database}.tsv"
    params:
        mpa_prefix = LR_SAMPLE + "/sylph/",
        extra_args = lr_param("sylph_args")
    log: "logs/lr_sylph/{sample_type}-{sample}-{read_class}__{database}.log"
    benchmark: "benchmarks/lr_sylph/{sample_type}-{sample}-{read_class}__{database}.txt"


###############################################################################
## Targets
###############################################################################

LR_SYLPH_DB = "gtdb-r232-c200-dbv1"


def lr_sample_targets(project, sample_type, sample, read_class):
    sd = f"data/omics/{sample_type}/{sample}"
    primary = lr_primary_assembly(read_class)
    bins = f"data/projects/{project}/{sample_type}/{sample}/bins_{primary}"
    return [
        f"{sd}/reads/read_stats/.{read_class}_qc.done",
        f"{sd}/assembly/{read_class}_assembly_summary.tsv",
        f"{sd}/assembly/{primary}/kofam_scan/{sample}_kofam_results.txt",
        f"{sd}/assembly/{primary}/eggnog/{sample}.emapper.annotations",
        f"{bins}/.genomad_done",
        f"{bins}/checkm2",
        f"{bins}/das_tool/.done",
        f"{bins}/.drep_done",
        f"{bins}/.done_GTDB_r232",
        f"{sd}/sylph/{read_class}_profile-{LR_SYLPH_DB}.tsv",
    ]


rule lr_sample:
    """Everything for one long-read sample (one read class), in one project"""
    input: lambda wc: lr_sample_targets(wc.project, wc.sample_type, wc.sample, wc.read_class)
    output: touch("data/projects/{project}/{sample_type}/{sample}/.lr_{read_class}.done")
    localrule: True


rule lr_project:
    """Every long-read sample in a project"""
    input:
        lambda wc: [f"data/projects/{wc.project}/{wc.sample_type}/{s}/.lr_{rc}.done"
                    for s, rc in lr_project_samples(wc.project, wc.sample_type)]
    output: touch("data/projects/{project}/.lr_{sample_type}.done")
    localrule: True


rule lr_project_assemblies:
    """Read QC, assemblies, and assembly QC (no annotation or binning) for every long-read sample in a project"""
    input:
        lambda wc: [f"data/omics/{wc.sample_type}/{s}/assembly/{rc}_assembly_summary.tsv"
                    for s, rc in lr_project_samples(wc.project, wc.sample_type)]
    output: touch("data/projects/{project}/.lr_{sample_type}_assemblies.done")
    localrule: True
