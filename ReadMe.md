# GLAMR omics pipelines

The workflows behind [GLAMR](https://greatlakesomics.org/), the Great Lakes Atlas of Multi-omics Research. GLAMR brings public and in-house Great Lakes metagenomes, metatranscriptomes, amplicon datasets, and metabolomes together, processes them all the same way, and links the results to sample and environmental metadata.

All processing runs through one [Snakemake](https://snakemake.github.io/) workflow. It takes short- and long-read sequencing data (from NCBI SRA or local files) through QC, assembly, gene prediction, functional and taxonomic profiling, genome binning, and amplicon analysis, and LC-MS/MS data through feature detection and annotation. It also includes targeted analyses aimed at questions that matter in the Great Lakes.

The workflow was built for GLAMR, but most of it doesn't depend on GLAMR's infrastructure. Other groups can run it on their own samples (see [Using it for other projects](#using-it-for-other-projects)).

## Pipeline overview

```mermaid
flowchart LR
    READS["Sequencing reads<br/>NCBI SRA (Kingfisher)<br/>or local files"]
    QC["Read QC<br/>short reads: fastp · decontamination<br/>long reads: class check · trimming<br/>filtering · decontamination"]
    READS --> QC
    READS --> AREADS["Amplicon read sets<br/>(primers intact)"]

    subgraph MG["Metagenomes (short and long reads)"]
        direction LR
        MREADS["QC'd reads"]
        ASM["Assembly<br/>MEGAHIT<br/>myloasm · metaFlye"]
        RPROF["Read-based profiles<br/>sylph · Kraken2/Bracken"]
        GL["Targeted screens<br/>BLAST of reads and contigs"]
        GENES["Genes and abundance<br/>Prodigal · read mapping"]
        ANNOT["Function<br/>KOfam · eggNOG · UniRef<br/>Bakta · antiSMASH · HUMAnN"]
        CTAX["Contig taxonomy<br/>MMseqs2 LCA"]
        VIR["Mobile elements<br/>geNomad · VirSorter2"]
        COV["Coverage<br/>reads from all project<br/>samples mapped to<br/>each assembly"]
        BINS["Binning<br/>MetaBAT2 · MaxBin2<br/>CONCOCT · SemiBin2<br/>VAMB · TaxVAMB<br/>COMEBin · MetaDecoder"]
        MAGS["MAGs<br/>stable bin names<br/>CheckM · CheckM2<br/>GUNC · DAS Tool<br/>dRep · GTDB-Tk"]
        PMAG["Project MAGs<br/>dereplicated across<br/>samples · abundance"]
        MREADS --> RPROF
        MREADS --> ASM
        MREADS --> GL
        ASM --> GL
        ASM --> GENES --> ANNOT
        ASM --> CTAX
        ASM --> VIR
        ASM --> COV --> BINS --> MAGS --> PMAG
    end

    subgraph AMP["Amplicons"]
        direction LR
        TGT["Marker detection<br/>HMMs per read set"] --> PRIM["Primer removal"] --> ASV["ASVs per marker<br/>DADA2, pooled by project"] --> ATAX["Taxonomy and checks<br/>DADA2 · VSEARCH"]
    end

    subgraph MT["Metatranscriptomes"]
        direction LR
        RIBO["rRNA removal<br/>RiboDetector"] --> TASM["Assembly<br/>rnaSPAdes"] --> TGENES["Genes and expression<br/>Prodigal · read mapping"] --> TANN["Function<br/>KOfam · eggNOG · MetaEuk"]
        RIBO --> TPROF["Read-based profiles<br/>sylph · MMseqs2 LCA"]
    end

    subgraph MB["Metabolomes"]
        direction LR
        CONV["mzML conversion"] --> RT["Retention-time<br/>alignment"] --> MZ["Feature table<br/>MZmine"] --> MANN["Annotation and QC<br/>MS2Query · SIRIUS"]
    end

    QC --> MG
    AREADS --> AMP
    QC --> MT
    LCMS["LC-MS/MS<br/>raw files"] --> MB

    OUT["Results<br/>data/omics (per sample)<br/>data/projects (per project)"]
    MG --> OUT
    AMP --> OUT
    MT --> OUT
    MB --> OUT
    OUT -. optional .-> PG["Postgres →<br/>GLAMR website"]
    OUT -. optional .-> EXP["Public archives<br/>NCBI · GBIF/OBIS"]

    subgraph KEY["Key"]
        direction LR
        KS["Per sample"]
        KP["Per project<br/>(across a project's samples)"]
    end

    classDef proj fill:#d9f2e3,stroke:#2e7d4f,stroke-width:2px,color:#0b0b0b
    class COV,PMAG,ASV,ATAX,RT,MZ,MANN,KP proj
```

Short- and long-read metagenomes share the same annotation, binning, and MAG steps. Long reads are handled by read class (PacBio HiFi and CLR, Oxford Nanopore R9 and R10), each with its own trimming, filtering, assembler, and polishing settings. Bins from every binner get stable, sample-prefixed names that don't change when a binner is added or rerun.

## How it's organized

```
GLAMR
├── Snakefile             # the main workflow
├── long_reads.smk        # long-read metagenome track (included by the Snakefile)
├── pipelines/            # metabolomics and other sub-workflows
├── code/                 # scripts called by rules (R, Python, shell) and analysis notebooks
├── pypelib/              # Python helpers used by the workflow (config, read download, amplicons, metabolomics)
├── config/
│   ├── default.conf               # default settings; put local overrides in config.yaml (not tracked)
│   ├── long_read_profiles.yaml    # settings for each long-read class
│   ├── conda_yaml/                # one conda environment per tool
│   └── profiles/                  # Snakemake profiles for each machine and cluster we use
└── data/
    ├── omics/{sample_type}/{sample}/        # all per-sample outputs live here
    ├── projects/{project}/{sample_type}/    # symlinks to the samples in each project, plus project-level outputs
    └── reference/                           # reference databases
```

Each sample has one directory, however many projects include it. Projects are sets of symlinks, so project-level steps (dRep across samples, DADA2 for an amplicon study, metabolomics alignment) don't duplicate data. Sample types are `metagenomes`, `metatranscriptomes`, `amplicons`, and `metabolomes`. Contig, gene, and bin names all start with the sample ID, so any sequence can be traced back to its sample.

## Running it

1. Create the Snakemake environment (Snakemake 9.19 or later):
   ```
   conda env create -n snakemake -f config/conda_yaml/snakemake.yaml
   conda activate snakemake
   ```
2. Pick or copy a profile from `config/profiles/` for your machine or Slurm cluster. Put any local settings (paths, API keys, scratch locations) in `config.yaml`, which overrides `config/default.conf`.
3. Put reads in `data/omics/{sample_type}/{sample}/reads/`, or let the workflow download them from SRA (see the import docs).
4. Ask Snakemake for the outputs you want, by path. For example:
   ```
   # an assembly for one sample
   snakemake --profile config/profiles/<profile> data/omics/metagenomes/samp_123/assembly/megahit_noNORM/final.contigs.renamed.fa

   # dereplicated MAGs for one sample in a project
   snakemake --profile config/profiles/<profile> data/projects/my_project/metagenomes/samp_123/bins/.drep_done
   ```

Every rule gets its software from its own conda environment or container (`--sdm conda apptainer`, set in the profiles), so nothing else needs to be installed by hand. Many reference databases have their own download rules; the docs list what each step needs.

## Documentation

Full documentation is in the [GLAMR.docs](https://github.com/Geo-omics/GLAMR.docs) repository (a Quarto site). It covers:

- **Import:** the sample metadata sheet, local and SRA import, and the directory layout
- **Bioinformatics:** pipeline architecture and naming conventions, QC, and one page each for metagenomes, long-read metagenomes, metatranscriptomes, amplicons, and metabolomes
- **PostgreSQL:** the internal and production databases and what each table holds
- **Export:** NCBI submission (SRA, BioSample, MAGs), GBIF and OBIS (Darwin Core), and GLOS Seagull

## Using it for other projects

The workflow's core steps and directory conventions can be used for other sample collections, and the targeted screens take their query sequences from `data/reference/blast_queries/`, so other genes of interest can be added. Parts of the repository support GLAMR's own infrastructure, such as the metadata import, the database, and the cluster profiles, and other groups would adapt or skip those. Get in touch or open an issue on GitHub if you're interested in using it.
