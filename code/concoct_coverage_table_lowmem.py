#!/usr/bin/env python
"""
Low-memory drop-in replacement for CONCOCT's concoct_coverage_table.py.

Generates the CONCOCT input coverage table (mean depth per BED region, one
column per BAM) using `samtools bedcov`, but instead of holding all of samtools'
output and a pandas table in memory it:

  1. splits the BAMs into batches (--chunk_size) and runs one `samtools bedcov`
     per batch, writing its raw output straight to a file in --tmpdir;
     up to --threads batches run at once;
  2. streams through all batch files in parallel, checking that every batch has
     the same regions in the same order, and writes the merged table to stdout.

Output is identical to concoct_coverage_table.py (same header, region order,
and '%.3f' formatting). Nothing is written to stdout until every batch has
finished, so a failed run leaves no partial table body.

Peak disk use in --tmpdir is roughly the size of the final table.
"""
import argparse
import math
import os
import signal
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from itertools import zip_longest


def log(msg):
    sys.stderr.write(msg + "\n")
    sys.stderr.flush()


def check_bed_file_for_errors(bedfile):
    """Same check as concoct_coverage_table.py; also returns the region count."""
    n = 0
    with open(bedfile) as ifh:
        for line in ifh:
            line = line.strip()
            original_id, _, _, cutup_id = line.split('\t')
            if 'concoct_part_' in original_id or 'concoct_part_' not in cutup_id:
                sys.stderr.write(("ERROR! Something is wrong with the line:\n'{}'\n"
                "Perhaps 'concoct_part_' is misplaced or missing? Exiting!\n").format(line))
                sys.exit(1)
            n += 1
    return n


def run_batch(i, n_batches, bedfile, bam_chunk, out_path):
    """Run samtools bedcov on one batch of BAMs, raw output to out_path.

    samtools' stderr is inherited (goes to the job log), so warnings can never
    fill a pipe and deadlock the job.
    """
    log("  batch {}/{}: {} BAMs ({} .. {})".format(
        i + 1, n_batches, len(bam_chunk),
        os.path.basename(bam_chunk[0]), os.path.basename(bam_chunk[-1])))
    with open(out_path, 'w') as out:
        rc = subprocess.call(["samtools", "bedcov", bedfile] + bam_chunk, stdout=out)
    if rc != 0:
        raise RuntimeError("samtools bedcov failed (exit {}) on batch {}/{}: {}".format(
            rc, i + 1, n_batches, " ".join(bam_chunk)))
    log("  batch {}/{} done".format(i + 1, n_batches))


def merge_batches(batch_paths, batch_sizes, n_regions, header, out):
    """Merge raw bedcov batch outputs row by row into the CONCOCT table."""
    file_handles = []
    try:
        file_handles = [open(p) for p in batch_paths]
        out.write("contig\t" + "\t".join(header) + "\n")
        n_rows = 0
        for lines in zip_longest(*file_handles):
            n_rows += 1
            if None in lines:
                short = [os.path.basename(batch_paths[j]) for j, l in enumerate(lines) if l is None]
                raise RuntimeError("batch outputs have different lengths: {} ended before row {}".format(
                    ", ".join(short), n_rows))

            first = lines[0].rstrip('\n').split('\t')
            region = first[:4]
            start, end, cutup_id = int(first[1]), int(first[2]), first[3]
            length = end - start
            if length <= 0:
                raise RuntimeError("region {} has length {}".format(cutup_id, length))

            row = [cutup_id]
            for j, line in enumerate(lines):
                cols = first if j == 0 else line.rstrip('\n').split('\t')
                if cols[:4] != region:
                    raise RuntimeError("batches out of sync at row {}: {} vs {} in {}".format(
                        n_rows, "\t".join(region), "\t".join(cols[:4]),
                        os.path.basename(batch_paths[j])))
                if len(cols) - 4 != batch_sizes[j]:
                    raise RuntimeError("row {} of {} has {} coverage columns, expected {}".format(
                        n_rows, os.path.basename(batch_paths[j]), len(cols) - 4, batch_sizes[j]))
                row.extend("%.3f" % (float(c) / length) for c in cols[4:])
            out.write("\t".join(row) + "\n")

        if n_rows != n_regions:
            raise RuntimeError("merged {} rows but the BED file has {} regions".format(n_rows, n_regions))
        return n_rows
    finally:
        for fh in file_handles:
            fh.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("bedfile", help="Contigs BED file from cut_up_fasta.py (contig, start, end, "
                        "subcontig ID containing 'concoct_part_').")
    parser.add_argument("bamfiles", nargs='+', help="Indexed BAM files with mappings to the original contigs.")
    parser.add_argument("--samplenames", default=None, help="File with sample names, one per line, "
                        "same number and order as the BAM files. Default: BAM file names without extension.")
    parser.add_argument("--chunk_size", type=int, default=50,
                        help="Number of BAMs per samtools bedcov batch (default: 50).")
    parser.add_argument("--threads", type=int, default=1,
                        help="Number of batches to run at once (default: 1).")
    parser.add_argument("--tmpdir", default=None,
                        help="Directory for the per-batch files (needs ~ the final table's size free). "
                        "Default: $TMPDIR or /tmp.")
    args = parser.parse_args()

    if args.chunk_size < 1 or args.threads < 1:
        parser.error("--chunk_size and --threads must be >= 1")

    if args.samplenames is not None:
        with open(args.samplenames) as fh:
            samplenames = [s.rstrip('\n') for s in fh if s.strip()]
        if len(samplenames) != len(args.bamfiles):
            parser.error("Nr of names ({}) in samplenames should equal nr of bamfiles ({})".format(
                len(samplenames), len(args.bamfiles)))
    else:
        samplenames = [os.path.splitext(os.path.basename(b))[0] for b in args.bamfiles]
    header = ["cov_mean_sample_{}".format(n) for n in samplenames]

    # SLURM sends SIGTERM before SIGKILL on timeout/cancel: turn it into an
    # exception so the temp directory is removed. Broken pipes exit quietly.
    def on_term(signum, frame):
        raise SystemExit("received signal {}, cleaning up".format(signum))
    signal.signal(signal.SIGTERM, on_term)
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)

    n_regions = check_bed_file_for_errors(args.bedfile)

    bams = args.bamfiles
    chunks = [bams[i:i + args.chunk_size] for i in range(0, len(bams), args.chunk_size)]
    n_batches = int(math.ceil(len(bams) / float(args.chunk_size)))
    assert n_batches == len(chunks)

    if args.tmpdir is not None:
        os.makedirs(args.tmpdir, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="concoct_cov_", dir=args.tmpdir) as tmp:
        log("{} regions, {} BAM files, {} batches of up to {}, {} at a time; temp files in {}".format(
            n_regions, len(bams), n_batches, args.chunk_size, args.threads, tmp))
        batch_paths = [os.path.join(tmp, "batch_{:05d}.bedcov".format(i)) for i in range(n_batches)]

        with ThreadPoolExecutor(max_workers=min(args.threads, n_batches)) as pool:
            futures = [pool.submit(run_batch, i, n_batches, args.bedfile, chunk, path)
                       for i, (chunk, path) in enumerate(zip(chunks, batch_paths))]
            for f in futures:
                f.result()  # re-raises the first failure

        log("merging {} batches...".format(n_batches))
        n_rows = merge_batches(batch_paths, [len(c) for c in chunks], n_regions, header, sys.stdout)
        sys.stdout.flush()
    log("done: {} rows x {} samples".format(n_rows, len(bams)))


if __name__ == "__main__":
    main()
