#!/bin/bash
# Run code/seagull_push.R in the r_microbiome container. All arguments are passed through, e.g.
#   code/seagull_push.sh status
#   code/seagull_push.sh assign-sites
#   code/seagull_push.sh push --studies=set_17            # dry run
#   code/seagull_push.sh push --samples=samp_123 --execute
# See `code/seagull_push.sh --help`.
#
# APPTAINER_IGNORE_PROOT / PROOT_NO_SECCOMP and --dns are needed for the container to reach the
# cayman Postgres server, Google Drive, and the Seagull API (same as code/check_import_status.sh).
export APPTAINER_IGNORE_PROOT=1
export PROOT_NO_SECCOMP=1

singularity exec \
    --dns 127.0.0.53,1.1.1.1,1.0.0.1 \
    --bind /geomicro:/geomicro,/nfs:/nfs \
    docker://eandersk/r_microbiome \
    Rscript ~/GLAMR/code/seagull_push.R "$@"
