#!/usr/bin/env Rscript

'Generate input files for DAS tool and drep. Requires checkM results and bins.

Usage:
  make_das_and_drep_inputs.R --sample_dir=SAMPLE [--bins_dir=BINS]

Options:
  --sample_dir=DIR    The sample for which bins should be standardized
  --bins_dir=BINS     Directory with the standardized bins [default: <sample_dir>/bins]
  -h --help          Show this help screen.
' -> doc

library(docopt)

# To process actual command line input
arguments <- docopt(doc)
#print(arguments)

# # for testing interactively
#arguments <- docopt(doc, args = c("--sample_dir=data/projects/2022_geomicro_JGI_CSP/metagenomes/samp_493"))
#print(arguments)

###########################
### Script starts here ####
###########################
library(tidyverse)

sample <- arguments$sample_dir %>% str_remove_all(".*/")
default_bins_dir <- is.null(arguments$bins_dir) || arguments$bins_dir == "<sample_dir>/bins"
bins_dir <- if (default_bins_dir) paste0(arguments$sample_dir, "/bins") else arguments$bins_dir
# The tidy CheckM table sits next to the bins dir for long-read bins so it doesn't overwrite the short-read one
tidy_checkm_fp <- if (default_bins_dir) paste0(arguments$sample_dir, "/tidy_checkM.tsv") else paste0(bins_dir, "/tidy_checkM.tsv")

####
# Read in checkM results
cm_res <- suppressMessages(read_tsv(paste0(bins_dir,"/all_raw_bins/checkm.txt"))) %>%
  mutate(sample = str_remove(`Bin Id`, "_[A-z]*[0-9]?_[0-9]*$"),
         binner =  str_remove(`Bin Id`,"_[0-9]*$") %>% str_remove_all(".*_"),
         bin = str_remove_all(`Bin Id`, ".*_"),
         qual = if_else(Completeness > 90 & Contamination <= 5, "High", NA_character_),
         qual = if_else((Completeness > 50 & Contamination < 10) & is.na(qual), "Medium", qual),
         qual = if_else(Completeness > 30 & Contamination < 50 & is.na(qual), "Low", qual)) %>% 
  write_tsv(tidy_checkm_fp)


####
# Make DAS tool input files

all_bins <- read_tsv(str_glue("{bins_dir}/{sample}_bins.tsv"))

bins_to_consider <- cm_res %>% 
  mutate(qual = factor(qual, levels = c("Low", "Medium", "High"))) %>% 
  filter(!is.na(qual))

bin_contigs <- read_rds(paste0(bins_dir,"/contig_bins.rds"))

make_das_inputs <- function(sample_id, binner_name, contig_info){
  
  das_table <- contig_info %>% 
    filter(sample == sample_id, binner == binner_name,
           new_bin_name %in% bins_to_consider$`Bin Id`) %>% 
    select(contig, new_bin_name) %>%
    # A binner occasionally puts one contig in two bins (seen with MaxBin2); DAS_Tool's join fails on that, so
    # drop contigs whose assignment within a binner is ambiguous
    group_by(contig) %>% filter(n() == 1) %>% ungroup()

  das_dir <- glue::glue("{bins_dir}/das_tool")
  
  if (!dir.exists(das_dir)){dir.create(das_dir)}
  
  write_tsv(das_table,glue::glue("{das_dir}/{binner_name}_contigs.tsv"),col_names = FALSE)
  
}

sample_and_binner_combos <- expand.grid(binner = unique(all_bins$binner), sample = sample)

start_time = Sys.time()
for (i in 1:nrow(sample_and_binner_combos)) {
  make_das_inputs(contig_info = bin_contigs, 
                  sample_id = sample_and_binner_combos$sample[i],
                  binner_name = sample_and_binner_combos$binner[i])
}


####
# Make drep input files
bins_for_drep <- all_bins %>% 
  filter(new_bin_name %in% bins_to_consider$`Bin Id`) %>% 
  left_join(cm_res %>% rename(new_bin_name = "Bin Id")) %>%
  filter(!is.na(qual)) %>% 
  mutate(drep_input_bin_path = str_replace(per_sample_combined_path, "all_raw_bins", "bins_for_drep"))


# Make dirs to collect bins in sample folders
bin_dirs <- paste0(bins_dir,"/bins_for_drep")
bin_dirs %>% map(., unlink, recursive = TRUE)
bin_dirs %>% map(., dir.create)


# Link standardized bins to collection dir in sample folders
tryCatch({
  suppressWarnings(file.link(bins_for_drep$per_sample_combined_path, bins_for_drep$drep_input_bin_path))
}, error = function(e) {
  # Print the error message, but continue execution
  cat("Error occurred (likely no good bins), but continuing...\n")
  message(e)
})

# Write out .touch saying bins are linked for snakemake
# (sample_dir is the project symlink to data/omics/metagenomes/<sample>, so this is the same file as before)
paste0(bins_dir, "/bins_for_drep/.bins_linked") %>% file.remove()
paste0(bins_dir, "/bins_for_drep/.bins_linked") %>% file.create()

#Crete genome info files to prevent rerunning checkM unnecessarily

all_genome_info <- bins_for_drep %>% 
  select(genome = "new_bin_name",
         completeness = "Completeness",
         contamination = "Contamination", sample) %>% 
  mutate(genome = paste0(genome,".fa")) %>% 
  filter(sample == sample) %>% 
  select(-sample) %>% 
  write_csv(glue::glue("{bins_dir}/bins_for_drep/genome_info.csv"))
