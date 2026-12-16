#!/usr/bin/env Rscript

'Rename assembly contigs & export information from the headers as a .tsv file

Handles MEGAHIT, metaSPAdes, metaFlye (and JGI metaFlye), and myloasm headers; anything else is
renamed without parsing (with a warning).

Usage:
  rename_contigs.R -i contigs  [options]

Options:
  -i CONTIGS  Uncompressed contigs .fa produced by the assembler
  -o RENAMED  --out=RENAMED     Renamed assembly
  -s INFO     --supp=INFO       Supplemental information reported by the assembler (.tsv file)
  -p PREFIX   --prefix=PREFIX   Prefix to use for contig names (e.g. sample name)
  -f FLYE     --flye_info=FLYE  Optional metaFlye assembly_info.txt, adds coverage, circularity, and multiplicity
  -h --help                     Show this help screen.
' -> doc

library(docopt)

# To process actual command line input
arguments <- docopt(doc)
#print(arguments)

# # for testing interactively
#arguments <- docopt(doc, args = c(" -i ~/GLAMR/data/omics/metagenomes/0308a1e0034cfa73ce078604e79e9ee7/assembly/megahit/final.contigs.fa -o ~/GLAMR/data/omics/metagenomes/0308a1e0034cfa73ce078604e79e9ee7/assembly/megahit/final.contigs.renamed.fa -s supplemental_info.tsv -p samp1"))
#print(arguments)

###########################
### Script starts here ####
###########################

#contigs <- "data/projects/2022_geomicro_JGI_CSP/metagenomes/samp_447/assembly/metaspades_noNORM/contigs.fasta"

library(tidyverse,quietly = TRUE)

if (!is.null(arguments$`--contigs`)) {
  contig_path <- arguments$`--contigs`
} else if(!is.null(arguments$contigs)){
  contig_path <- arguments$contigs
} else if(!is.null(arguments$i)){
  contig_path <- arguments$i
}

rename_contigs <- function(contigs, renamed, info_tsv, contig_info_fp, sample, flye_info_fp = NULL){
  
  #sample <- str_remove(contigs, ".*metagenomes/") %>% str_remove("/assembly.*")
  
  contigs_df <- Biostrings::readDNAStringSet(contigs) %>% 
    data.frame(header = names(.),
               seq = .)
  getwd()
  
  if(contigs_df$header[1] == paste0(sample,"_","1")){
    print("Contigs have already been processed")
    quit(save = "no", status = 1)
  }
  
  # Check if megahit assembly
  if(str_detect(contigs_df$header[1], "^k")){
    contigs_df <- contigs_df %>% 
      separate(header, into = c("orig_id","flag","approx_cov", "length"),sep = " ") %>% 
      mutate(across(c(flag,approx_cov, length), ~str_remove(.,".*="))) %>% 
      type_convert() %>%
      mutate(sample = sample,
             contig_id = paste0(sample,"_",row_number())) %>% 
      relocate(contig_id)
    
    contig_info <- contigs_df %>% 
      select(contig_id, orig_id, flag, approx_cov, length) %>% 
      write_tsv(contig_info_fp)
    
  } else if(str_detect(contigs_df$header[1], "^NODE")){   # Check if metaSpades assembly
    contigs_df <- contigs_df %>% 
      separate(header, into = c("remove1","contig_num","remove2", "length", "remove3", "approx_cov"),sep = "_") %>% 
      select(-starts_with("remove")) %>%  
      type_convert() %>%
      mutate(sample = sample,
             contig_id = paste0(sample,"_",row_number())) %>% 
      relocate(contig_id)
    
    contig_info <- contigs_df %>% 
      select(contig_id, contig_num, approx_cov, length) %>% 
      write_tsv(contig_info_fp)
    
  } else if(str_detect(contigs_df$header[1], "^(contig|scaffold)_[0-9]+")){   # metaFlye ("contig_1") or JGI metaFlye ("scaffold_1_c1")
    # Header layouts differ between the two (2 vs 3 underscore-separated fields), so pull the contig number out
    # directly rather than splitting on "_". Polishing (racon) can append tags after a space, so keep the first word.
    contigs_df <- contigs_df %>%
      mutate(orig_id = str_extract(header, "^\\S+"),
             contig_num = as.integer(str_extract(orig_id, "(?<=^contig_)[0-9]+|(?<=^scaffold_)[0-9]+")),
             sample = sample,
             contig_id = paste0(sample,"_",row_number()),
             length = nchar(seq),
             approx_cov = NA_real_) %>%
      relocate(contig_id)

    if (!is.null(flye_info_fp)) {
      flye_info <- read_tsv(flye_info_fp, show_col_types = FALSE) %>%
        select(orig_id = `#seq_name`, approx_cov = `cov.`, circular = `circ.`, repeat_contig = `repeat`, multiplicity = `mult.`)
      contigs_df <- contigs_df %>%
        select(-approx_cov) %>%
        left_join(flye_info, by = "orig_id")
    }

    contig_info <- contigs_df %>%
      select(contig_id, orig_id, contig_num, approx_cov, length, any_of(c("circular", "repeat_contig", "multiplicity"))) %>%
      write_tsv(contig_info_fp)

  } else if(str_detect(contigs_df$header[1], "ctg_len-[0-9]+")){   # myloasm
    # e.g. u2658272ctg_len-2275750_circular-possibly_depth-10-9-9_duplicated-no mult=1.00
    # depth lists several estimates; the first is used as the assembler's coverage estimate
    contigs_df <- contigs_df %>%
      mutate(orig_id = str_extract(header, "^\\S+"),
             length = as.integer(str_extract(header, "(?<=_len-)[0-9]+")),
             circular = str_extract(header, "(?<=_circular-)[a-z]+"),
             depth = str_extract(header, "(?<=_depth-)[0-9-]+"),
             approx_cov = as.numeric(str_extract(depth, "^[0-9]+")),
             duplicated = str_extract(header, "(?<=_duplicated-)[a-z]+"),
             kmer_mult = as.numeric(str_extract(header, "(?<=mult=)[0-9.]+")),
             sample = sample,
             contig_id = paste0(sample,"_",row_number())) %>%
      relocate(contig_id)

    contig_info <- contigs_df %>%
      select(contig_id, orig_id, approx_cov, length, circular, depth, duplicated, kmer_mult) %>%
      write_tsv(contig_info_fp)

  } else {   # Unrecognized assembler; still rename so we never emit blank headers
    warning("Unrecognized contig header format, renaming without parsing: ", contigs_df$header[1])

    contigs_df <- contigs_df %>%
      mutate(orig_id = header,
             sample = sample,
             contig_id = paste0(sample,"_",row_number()),
             length = nchar(seq),
             approx_cov = NA_real_) %>%
      relocate(contig_id)

    contig_info <- contigs_df %>%
      select(contig_id, orig_id, approx_cov, length) %>%
      write_tsv(contig_info_fp)
  }
  
  for_export <- Biostrings::DNAStringSet(contigs_df$seq)
  names(for_export) <- contigs_df$contig_id
  
  Biostrings::writeXStringSet(for_export,renamed)
}

rename_contigs(contigs = str_trim(contig_path),
               renamed = str_trim(arguments$o),
               contig_info_fp = str_trim(arguments$s),
               sample= str_trim(arguments$p),
               flye_info_fp = arguments$f)