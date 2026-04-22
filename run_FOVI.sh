#!/bin/bash
cd /datos1/home/laboratorio/MASH/FOVI/16S_seqs

conda activate r-env

Rscript - <<'EOF'

library(dada2)
library(ShortRead)
library(Biostrings)
library(dplyr)
library(stringr)
library(tibble)

filtered_dir <- "./filtered/"
results_dir <- "./results/"
rds_dir <- "./rds-files/"

dir.create(filtered_dir, showWarnings=FALSE)
dir.create(results_dir, showWarnings=FALSE)
dir.create(rds_dir, showWarnings=FALSE)

fnFs <- sort(list.files(".", pattern="R1_001.fastq.gz", full.names=TRUE))
fnRs <- sort(list.files(".", pattern="R2_001.fastq.gz", full.names=TRUE))

FWD <- "GACTACHVGGGTATCTAATCC"
REV <- "CCTACGGGNGGCWGCAG"

fwd_len <- nchar(FWD)
rev_len <- nchar(REV)

sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
saveRDS(sample.names, file=paste0(rds_dir, "sample_names.rds"))

filt_R1 <- file.path(filtered_dir, paste0(sample.names, "_R1_filt.fastq"))
filt_R2 <- file.path(filtered_dir, paste0(sample.names, "_R2_filt.fastq"))

out <- filterAndTrim(fnFs, filt_R1, fnRs, filt_R2,
                     trimLeft=c(fwd_len, rev_len),
                     truncLen=c(200,210),
                     maxN=0, maxEE=c(2,2),
                     truncQ=2, rm.phix=TRUE,
                     compress=FALSE, multithread=20)

saveRDS(out, file=paste0(rds_dir, "filtering_out.rds"))

err_R1 <- learnErrors(filt_R1, multithread=20)
err_R2 <- learnErrors(filt_R2, multithread=20)

derep_R1 <- derepFastq(filt_R1)
derep_R2 <- derepFastq(filt_R2)

names(derep_R1) <- sample.names
names(derep_R2) <- sample.names

dada_R1 <- dada(derep_R1, err=err_R1, multithread=20)
dada_R2 <- dada(derep_R2, err=err_R2, multithread=20)

mergers <- mergePairs(dada_R1, derep_R1, dada_R2, derep_R2)

seqtab <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=20)

saveRDS(seqtab, file=paste0(rds_dir, "seqtab.rds"))
saveRDS(seqtab.nochim, file=paste0(rds_dir, "seqtab_nochim.rds"))

getN <- function(x) sum(getUniques(x))

track <- cbind(out,
               sapply(dada_R1, getN),
               sapply(dada_R2, getN),
               sapply(mergers, getN),
               rowSums(seqtab),
               rowSums(seqtab.nochim))

colnames(track) <- c("input","filtered","denoisedR1","denoisedR2","merged","tabled","nonchim")
rownames(track) <- sample.names

saveRDS(track, file=paste0(rds_dir, "track.rds"))

write.table(track, file=paste0(results_dir, "track.tsv"), sep="\t", quote=FALSE)

EOF