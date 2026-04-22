setwd("16S_seqs")

library(dplyr)
library(tibble)

seqtab_nochim <- readRDS("rds-files/seqtab_nochim.rds")
track <- readRDS("rds-files/track.rds")

asv_table <- as.data.frame(seqtab_nochim)
asv_table <- rownames_to_column(asv_table, "ASV")

write.csv(asv_table, "results/ASV_table.csv", row.names = FALSE)

track_table <- as.data.frame(track)
track_table <- rownames_to_column(track_table, "Sample")

write.csv(track_table, "results/filtering_track.csv", row.names = FALSE)