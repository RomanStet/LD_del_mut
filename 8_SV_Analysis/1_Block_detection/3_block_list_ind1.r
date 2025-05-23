rm(list = ls())
setwd(".../8_SV_Analysis/1_Block_detection/")
library("dplyr")

# minimum number of SNPs in block to record it:
mini <- 2

i<-1

#for (i in c(1:8))
#{
  block_stats <- data.frame()
  
  blocks <- read.table(paste("Cg",i,"_blocks.txt",sep = ""), header=TRUE, sep="\t")
  
  nblock <- blocks[nrow(blocks),]$block
  for (b in c(1:nblock))
  {
    sub_block <- blocks[which(blocks$block == b), ] 
    site_begin <- sub_block[1,]$nucl
    site_end <- sub_block[nrow(sub_block),]$nucl
    sites <- unique(sub_block$nucl)
    nbhet <- numeric()
    mtype <- numeric()
    list_ind <- numeric()
    for (site in sites)
    {
      sub_site <- sub_block[which((sub_block$nucl == site) & (sub_block$genotype == "Het")), ]
      nbhet <- c(nbhet, nrow(sub_site))
      mtype <- c(mtype, sub_block[match(site, sub_block[,"nucl"]),]$mut_type)
      list_ind <- c(list_ind, sub_site$ind)
    }
    nbhet_max <- max(nbhet)
    ndel <- length(mtype[mtype == "del"])
    list_ind <- sort(unique(list_ind), decreasing=FALSE)
    sz <- length(list_ind)
    if ((length(sites) >= mini) & (ndel > 4))
    {
      # duplic_stats holds scaffold nb, block nb, start and en sites, nb of SNPs matching the pattern, max nb of heterozygous individuals and list of those individuals:
      block_b <- data.frame(rep(i, sz), rep(b, sz), rep(site_begin, sz), rep(site_end, sz), rep(length(sites), sz), rep(nbhet_max, sz), list_ind)
      block_stats <- rbind(block_stats, block_b)
    }
  }
  colnames(block_stats) <- c("chr", "block", "start", "end", "nb_sites", "nb_het", "ind")
  write.table(block_stats, paste("Cg",i,"_block_stats_ind.txt",sep = ""), quote = FALSE, row.names = FALSE, sep = "\t")
#}

