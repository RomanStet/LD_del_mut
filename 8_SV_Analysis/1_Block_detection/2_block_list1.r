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
    ninv <- 0
    for (site in sites)
    {
      nbhet <- c(nbhet, nrow(sub_block[which((sub_block$nucl == site) & (sub_block$genotype == "Het")), ]))
      mtype <- c(mtype, sub_block[match(site, sub_block[,"nucl"]),]$mut_type)
      if (nrow(sub_block[which((sub_block$nucl == site) & (sub_block$genotype == "Hom")), ]) > 2)
      {
        ninv <- ninv + 1
      }
    }
    nbhet_max <- max(nbhet)
    ndel <- length(mtype[mtype == "del"])
    if ((length(sites) >= mini) & (ndel > 4))
    {
      # block_stats holds scaffold nb, block nb, start and end sites, nb of mutations (total and del) matching the pattern and max nb of heterozygous individuals:
      block_b <- data.frame(i, b, site_begin, site_end, length(sites), ninv, ndel, nbhet_max)
      block_stats <- rbind(block_stats, block_b)
    }
  }
  colnames(block_stats) <- c("chr", "block", "start", "end", "nb_sites", "nb_inv", "nb_del", "nb_het")
  write.table(block_stats, paste("Cg",i,"_block_stats.txt",sep = ""), quote = FALSE, row.names = FALSE, sep = "\t")
#}

