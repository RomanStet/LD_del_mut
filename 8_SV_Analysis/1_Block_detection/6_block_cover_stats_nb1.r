rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/polarizing_by_SIFT_score_only/")
library(tidyverse)
library(cowplot)
library(MASS)
folder <- ".../8_SV_Analysis/1_Block_detection/coverind/"
chrom <- 1

meancov <- read.table("coverind.idepth", header=TRUE, sep="\t")
removed_inds <- c(22, 43, 45, 46, 52, 53, 64, 88, 90, 109, 111, 146)

#for (chrom in c(1:8))
#{
  blocks <- read.table(paste("Cg",chrom,"_block_stats.txt",sep = ""), header=TRUE, sep="\t")
  block_ind <- read.table(paste("Cg",chrom,"_block_stats_ind.txt",sep = ""), header=TRUE, sep="\t")

  nb <- nrow(blocks)
  
  cov_block_mean <- numeric()
  cov_no_block_mean <- numeric()
  cov_block_scaled_mean <- numeric()
  cov_no_block_scaled_mean <- numeric()
  tot_sites <- numeric()
  p_val <- numeric()
  all_het <- numeric()

  # for each block:

  for (i in c(1:nb))
  {
    block <- blocks[i,]$block
    # file contaning coverage info over all SNPs in the sequence in all individuals:
    df <- read.table(paste(folder,"block",chrom,"_",block,".gdepth",sep = ""), header = T)
    n_sites <- nrow(df)
    tot_sites <- c(tot_sites, n_sites)
    df2<-df[,-c(1,2)]
    # list of individuals carrying the block:
    list_ind <- block_ind[which(block_ind$block == block), ]$ind
  
    res <- data.frame()
    ind_type <- rep("no_block", 182)
    for (j in list_ind)
    {
      ind_type[j] <- "block"
    }
      
    for (j in c(1:nrow(df)))
    {
      cover_mes <- c(as.numeric(df2[j,]))
      cover_mes[which(cover_mes<10)]<-NA
      res <- rbind(res, data.frame(site_nb=rep(df$POS[j],182), ind_type,
                                   cover_mes, logcovind=log(meancov$MEAN_DEPTH))[-removed_inds,])
    }
    res$ind_type <- as.factor(res$ind_type)
    if ("no_block" %in% res$ind_type)
    {
        model1<-glm.nb(cover_mes~ind_type+offset(logcovind),data=res)
        model2<-glm.nb(cover_mes~offset(logcovind),data=res)
        test <- anova(model1, model2)
        pval <- test[2,8]
        p_val <- c(p_val, pval)
    } else
    {
        p_val <- c(p_val, 0)
    }
    
    cov_block <- as.numeric()
    cov_block_scaled <- as.numeric()
    cov_no_block <- as.numeric()
    cov_no_block_scaled <- as.numeric()
    remove <- sort(c(list_ind, removed_inds))
    list_no_ind <- c(1:182)[-remove]
    
    for (j in list_ind)
    {
      av <- as.numeric()
      for (k in c(1:n_sites))
      {
        if (df2[k,j] > 10)
        {
          av <- c(av, df2[k,j])
        }
      }
      if (length(av) > 0)
      {
        cov_block <- c(cov_block, mean(av))
        cov_block_scaled <- c(cov_block_scaled, mean(av)/meancov$MEAN_DEPTH[j])
      }
    }
    cov_block_mean <- c(cov_block_mean, mean(cov_block))
    cov_block_scaled_mean <- c(cov_block_scaled_mean, mean(cov_block_scaled))
    
    if ("no_block" %in% res$ind_type)
    {
        for (j in list_no_ind)
        {
            av <- as.numeric()
            for (k in c(1:n_sites))
            {
                if (df2[k,j] > 10)
                {
                    av <- c(av, df2[k,j])
                }
            }
            if (length(av) > 0)
            {
                cov_no_block <- c(cov_no_block, mean(av))
                cov_no_block_scaled <- c(cov_no_block_scaled, mean(av)/meancov$MEAN_DEPTH[j])
            }
        }
        cov_no_block_mean <- c(cov_no_block_mean, mean(cov_no_block))
        cov_no_block_scaled_mean <- c(cov_no_block_scaled_mean, mean(cov_no_block_scaled))
        all_het <- c(all_het, 0)
    } else
    {
        cov_no_block_mean <- c(cov_no_block_mean, 0)
        cov_no_block_scaled_mean <- c(cov_no_block_scaled_mean, 0)
        all_het <- c(all_het, 1)
    }
  }

  # writes results about mean coverages in output file:
  blocks <- cbind(blocks, tot_sites)
  blocks <- cbind(blocks, all_het)
  blocks <- cbind(blocks, cov_block_mean)
  blocks <- cbind(blocks, cov_no_block_mean)
  blocks <- cbind(blocks, cov_block_scaled_mean)
  blocks <- cbind(blocks, cov_no_block_scaled_mean)
  blocks <- cbind(blocks, p_val)
  write.table(blocks, paste("Cg",chrom,"_block_stats_cover_nb.txt",sep=""), quote = FALSE, row.names = FALSE, sep = "\t")
#}
