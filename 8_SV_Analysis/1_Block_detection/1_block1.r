rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/polarizing_by_SIFT_score_only/")
library("dplyr")

# scaffold:
chrom <- 1

exclud_ind_Cg <- c(22,43,45,46,52,53,64,88,90,109,111,146)
nbindtot <- 182 - length(exclud_ind_Cg)
folder_block <- ".../8_SV_Analysis/1_Block_detection/"

# maximum distance between pairs of sites with identical heterozygosity pattern:
dist_max <- 2000
# tolerated error on total number of individuals:
errind <- 2
# parameter modulating the tolerated difference in heterozygosity pattern between pairs of sites:
fact <- 0.3
# minimal number of sites with similar heterozygosity pattern for the region to be recorded:
nbsites_min <- 2

listNA <- arrange(read.table(paste("Cg",chrom,"_NA.txt",sep = ""), header=TRUE, sep="\t"), POS)
listNA$ind <- as.numeric(gsub(".*?([0-9]+).*", "\\1", listNA$ind_chr))
genotype <- arrange(read.table(paste("Cg",chrom,"_genotype.txt",sep = ""), header=TRUE, sep="\t"), POS)
freq <- arrange(read.table(paste("Cg",chrom,"_freq_2.txt",sep = ""), header=TRUE, sep="\t"), POS)
    
headers <- data.frame(chr = numeric(), block = numeric(), nucl = numeric(), 
                          ind = numeric(), genotype = numeric(), mut_type = numeric())
write.table(headers, paste(folder_block,"Cg",chrom,"_blocks.txt",sep = ""), quote = FALSE, sep = "\t")
    
n_sites <- nrow(freq)
block_id <- 0
site <- 1
list_loci <- c()
    
while (site < n_sites)
{
  if (length(list_loci) > 0)
  {
    if (freq$POS[site] > list_loci[length(list_loci)])
    {
      list_loci <- c()
    }
  }
  if (!(freq$POS[site] %in% list_loci))
  {
    sub_A <- genotype[which(genotype$POS == freq$POS[site]), ] 
    nbNA <- nrow(listNA[which((listNA$POS == freq$POS[site]) & !(listNA$ind %in% exclud_ind_Cg)),])/2
    sub_het <- sub_A[which(as.character(sub_A$genotype) == "Het"), ]
    num_Het_A <- nrow(sub_het)
    num_Hom_A <- nrow(sub_A[which(as.character(sub_A$genotype) == "Hom"), ])
        
    # if the mutation is only present in the heterozygous state, or present in all individuals and heterozygous in some:
      
    if ((num_Hom_A == 0) || ((num_Het_A > 0) && ((num_Het_A + num_Hom_A + nbNA) >= (nbindtot - errind))))
    {
      # list of heterozygous individuals:
      list_het <- sub_het$ind
      # number of heterozygous individuals:
      num_het <- length(list_het)
      # site number:
      site_het <- freq$POS[site]
      # block number:
      block_id <- block_id + 1
      nr <- nrow(sub_A)
          
      # block data.frame holds scaffold nb, block nb, site nb and genotypes of the different individuals:
      block <- data.frame(rep(chrom, nr), rep(block_id, nr), rep(site_het, nr), sub_A$ind, sub_A$genotype, sub_A$mut_type)
      nbsites <- 1
      site_block <- site + 1
          
      # looks for other sites with similar heterozygosity pattern in the next dist_max bp:
        
      while ((site_block <= n_sites) && (freq$POS[site_block] - site_het <= dist_max))
      {
        if (!(freq$POS[site_block] %in% list_loci))
        {
          sub_A <- genotype[which(genotype$POS == freq$POS[site_block]), ] 
          nbNA <- nrow(listNA[which(listNA$POS == freq$POS[site_block]),])/2
          sub_het <- sub_A[which(as.character(sub_A$genotype) == "Het"), ]
          num_Het_A <- nrow(sub_het)
          num_Hom_A <- nrow(sub_A[which(as.character(sub_A$genotype) == "Hom"), ])
              
          # the mutation must be heterozygous in the same individuals, and present only in the heterozygous state or present in all individuals:
              
          if ((length(intersect(sub_het$ind, list_het)) >= ceiling(num_het * (1 - fact))) 
              && (num_Het_A <= floor(num_het * (1 + fact))) 
              && ((num_Hom_A <= errind) || ((num_Het_A + num_Hom_A + nbNA) >= (nbindtot - errind))))
          {
            list_loci <- c(list_loci, freq$POS[site_block])
            list_loci <- sort(list_loci, decreasing=FALSE)
                
            # update the list of heterozygous individuals if needed:
                
            if (num_Het_A > num_het)
            {
              list_het <- sub_het$ind
              num_het <- length(list_het)
            }
            # site number:
            site_het <- freq$POS[site_block]
            nbsites <- nbsites + 1
            nr <- nrow(sub_A)
            # add new site info to block data.frame:
            block2 <- data.frame(rep(chrom, nr), rep(block_id, nr), rep(site_het, nr), sub_A$ind, sub_A$genotype, sub_A$mut_type)
            block <- rbind(block, block2)
          }
        }
        site_block <- site_block + 1
      }
      # after exiting from the while loop (no more site matching the pattern), write info in output file:
      if (nbsites >= nbsites_min)
      {
        write.table(block, paste(folder_block,"Cg",chrom,"_blocks.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
      }
      # if the number of sites matching the pattern is not high enough, block is discarded:
      else
      {
        block_id <- block_id - 1
      }
    }
  }
  site <- site + 1
}
