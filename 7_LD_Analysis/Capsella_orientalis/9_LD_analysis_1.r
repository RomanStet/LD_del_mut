rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_orientalis/")
folder_genes <- ".../7_LD_Analysis/Capsella_grandiflora/"
mut <- c("del","m_del","neutr")

i<-1

single_genes <- read.table(paste(folder_genes,"Cg",i,"_genes.txt",sep=""), header=TRUE, sep="\t")

for (k in mut)
{
  freq <- read.table(paste("Co",i,"_",k,"_freq_2.txt",sep=""), header=TRUE, sep="\t")
  nr <- nrow(freq)
  freq_gene <- data.frame()
  gene <- 1
  for (j in c(1:nr))
  {
    while (freq[j,]$POS > single_genes[gene,]$posmax)
    {
      gene <- gene + 1
    }
    if (freq[j,]$POS >= single_genes[gene,]$posmin)
    {
      freq_gene <- rbind(freq_gene, data.frame(POS = freq[j,]$POS, CHROM = freq[j,]$CHROM, nucl_Neslia = freq[j,]$nucl_Neslia, nucl = freq[j,]$nucl, Freq = freq[j,]$Freq, n_ind = freq[j,]$n_ind, posmin = single_genes[gene,]$posmin, posmax = single_genes[gene,]$posmax, name = single_genes[gene,]$name))
    }
    else
    {
      freq_gene <- rbind(freq_gene, data.frame(POS = freq[j,]$POS, CHROM = freq[j,]$CHROM, nucl_Neslia = freq[j,]$nucl_Neslia, nucl = freq[j,]$nucl, Freq = freq[j,]$Freq, n_ind = freq[j,]$n_ind, posmin = NA, posmax = NA, name = NA))
    }
  }
  write.table(freq_gene, paste("Co",i,"_",k,"_freq_gene.txt",sep=""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
}
