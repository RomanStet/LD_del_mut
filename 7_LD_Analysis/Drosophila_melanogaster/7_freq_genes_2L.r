rm(list = ls())
setwd(".../7_LD_Analysis/Drosophila_melanogaster/")
folder=".../Reference_genome/"
mut <- c("del","m_del","neutr")

i<-"2L"

single_genes <- read.table(paste(folder,"Dmel_",i,"_genes.txt",sep=""), header=TRUE, sep="\t")

for (k in mut)
{
  freq <- read.table(paste("Dmel_",i,"_",k,"_freq.txt",sep=""), header=TRUE, sep="\t")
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
      freq_gene <- rbind(freq_gene, data.frame(POS = freq[j,]$POS, CHROM = freq[j,]$CHROM, Freq = freq[j,]$Freq, n_ind = freq[j,]$n_ind, posmin = single_genes[gene,]$posmin, posmax = single_genes[gene,]$posmax, name = single_genes[gene,]$name))
    }
    else
    {
      freq_gene <- rbind(freq_gene, data.frame(POS = freq[j,]$POS, CHROM = freq[j,]$CHROM, Freq = freq[j,]$Freq, n_ind = freq[j,]$n_ind, posmin = NA, posmax = NA, name = NA))
    }
  }
  write.table(freq_gene, paste("Dmel_",i,"_",k,"_freq_gene.txt",sep=""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
}
