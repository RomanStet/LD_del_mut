rm(list = ls())
library("dplyr")
setwd(".../7_LD_Analysis/Capsella_grandiflora/")
folder_genes <- ".../Reference_genome/"

all_genes <- read.table(paste(folder_genes,"Cr145_genes.txt",sep=""), header=FALSE, sep="\t")

all_genes_simpl <- subset(all_genes, select = -c(2,3,6,7,8))
all_genes_simpl <- setNames(all_genes_simpl, c("chrom","posmin","posmax","name"))
all_genes_simpl <- arrange(all_genes_simpl,name)

v_chrom <- character()
v_posmin <- numeric()
v_posmax <- numeric()
v_name <- character()

scaffold <- seq(1,8,1)

for (i in scaffold)
{
  gene_chrom <- all_genes_simpl[which(all_genes_simpl$chrom == paste("SCF_", i, sep ="")),]
  single_gene <- data.frame(chrom = v_chrom, posmin = v_posmin, posmax = v_posmax, name = v_name)
  j<-1
  while (j <= nrow(gene_chrom))
  {
    sub_gene <- gene_chrom[which(gene_chrom$name == gene_chrom[j,]$name),]
    single_gene <- rbind(single_gene, data.frame(chrom = gene_chrom[j,]$chrom, posmin = min(sub_gene$posmin), posmax = max(sub_gene$posmax), name = gene_chrom[j,]$name))
    j <- j + nrow(sub_gene)
  }
  write.table(single_gene, paste("Cg",i,"_genes.txt",sep=""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
}
