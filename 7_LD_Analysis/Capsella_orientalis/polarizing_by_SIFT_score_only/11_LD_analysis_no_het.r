rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_orientalis/polarizing_by_SIFT_score_only/")
scaffold <- seq(1,8,1)
mut <- c("del","m_del","neutr")

data_tot_freq <- numeric()
data_tot_genotype <- numeric()

for (j in scaffold)
{	
	data_scaffold_freq <- numeric()
    data_scaffold_freq_gene <- numeric()
	data_scaffold_genotype <- numeric()
		
	for (k in mut)
	{
		data_freq <- read.table(paste("Co",j,"_",k,"_freq_2.txt",sep = ""), header=TRUE, sep="\t")

        data_freq_gene <- read.table(paste("Co",j,"_",k,"_freq_gene.txt",sep = ""), header=TRUE, sep="\t")
			
		data_genotype <- read.table(paste("Co",j,"_",k,"_genotype.txt",sep = ""), header=TRUE, sep="\t")
			
		nrow_freq <- nrow(data_freq)

        nrow_freq_gene <- nrow(data_freq_gene)
			
		nrow_genotype <- nrow(data_genotype)
		
		data_freq$mut_type <- rep(k,nrow_freq)

        data_freq_gene$mut_type <- rep(k,nrow_freq_gene)
			
		data_genotype$mut_type <- rep(k,nrow_genotype)
			
		data_freq <- data_freq[which(!(data_freq$Freq==0 | data_freq$Freq==1)),]

        data_freq_gene <- data_freq_gene[which(!(data_freq_gene$Freq==0 | data_freq_gene$Freq==1)),]
		
		data_genotype <- data_genotype[which(data_genotype$POS %in% data_freq$POS),]
		
		data_sites_het <- unique(data_genotype[which(data_genotype$genotype == "Het"),]$POS)
		
		data_freq <- data_freq[which(!(data_freq$POS %in% data_sites_het)),]

        data_freq_gene <- data_freq_gene[which(!(data_freq_gene$POS %in% data_sites_het)),]
		
		data_genotype <- data_genotype[which(!(data_genotype$POS %in% data_sites_het)),]

        write.table(data_freq_gene, paste("Co",j,"_",k,"_freq_gene_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
        write.table(data_genotype, paste("Co",j,"_",k,"_genotype_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
						
		data_scaffold_freq <- rbind(data_scaffold_freq, data_freq)
        data_scaffold_freq_gene <- rbind(data_scaffold_freq_gene, data_freq_gene)
		data_scaffold_genotype <- rbind(data_scaffold_genotype, data_genotype)
			
		data_tot_freq <- rbind(data_tot_freq, data_freq)
		data_tot_genotype <- rbind(data_tot_genotype, data_genotype)
	}
		
	write.table(data_scaffold_freq, paste("Co",j,"_freq_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)

    write.table(data_scaffold_freq_gene, paste("Co",j,"_freq_gene_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
		
	write.table(data_scaffold_genotype, paste("Co",j,"_genotype_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)
}
	
data_tot_freq <- data_tot_freq[which(!(data_tot_freq$Freq==0 | data_tot_freq$Freq==1)),]
	
write.table(data_tot_freq, paste("Co_freq_no_het.txt",sep = ""), quote = FALSE, sep = "\t", col.names = TRUE, row.names = FALSE)

