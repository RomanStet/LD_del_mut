rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_orientalis/polarizing_by_SIFT_score_only/")
mut <- c("del","m_del","neutr")

data_tot_freq <- numeric()
data_tot_genotype <- numeric()

m<-"Co"

j<-1

data_scaffold_freq <- numeric()
data_scaffold_genotype <- numeric()

for (k in mut)
{
    data_freq <- read.table(paste(m,j,"_",k,"_freq_2.txt",sep = ""), header=TRUE, sep="\t")
    
    data_genotype <- read.table(paste(m,j,"_",k,"_genotype.txt",sep = ""), header=TRUE, sep="\t")
    
    nrow_freq <- nrow(data_freq)
    
    nrow_genotype <- nrow(data_genotype)

    data_freq$mut_type <- rep(k,nrow_freq)
    
    data_genotype$mut_type <- rep(k,nrow_genotype)
                
    data_scaffold_freq <- rbind(data_scaffold_freq, data_freq)
    data_scaffold_genotype <- rbind(data_scaffold_genotype, data_genotype)
    
    data_tot_freq <- rbind(data_tot_freq, data_freq)
    data_tot_genotype <- rbind(data_tot_genotype, data_genotype)
}

data_scaffold_freq <- data_scaffold_freq[which(!(data_scaffold_freq$Freq==0 | data_scaffold_freq$Freq==1)),]

write.table(data_scaffold_freq, paste(m,j,"_freq_2.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = TRUE, row.names = FALSE)

data_scaffold_genotype <- data_scaffold_genotype[which(data_scaffold_genotype$POS %in% data_scaffold_freq$POS),]

write.table(data_scaffold_genotype, paste(m,j,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = TRUE, row.names = FALSE)
