rm(list = ls())
setwd(".../7_LD_Analysis/Drosophila_melanogaster/")
mut <- c("del","m_del","neutr")

j<-"2L"

for (k in mut)
{
    data_mut <- read.table(paste("Dmel_",j,"_",k,".txt",sep = ""), header=TRUE, sep="\t")
    
    v_POS <- numeric()
    v_CHROM <- character()
    v_ind <- character()
    v_Freq <- numeric()
    v_n_ind <- numeric()
    
    headers <- data.frame(POS = v_POS, CHROM = v_CHROM, ind = v_ind)
    write.table(headers, paste("Dmel_",j,"_",k,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t")
    
    headers <- data.frame(POS = v_POS, CHROM = v_CHROM, Freq = v_Freq, n_ind = v_n_ind)
    write.table(headers, paste("Dmel_",j,"_",k,"_freq.txt",sep = ""), quote = FALSE, sep = "\t")
    
    i <- 1
    
    while (i <= nrow(data_mut))
    {
        site <- data_mut$POS[i]
        sub_site <- data_mut[which(data_mut$POS == site),]
        
        n_tot <- length(na.omit(sub_site$nucl))
        
        if (as.character(k) == "neutr")
        {
            rand_nucl<-sample(unique(na.omit(sub_site$nucl)),1)
            sub_site_der <- sub_site[which(sub_site$nucl == rand_nucl),]
        } else {
            sub_site_der <- sub_site[which(sub_site$SIFT_SCORE < 1),]
        }
        
        write.table(sub_site_der[,c(-4,-5)], paste("Dmel_",j,"_",k,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        
        line <- data.frame(POS = data_mut$POS[i], CHROM = j, Freq = nrow(sub_site_der) / n_tot, n_ind = n_tot)
        write.table(line, paste("Dmel_",j,"_",k,"_freq.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        
        i <- i + nrow(sub_site)
    }
}
