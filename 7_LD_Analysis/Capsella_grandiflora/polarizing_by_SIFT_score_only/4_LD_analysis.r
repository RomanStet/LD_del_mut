rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/polarizing_by_SIFT_score_only/")
folder<-".../7_LD_Analysis/Capsella_grandiflora/"
scaffold <- seq(1,8,1)

for (l in scaffold)
{
    SNP <- read.table(paste(folder,"Cg_",l,"_Sift",sep=""), header=TRUE, sep="\t")
    
    v_col <- c("POS", "CHROM_POS", "CHROM", "REF", "ALT")
    
    for (i in c(1:(length(colnames(SNP))-5)))
    {
        if (i %% 2 == 1)
        {
            chr <- 1
        }
        else
        {
            chr <- 2
        }
        
        v_col <- c(v_col, paste("ind_",ceiling(i/2),"_",chr,sep=""))
    }
    
    colnames(SNP) <- v_col
    
    write.table(SNP, file = paste("Cg_",l,"_Sift_2",".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}
