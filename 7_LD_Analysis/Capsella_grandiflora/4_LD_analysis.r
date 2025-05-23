rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/")
folder_Sift <- ".../Sift_annotation/"
folder_Neslia <- ".../Neslia_sequence/"
scaffold <- seq(1,8,1)

for (l in scaffold)
{
    SNP <- read.table(paste("Cg",l,"Sift",sep="_"), header=TRUE, sep="\t")
    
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
    
    Neslia <- read.table(paste(folder_Neslia,"Neslia_",l,sep =""), header=TRUE, sep="\t")
    
    colnames(Neslia) <- c("CHROM", "POS", "Neslia")
    
    merged <- merge(x=SNP , y= Neslia, by=c("POS","CHROM"), all=FALSE)
    
    merged <- merged[order(merged$POS), ]
    
    write.table(merged, file = paste("Cg_",l,"_Sift_2",".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}
