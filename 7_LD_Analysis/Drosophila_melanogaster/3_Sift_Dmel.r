setwd(".../7_LD_Analysis/Drosophila_melanogaster/")

folder_Sift <- ".../Sift_annotation/"

chrom <- c("2R","3R","2L","3L","X")

for (l in chrom)
{
    SNP <- read.table(paste("Dmel_",l,sep =""), header=TRUE, sep="\t")
    
    v_col <- c("CHROM_POS", "NUM_CHROM", "POS", "REF","ALT")
    
    for (i in c(1:(ncol(SNP)-5)))
    {
        v_col <- c(v_col, paste("ind_",i,sep=""))
    }
    
    colnames(SNP) <- v_col
    
    write.table(SNP, file = paste("Dmel",l,".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
    
    sites <- data.frame(POS = SNP$POS)
    
    Sift <- read.table(paste(folder_Sift,"Sift",l,sep =""), header=TRUE, sep="\t")
    
    write.table(merge(x= Sift, y=sites, by="POS", all=FALSE), file = paste("Sift_Dmel_",l,".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}

