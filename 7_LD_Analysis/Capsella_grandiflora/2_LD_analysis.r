rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/")
folder_Sift <- ".../Sift_annotation/"
folder_gen <- ".../Reference_genome/"
scaffold <- seq(1,8,1)

for (l in scaffold)
{
    SNP <- read.table(paste(folder_gen,"Cg",l,sep =""), header=TRUE, sep="\t")
    
    v_col <- c("CHROM_POS", "NUM_CHROM", "POS", "REF","ALT")
    
    for (i in c(1:(ncol(SNP)-5)))
    {
        v_col <- c(v_col, paste("ind_",i,sep=""))
    }
    
    colnames(SNP) <- v_col
    
    write.table(SNP, file = paste("Cg",l,".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
    
    sites <- data.frame(POS = SNP$POS)

    Sift <- read.table(paste(folder_Sift,"Sift_Cr145_",l,".txt",sep =""), header=TRUE, sep="\t")

    write.table(merge(x= Sift, y=sites, by="POS", all=FALSE), file = paste("Sift_Cg","_",l,".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}

for (l in scaffold)
{
    SNP <- read.table(paste("Cg",l,".txt",sep=""), header=TRUE, sep="\t")
    
    Sift <- read.table(paste("Sift_Cg_",l,".txt",sep =""), header=TRUE, sep="\t")

    sites <- data.frame(POS = Sift$POS[!duplicated(Sift$POS)])
    
    write.table(merge(x=SNP , y= sites, by="POS", all=FALSE), file = paste("Cg_",l,"_Sift",".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}
