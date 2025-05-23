setwd(".../7_LD_Analysis/Drosophila_melanogaster/")

chrom <- c("2R","3R","2L","3L","X")

for (l in chrom)
{
    SNP <- read.table(paste("Dmel_",l,sep=""), header=TRUE, sep="\t")
    
    Sift <- read.table(paste("Sift_Dmel_",l,".txt",sep =""), header=TRUE, sep="\t")
    
    sites <- data.frame(POS = Sift$POS[!duplicated(Sift$POS)])
    
    write.table(merge(x=SNP , y= sites, by="POS", all=FALSE), file = paste("Dmel_",l,"_Sift",".txt",sep =""), sep = "\t", quote = FALSE, row.names = FALSE)
}
