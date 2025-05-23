rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/polarizing_by_SIFT_score_only/")
folder=".../8_SV_Analysis/1_Block_detection/"
j <- 1
k <- "del"

plim <- 0.05
factor <- 1.3
nbhetmin <- 1

blocks <- read.table(paste(folder,"Cg",j,"_bloc_stats_cover_nb.txt",sep = ""), header=TRUE, sep="\t")

LD <- read.table(paste("Cg",j,"_",k,"_Delta_AB.txt",sep = ""), header=TRUE, sep="\t")
n_pairs <- nrow(LD)
n_bloc <- nrow(blocks)
LD_without_bloc <- data.frame()

for (n in c(1:n_pairs))
{
    test <- 1
    for (b in c(1:n_bloc))
    {
        if (((LD$pos_A[n] >= blocks$start[b]) & (LD$pos_A[n] <= blocks$end[b]) & ((blocks$all_het[b] == 1) | ((blocks$p_val[b] <= plim) & (blocks$cov_bloc_scaled_mean[b] > factor * blocks$cov_no_bloc_scaled_mean[b]) & (blocks$nb_het[b] >= nbhetmin)))) | ((LD$pos_B[n] >= blocks$start[b]) & (LD$pos_B[n] <= blocks$end[b]) & ((blocks$all_het[b] == 1) | ((blocks$p_val[b] <= plim) & (blocks$cov_bloc_scaled_mean[b] > factor * blocks$cov_no_bloc_scaled_mean[b]) & (blocks$nb_het[b] >= nbhetmin)))))
        {
            test <- 0
            break
        }
    }
    if (test == 1)
    {
        LD_without_bloc <- rbind(LD_without_bloc, LD[n,])
    }
}
colnames(LD_without_bloc) <- colnames(LD)
write.table(LD_without_bloc, paste("Cg",j,"_",k,"_Delta_AB_without_bloc_fact", factor, "_nbhet", nbhetmin, ".txt",sep = ""), quote = FALSE, sep = "\t", row.names = FALSE)
