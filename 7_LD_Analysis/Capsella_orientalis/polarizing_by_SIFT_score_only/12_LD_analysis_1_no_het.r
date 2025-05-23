rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_orientalis/polarizing_by_SIFT_score_only/")
i<-"Co"
j<-1

mut <- c("del","m_del","neutr")
num_ind <- 33
ind_excl <- c(4,9,11,14,23,29,30,31)
list_ind <- seq(1,num_ind,1)[-ind_excl]
min_ind <- length(list_ind)/2

dist_max <- 1500
window <- 60
size <- dist_max/window

data_NA <- read.table(paste(i,j,"_NA.txt",sep = ""), header=TRUE, sep="\t")

for (k in mut)
{
    genotype <- read.table(paste(i,j,"_",k,"_genotype_no_het.txt",sep = ""), header=TRUE, sep="\t")
    freq <- na.omit(read.table(paste(i,j,"_",k,"_freq_gene_no_het.txt",sep = ""), header=TRUE, sep="\t"))
    
    n_sites <- nrow(freq)
    
    v_D_AB <- numeric()
	v_D_AB_sqrd <- numeric()
	v_p_A_p_B_D_AB <- numeric()
	v_p_A_D_AB <- numeric()
	v_p_B_D_AB <- numeric()
	v_p_A_plus_p_B_D_AB <- numeric()
    v_pq_AB <- numeric()
    v_p_A <- numeric()
    v_p_B <- numeric()
    v_dist <- numeric()
    v_dist_class <- numeric()
    v_pos_A <- numeric()
    v_pos_B <- numeric()
    v_num_ind <- numeric()
    v_gene_A <- character()
    v_gene_B <- character()
    v_nucl_A <- character()
    v_nucl_B <- character()
    
    headers <- data.frame(D_AB = v_D_AB, D_AB_sqrd = v_D_AB_sqrd,
			p_A_p_B_D_AB = v_p_A_p_B_D_AB, p_A_D_AB = v_p_A_D_AB, p_B_D_AB = v_p_B_D_AB,
			p_A_plus_p_B_D_AB = v_p_A_plus_p_B_D_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
            Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = v_num_ind, gene_A = v_gene_A, gene_B = v_gene_B,
            nucl_A = v_nucl_A, nucl_B = v_nucl_B)
    
    write.table(headers, paste(i,j,"_",k,"_D_AB.txt",sep = ""), quote = FALSE, sep = "\t")
    
    for (n in c(1:n_sites))
    {
        if (freq$Freq[n] == 0 | freq$Freq[n] == 1)
        {
            next
        }
        
        sub_class <- freq[which( (freq$POS>freq$POS[n]) & (freq$POS<= (freq$POS[n] + dist_max)) ), ]
        
        n_sites_sub_class <- nrow(sub_class)
        
        if(n_sites_sub_class == 0)
        {
            next
        }
        
        NA_A <- unique(as.numeric(gsub(".*?([0-9]+).*", "\\1",data_NA[which(data_NA$POS == freq$POS[n]),]$ind_chr)))
        
        ind_A <- list_ind[!list_ind %in% NA_A]
        
        for (l in c((n+1):(n+n_sites_sub_class)))
        {
            if (freq$Freq[l] == 0 | freq$Freq[l] == 1)
            {
                next
            }
            
            distance <- freq$POS[l] - freq$POS[n]
            
            if (distance == 0 | distance > dist_max)
            {
                next
            }
            
            NA_B <- unique(as.numeric(gsub(".*?([0-9]+).*", "\\1",data_NA[which(data_NA$POS == freq$POS[l]),]$ind_chr)))
            
            ind_B <- list_ind[!list_ind %in% NA_B]
            
            comm_ind <- intersect(ind_A, ind_B)
            
            if (length(comm_ind) <= min_ind)
            {
                next
            }
            
            sub_A <- genotype[which((genotype$POS == freq$POS[n]) & (genotype$ind %in% comm_ind)), ]
            num_Hom_A <- nrow(sub_A[which(as.character(sub_A$genotype) == "Hom"), ])
            
            p_A <- (2*num_Hom_A) / (2*length(comm_ind))
            
            sub_B <- genotype[which((genotype$POS == freq$POS[l]) & (genotype$ind %in% comm_ind)), ]
            num_Hom_B <- nrow(sub_B[which(as.character(sub_B$genotype) == "Hom"), ])
            
            p_B <- (2*num_Hom_B) / (2*length(comm_ind))
            
            if ((p_A == 0) | (p_A == 1) | (p_B == 0) | (p_B == 1))
            {
                next
            }

            v_D_AB_ind <- numeric()
							
			for (m in comm_ind)
			{
				X_A <- 0
				X_B <- 0

				if (m %in% sub_A$ind)
				{
					X_A <- 1
				} else {
					X_A <- 0
				}
						
				if (m %in% sub_B$ind)
				{
					X_B <- 1
				} else {
					X_B <- 0
				}
							
				v_D_AB_ind <- c(v_D_AB_ind, (X_A - p_A)*(X_B - p_B))
			}
							
			v_pq_AB <- p_A*(1-p_A)*p_B*(1-p_B)
			v_p_A <- p_A
			v_p_B <- p_B
			v_D_AB <- mean(v_D_AB_ind)
			v_D_AB_sqrd <- (mean(v_D_AB_ind))^2
			v_p_A_p_B_D_AB <- (1-2*p_A)*(1-2*p_B)*(mean(v_D_AB_ind))
			v_p_A_D_AB <- p_A*(mean(v_D_AB_ind))
			v_p_B_D_AB <- p_B*(mean(v_D_AB_ind))
			v_p_A_plus_p_B_D_AB <- (p_A+p_B)*(mean(v_D_AB_ind))
			v_dist <- distance
			v_dist_class <- (floor(distance/size)*size+floor(distance/size)*size+size)/2
			v_pos_A <- freq$POS[n]
			v_pos_B <- freq$POS[l]
            v_gene_A <- freq$name[n]
            v_gene_B <- freq$name[l]
            v_nucl_A <- freq$nucl[n]
            v_nucl_B <- freq$nucl[l]
            
            line <- data.frame(D_AB = v_D_AB, D_AB_sqrd = v_D_AB_sqrd,
			p_A_p_B_D_AB = v_p_A_p_B_D_AB, p_A_D_AB = v_p_A_D_AB, p_B_D_AB = v_p_B_D_AB,
			p_A_plus_p_B_D_AB = v_p_A_plus_p_B_D_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
            Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = length(comm_ind), gene_A = v_gene_A, gene_B = v_gene_B,
            nucl_A = v_nucl_A, nucl_B = v_nucl_B)
            
            write.table(line, paste(i,j,"_",k,"_D_AB.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        }
    }
}
