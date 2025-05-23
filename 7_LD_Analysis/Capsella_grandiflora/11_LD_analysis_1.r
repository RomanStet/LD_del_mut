rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/")
i<-"Cg"
j<-1

mut <- c("del","m_del")
num_ind <- 182
ind_excl <- c(22,43,45,46,52,53,64,88,90,109,111,146)
list_ind <- seq(1,num_ind,1)[-ind_excl]
min_ind <- length(list_ind)/2

dist_max <- 1500
window <- 60
size <- dist_max/window

data_NA <- read.table(paste(i,j,"_NA.txt",sep = ""), header=TRUE, sep="\t")

for (k in mut)
{
    genotype <- read.table(paste(i,j,"_",k,"_genotype.txt",sep = ""), header=TRUE, sep="\t")
    freq <- na.omit(read.table(paste(i,j,"_",k,"_freq_gene.txt",sep = ""), header=TRUE, sep="\t"))
    
    n_sites <- nrow(freq)
    
    v_Delta_AB <- numeric()
    v_Delta_AB_sqrd <- numeric()
    v_D_AB_A <- numeric()
    v_D_AB_B <- numeric()
    v_Delta_AB_A <- numeric()
    v_D_AB_AB <- numeric()
    v_p_A_p_B_Delta_AB <- numeric()
    v_p_A_Delta_AB <- numeric()
    v_p_B_Delta_AB <- numeric()
    v_p_A_plus_p_B_Delta_AB <- numeric()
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
    v_nucl_Neslia_A <- character()
    v_nucl_Neslia_B <- character()
    v_nucl_A <- character()
    v_nucl_B <- character()
    
    headers <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd, D_AB_A = v_D_AB_A, D_AB_B = v_D_AB_B, Delta_AB_A = v_Delta_AB_A,
    D_AB_AB = v_D_AB_AB, p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
    p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
    Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = v_num_ind, gene_A = v_gene_A, gene_B = v_gene_B,
    nucl_Neslia_A = v_nucl_Neslia_A, nucl_Neslia_B = v_nucl_Neslia_B, nucl_A = v_nucl_A, nucl_B = v_nucl_B)
    
    write.table(headers, paste(i,j,"_",k,"_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t")
    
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
            num_Het_A <- nrow(sub_A[which(as.character(sub_A$genotype) == "Het"), ])
            num_Hom_A <- nrow(sub_A[which(as.character(sub_A$genotype) == "Hom"), ])
            
            p_A <- (2*num_Hom_A + num_Het_A) / (2*length(comm_ind))
            
            sub_B <- genotype[which((genotype$POS == freq$POS[l]) & (genotype$ind %in% comm_ind)), ]
            num_Het_B <- nrow(sub_B[which(as.character(sub_B$genotype) == "Het"), ])
            num_Hom_B <- nrow(sub_B[which(as.character(sub_B$genotype) == "Hom"), ])
            
            p_B <- (2*num_Hom_B + num_Het_B) / (2*length(comm_ind))
            
            if ((p_A == 0) | (p_A == 1) | (p_B == 0) | (p_B == 1))
            {
                next
            }
            
            v_Delta_AB_ind <- numeric()
            v_D_AB_A_ind <- numeric()
            v_D_AB_B_ind <- numeric()
            v_Delta_AB_A_ind <- numeric()
            v_D_AB_AB_ind <- numeric()
            
            for (m in comm_ind)
            {
                sum_X_A <- 0
                sum_X_B <- 0
                prod_X_A <- 0
                prod_X_B <- 0
                
                if (!(m %in% sub_A$ind))
                {
                    sum_X_A <- 0
                    prod_X_A <- 0
                }else
                {
                    if (m %in% sub_A[which(as.character(sub_A$genotype) == "Het"),]$ind)
                    {
                        sum_X_A <- 1
                        prod_X_A <- 0
                    }
                    else
                    {
                        sum_X_A <- 2
                        prod_X_A <- 1
                    }
                }
                
                if (!(m %in% sub_B$ind))
                {
                    sum_X_B <- 0
                    prod_X_B <- 0
                }else
                {
                    if (m %in% sub_B[which(as.character(sub_B$genotype) == "Het"),]$ind)
                    {
                        sum_X_B <- 1
                        prod_X_B <- 0
                    }
                    else
                    {
                        sum_X_B <- 2
                        prod_X_B <- 1
                    }
                }
                
                v_Delta_AB_ind <- c(v_Delta_AB_ind, (sum_X_A - 2*p_A)*(sum_X_B - 2*p_B))
                v_D_AB_A_ind <- c(v_D_AB_A_ind, p_A^2*sum_X_B - 2*p_A^2*p_B + 2*p_A*p_B*sum_X_A - p_A*sum_X_A*sum_X_B + prod_X_A*(-2*p_B+sum_X_B))
                v_D_AB_B_ind <- c(v_D_AB_B_ind, p_B^2*sum_X_A - 2*p_B^2*p_A + 2*p_A*p_B*sum_X_B - p_B*sum_X_A*sum_X_B + prod_X_B*(-2*p_A+sum_X_A))
                v_Delta_AB_A_ind <- c(v_Delta_AB_A_ind, prod_X_A*sum_X_B + prod_X_B*sum_X_A - p_A*(sum_X_A*sum_X_B+2*prod_X_B)
                - p_B*(sum_X_A*sum_X_B+2*prod_X_A) + 2*p_A*p_B*(sum_X_A+sum_X_B-p_A-p_B) + p_A^2*sum_X_B+p_B^2*sum_X_A)
                v_D_AB_AB_ind <- c(v_D_AB_AB_ind, p_A^2*p_B^2 - p_A*p_B^2*sum_X_A - p_A^2*p_B*sum_X_B + p_A*p_B*sum_X_A*sum_X_B
                + prod_X_A*(p_B^2-p_B*sum_X_B) + prod_X_B*(p_A^2-p_A*sum_X_A) + prod_X_A*prod_X_B)
            }
            
            v_pq_AB <- p_A*(1-p_A)*p_B*(1-p_B)
            v_p_A <- p_A
            v_p_B <- p_B
            v_Delta_AB <- mean(v_Delta_AB_ind)/2
            v_Delta_AB_sqrd <- (mean(v_Delta_AB_ind)/2)^2
            v_D_AB_A <- mean(v_D_AB_A_ind)/2
            v_D_AB_B <- mean(v_D_AB_B_ind)/2
            v_Delta_AB_A <- mean(v_Delta_AB_A_ind)/2
            v_D_AB_AB <- mean(v_D_AB_AB_ind)
            v_p_A_p_B_Delta_AB <- (1-2*p_A)*(1-2*p_B)*(mean(v_Delta_AB_ind)/2)
            v_p_A_Delta_AB <- p_A*(mean(v_Delta_AB_ind)/2)
            v_p_B_Delta_AB <- p_B*(mean(v_Delta_AB_ind)/2)
            v_p_A_plus_p_B_Delta_AB <- (p_A+p_B)*(mean(v_Delta_AB_ind)/2)
            v_dist <- distance
            v_dist_class <- (floor(distance/size)*size+floor(distance/size)*size+size)/2
            v_pos_A <- freq$POS[n]
            v_pos_B <- freq$POS[l]
            v_gene_A <- freq$name[n]
            v_gene_B <- freq$name[l]
            v_nucl_Neslia_A <- freq$nucl_Neslia[n]
            v_nucl_Neslia_B <- freq$nucl_Neslia[l]
            v_nucl_A <- freq$nucl[n]
            v_nucl_B <- freq$nucl[l]
            
            line <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd, D_AB_A = v_D_AB_A, D_AB_B = v_D_AB_B, Delta_AB_A = v_Delta_AB_A,
            D_AB_AB = v_D_AB_AB, p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
            p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
            Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = length(comm_ind), gene_A = v_gene_A, gene_B = v_gene_B,
            nucl_Neslia_A = v_nucl_Neslia_A, nucl_Neslia_B = v_nucl_Neslia_B, nucl_A = v_nucl_A, nucl_B = v_nucl_B)
            
            write.table(line, paste(i,j,"_",k,"_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        }
    }
}
