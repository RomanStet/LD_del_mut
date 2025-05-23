rm(list = ls())
setwd(".../7_LD_Analysis/Drosophila_melanogaster/")
j<-"2L"

mut <- c("del","m_del")
min_ind <- 190/2

dist_max <- 1500
window <- 60
size <- dist_max/window

data_NA <- read.table(paste("Dmel_",j,"_NA.txt",sep = ""), header=TRUE, sep="\t")
names_ind <- read.table("/Accession_SRA_Number/names.txt", header=TRUE, sep="\t")

for (k in mut)
{
    genotype <- read.table(paste("Dmel_",j,"_",k,"_genotype.txt",sep = ""), header=TRUE, sep="\t")
    freq <- na.omit(read.table(paste("Dmel_",j,"_",k,"_freq_gene.txt",sep = ""), header=TRUE, sep="\t"))
    
    n_sites <- nrow(freq)
    
    v_Delta_AB <- numeric()
    v_Delta_AB_sqrd <- numeric()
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
    
    headers <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd,
    p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
    p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
    Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = v_num_ind, gene_A = v_gene_A, gene_B = v_gene_B)
    
    write.table(headers, paste("Dmel_",j,"_",k,"_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t")
    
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
        
        NA_A <- data_NA[which(data_NA$POS == freq$POS[n]),]$ind
        
        ind_A <- names_ind$name[!(names_ind$name %in% NA_A)]
        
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
            
            NA_B <- data_NA[which(data_NA$POS == freq$POS[l]),]$ind
            
            ind_B <- names_ind$name[!(names_ind$name %in% NA_B)]
            
            comm_ind <- intersect(ind_A, ind_B)
            
            if (length(comm_ind) <= min_ind)
            {
                next
            }
            
            sub_A <- genotype[which((genotype$POS == freq$POS[n]) & (genotype$ind %in% comm_ind)), ]
            p_A <- nrow(sub_A) / length(comm_ind)
            
            sub_B <- genotype[which((genotype$POS == freq$POS[l]) & (genotype$ind %in% comm_ind)), ]
            p_B <- nrow(sub_B) / length(comm_ind)
            
            if ((p_A == 0) | (p_A == 1) | (p_B == 0) | (p_B == 1))
            {
                next
            }
            
            v_Delta_AB_ind <- numeric()
            
            for (m in comm_ind)
            {
                if (!(m %in% sub_A$ind))
                {
                    X_A <- 0
                }else
                {
                    X_A <- 1
                }
                
                if (!(m %in% sub_B$ind))
                {
                    X_B <- 0
                }else
                {
                    X_B <- 1
                }
                
                v_Delta_AB_ind <- c(v_Delta_AB_ind, (X_A - p_A)*(X_B - p_B))
            }
            
            v_pq_AB <- p_A*(1-p_A)*p_B*(1-p_B)
            v_p_A <- p_A
            v_p_B <- p_B
            v_Delta_AB <- mean(v_Delta_AB_ind)
            v_Delta_AB_sqrd <- (v_Delta_AB)^2
            v_p_A_p_B_Delta_AB <- (1-2*p_A)*(1-2*p_B)*(v_Delta_AB)
            v_p_A_Delta_AB <- p_A*(v_Delta_AB)
            v_p_B_Delta_AB <- p_B*(v_Delta_AB)
            v_p_A_plus_p_B_Delta_AB <- (p_A+p_B)*(v_Delta_AB)
            v_dist <- distance
            v_dist_class <- (floor(distance/size)*size+floor(distance/size)*size+size)/2
            v_pos_A <- freq$POS[n]
            v_pos_B <- freq$POS[l]
            v_gene_A <- freq$name[n]
            v_gene_B <- freq$name[l]
            
            line <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd, p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
            p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
            Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = length(comm_ind), gene_A = v_gene_A, gene_B = v_gene_B)
            
            write.table(line, paste("Dmel_",j,"_",k,"_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        }
    }
}

if (FALSE) {
genotype_del <- read.table(paste("Dmel_",j,"_del_genotype.txt",sep = ""), header=TRUE, sep="\t")
freq_del <- read.table(paste("Dmel_",j,"_del_freq_gene.txt",sep = ""), header=TRUE, sep="\t")

genotype_neutr <- read.table(paste("Dmel_",j,"_neutr_genotype.txt",sep = ""), header=TRUE, sep="\t")
freq_neutr <- read.table(paste("Dmel_",j,"_neutr_freq.txt",sep = ""), header=TRUE, sep="\t")

n_sites_del <- nrow(freq_del)
n_sites_neutr <- nrow(freq_neutr)

v_Delta_AB <- numeric()
v_Delta_AB_sqrd <- numeric()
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
v_nucl_mut <- numeric()
v_num_ind <- numeric()
v_gene_A <- character()
v_gene_B <- character()

headers <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd, p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = v_num_ind, gene_A = v_gene_A, gene_B = v_gene_B)

write.table(headers, paste("Dmel_",j,"_del_neutr_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t")

for (n in c(1:n_sites_del))
{
    if (freq_del$Freq[n] == 0 | freq_del$Freq[n] == 1)
    {
        next
    }
    
    sub_class_neutr <- freq_neutr[which( (freq_neutr$POS>=freq_del$POS[n] - dist_max) & (freq_neutr$POS<= (freq_del$POS[n] + dist_max)) ), ]
    
    n_sites_sub_class_neutr <- nrow(sub_class_neutr)
    
    if(n_sites_sub_class_neutr == 0)
    {
        next
    }
    
    NA_A <- data_NA[which(data_NA$POS == freq_del$POS[n]),]$ind
    
    ind_A <- names_ind$name[!(names_ind$name %in% NA_A)]
    
    for (l in c(1:n_sites_sub_class_neutr))
    {
        if (sub_class_neutr$Freq[l] == 0 | sub_class_neutr$Freq[l] == 1)
        {
            next
        }
        
        distance <- abs(sub_class_neutr$POS[l] - freq_del$POS[n])
        
        if (distance == 0 | distance > dist_max)
        {
            next
        }
        
        NA_B <- data_NA[which(data_NA$POS == sub_class_neutr$POS[l]),]$ind
        
        ind_B <- names_ind$name[!(names_ind$name %in% NA_B)]
        
        comm_ind <- intersect(ind_A, ind_B)
        
        if (length(comm_ind) <= min_ind)
        {
            next
        }
        
        sub_A <- genotype_del[which((genotype_del$POS == freq_del$POS[n]) & (genotype_del$ind %in% comm_ind)), ]
        
        p_A <- nrow(sub_A) / length(comm_ind)
        
        sub_B <- genotype_neutr[which((genotype_neutr$POS == sub_class_neutr$POS[l]) & (genotype_neutr$ind %in% comm_ind)), ]
        
        p_B <- nrow(sub_B) / length(comm_ind)
        
        if ((p_A == 0) | (p_A == 1) | (p_B == 0) | (p_B == 1))
        {
            next
        }
        
        v_Delta_AB_ind <- numeric()
        
        for (m in comm_ind)
        {
            if (!(m %in% sub_A$ind))
            {
                X_A <- 0
            }else
            {
                X_A <- 1
            }
            
            if (!(m %in% sub_B$ind))
            {
                X_B <- 0
            }else
            {
                X_B <- 1
            }
            
            v_Delta_AB_ind <- c(v_Delta_AB_ind, (X_A - p_A)*(X_B - p_B))
        }
        
        v_pq_AB <- p_A*(1-p_A)*p_B*(1-p_B)
        v_p_A <- p_A
        v_p_B <- p_B
        v_Delta_AB <- mean(v_Delta_AB_ind)
        v_Delta_AB_sqrd <- (v_Delta_AB)^2
        v_p_A_p_B_Delta_AB <- (1-2*p_A)*(1-2*p_B)*(v_Delta_AB)
        v_p_A_Delta_AB <- p_A*(v_Delta_AB)
        v_p_B_Delta_AB <- p_B*(v_Delta_AB)
        v_p_A_plus_p_B_Delta_AB <- (p_A+p_B)*(v_Delta_AB)
        v_dist <- distance
        v_dist_class <- (floor(distance/size)*size+floor(distance/size)*size+size)/2
        v_pos_A <- sub_A$POS[1]
        v_pos_B <- sub_B$POS[1]
        v_gene_A <- freq_del$name[n]
        v_gene_B <- sub_class_neutr$name[l]
        
        line <- data.frame(Delta_AB = v_Delta_AB, Delta_AB_sqrd = v_Delta_AB_sqrd, p_A_p_B_Delta_AB = v_p_A_p_B_Delta_AB, p_A_Delta_AB = v_p_A_Delta_AB, p_B_Delta_AB = v_p_B_Delta_AB,
        p_A_plus_p_B_Delta_AB = v_p_A_plus_p_B_Delta_AB, pq_AB = v_pq_AB, p_A = v_p_A, p_B = v_p_B,
        Distance = v_dist, Class_dist = v_dist_class, pos_A = v_pos_A, pos_B = v_pos_B, num_ind = length(comm_ind), gene_A = v_gene_A, gene_B = v_gene_B)
        
        write.table(line, paste("Dmel_",j,"_del_neutr_Delta_AB.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
    }
}
}

