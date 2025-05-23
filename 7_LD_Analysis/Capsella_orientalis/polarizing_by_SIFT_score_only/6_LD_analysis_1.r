rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_orientalis/polarizing_by_SIFT_score_only/")
mut <- c("del","m_del","neutr")
exclud_ind_Co <- c(4,9,11,14,23,29,30,31)

j<-1

for (k in mut)
{
    data_mut <- read.table(paste("Co",j,"_",k,".txt",sep = ""), header=TRUE, sep="\t")
    
    data_mut$ind_chr <- as.numeric(gsub(".*?([0-9]+).*", "\\1",data_mut$ind_chr))
    
    data_mut <- data_mut[which(!(data_mut$ind_chr %in% exclud_ind_Co)),]
    
    v_POS <- numeric()
    v_CHROM <- character()
    v_ind <- character()
    v_nucl <- character()
    v_genotype <- character()
    v_Freq <- numeric()
    v_n_ind <- numeric()
    
    headers <- data.frame(POS = v_POS, CHROM = v_CHROM, ind = v_ind, genotype = v_genotype)
    write.table(headers, paste("Co",j,"_",k,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t")
    
    headers <- data.frame(POS = v_POS, CHROM = v_CHROM, nucl = v_nucl, Freq = v_Freq, n_ind = v_n_ind)
    write.table(headers, paste("Co",j,"_",k,"_freq_2.txt",sep = ""), quote = FALSE, sep = "\t")
    
    i <- 1
    
    while (i <= nrow(data_mut))
    {
        site <- data_mut$POS[i]
        sub_site <- data_mut[which(data_mut$POS == site),]
        
        n_chr_tot <- 0
        
        for (l in unique(sub_site$ind_chr))
        {
            if (!any(is.na(sub_site[which(sub_site$ind_chr == l),]$nucl)))
            {
                n_chr_tot <- n_chr_tot + 2
            }
        }
        
        if (as.character(k) == "neutr")
        {
			nucl_indent <- numeric()
					
			f <- 1
					
			for (p in c(1:nrow(sub_site)))
			{
				if (!is.na(sub_site$nucl[p]))
				{
					f <- p
					break
				}
			}
					
			for (p in c(1:nrow(sub_site)))
			{	
				nucl_indent <- c(nucl_indent, ifelse(sub_site$nucl[f] == sub_site$nucl[p],1,0))
			}
					
			random <- runif(1, 0, 1)
					
			if (random > 0.5)
			{
				sub_site_der <- sub_site[which(nucl_indent %in% 0 | is.na(sub_site$nucl)),]
			} else {
				sub_site_der <- sub_site[which(nucl_indent %in% 1 | is.na(sub_site$nucl)),]
			}

        } else {
            sub_site_der <- sub_site[which(sub_site$SIFT_SCORE < 1 | is.na(sub_site$nucl)),]
        }
        
        ind <- numeric()
        n_chr <- 0
        
        for (m in unique(sub_site_der$ind_chr))
        {
            if (nrow(sub_site_der[which(sub_site_der$ind_chr == m),]) == 2 & !any(is.na(sub_site_der[which(sub_site_der$ind_chr == m),]$nucl)))
            {
                v_POS <- numeric()
                v_CHROM <- character()
                v_ind <- character()
                v_genotype <- character()
                
                v_POS <- c(v_POS, site)
                v_CHROM <- c(v_CHROM, j)
                v_ind <- c(v_ind, m)
                v_genotype <- c(v_genotype, "Hom")
                
                line <- data.frame(POS_ = v_POS, CHROM = v_CHROM, ind = v_ind, genotype = v_genotype)
                write.table(line, paste("Co",j,"_",k,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
                
                n_chr <- n_chr + 2
            }
            
            if (nrow(sub_site_der[which(sub_site_der$ind_chr == m),]) == 1 & !any(is.na(sub_site_der[which(sub_site_der$ind_chr == m),]$nucl)))
            {
                v_POS <- numeric()
                v_CHROM <- character()
                v_ind <- character()
                v_genotype <- character()
                
                v_POS <- c(v_POS, site)
                v_CHROM <- c(v_CHROM, j)
                v_ind <- c(v_ind, m)
                v_genotype <- c(v_genotype, "Het")
                
                line <- data.frame(POS_ = v_POS, CHROM = v_CHROM, ind = v_ind, genotype = v_genotype)
                write.table(line, paste("Co",j,"_",k,"_genotype.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
                
                n_chr <- n_chr + 1
            }
        }
        
        if (n_chr > 0)
        {
             v_POS <- numeric()
             v_CHROM <- numeric()
             v_nucl <- character()
             v_Freq <- numeric()
             v_n_ind <- numeric()
             
             sub_site_der_no_na <- sub_site_der[which(!(is.na(sub_site_der$nucl))),]
             
             v_POS <- c(v_POS, site)
             v_CHROM <- c(v_CHROM, j)
             v_nucl <- c(v_nucl, sub_site_der_no_na[1,]$nucl)
             v_Freq <- c(v_Freq, n_chr/n_chr_tot)
             v_n_ind <- c(v_n_ind, n_chr_tot/2)
        
            line <- data.frame(POS_ = v_POS, CHROM = v_CHROM, nucl = v_nucl, Freq = v_Freq, n_ind = v_n_ind)
            write.table(line, paste("Co",j,"_",k,"_freq_2.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
        }
        
        i <- i + nrow(sub_site)
    }
}
