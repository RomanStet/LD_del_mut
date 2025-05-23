rm(list = ls())
library("dplyr")
library(data.table)
setwd(".../7_LD_Analysis/Capsella_orientalis/polarizing_by_SIFT_score_only/")
i<-"Co"
mut<-"m_del"
scaffold <- seq(1,8,1)
min_points <- 100
nbSampl <- 1000

data <- data.frame()

for (j in scaffold)
{
    data_chrom <- read.table(paste(i,j,"_",mut,"_D_AB.txt",sep = ""), header=TRUE, sep="\t")
    
    data <- rbind(data, data_chrom)
}

data_tot <- data.frame(D_AB_scaled_mean = numeric(), D_AB_scaled_mean_inf_CI = numeric(), D_AB_scaled_mean_sup_CI = numeric(),
					D_AB_mean_scaled = numeric(), D_AB_mean_scaled_inf_CI = numeric(), D_AB_mean_scaled_sup_CI = numeric(),
                    var_D_AB_scaled_mean = numeric(), var_D_AB_scaled_mean_inf_CI = numeric(), var_D_AB_scaled_mean_sup_CI =numeric(),
					D_AB_sqrd_scaled_mean = numeric(), D_AB_sqrd_scaled_mean_inf_CI = numeric(), D_AB_sqrd_scaled_mean_sup_CI = numeric(),
					D_AB_sqrd_mean_scaled = numeric(), D_AB_sqrd_mean_scaled_inf_CI = numeric(), D_AB_sqrd_mean_scaled_sup_CI = numeric(),
					p_A_p_B_D_AB_scaled_mean = numeric(), p_A_p_B_D_AB_scaled_mean_inf_CI = numeric(), p_A_p_B_D_AB_scaled_mean_sup_CI = numeric(),
					p_A_p_B_D_AB_mean_scaled = numeric(), p_A_p_B_D_AB_mean_scaled_inf_CI = numeric(), p_A_p_B_D_AB_mean_scaled_sup_CI = numeric(),
					p_A_D_AB_scaled_mean = numeric(), p_A_D_AB_scaled_mean_inf_CI = numeric(), p_A_D_AB_scaled_mean_sup_CI = numeric(),
					cov_p_A_Delta_AB_scaled_mean = numeric(), cov_p_A_Delta_AB_scaled_mean_inf_CI = numeric(), cov_p_A_Delta_AB_scaled_mean_sup_CI = numeric(),
                    p_A_D_AB_mean_scaled = numeric(), p_A_D_AB_mean_scaled_inf_CI = numeric(), p_A_D_AB_mean_scaled_sup_CI = numeric(),
					p_B_D_AB_scaled_mean = numeric(), p_B_D_AB_scaled_mean_inf_CI = numeric(), p_B_D_AB_scaled_mean_sup_CI = numeric(),
					cov_p_B_D_AB_scaled_mean = numeric(), cov_p_B_D_AB_scaled_mean_inf_CI = numeric(), cov_p_B_D_AB_scaled_mean_sup_CI = numeric(),
                    p_B_D_AB_mean_scaled = numeric(), p_B_D_AB_mean_scaled_inf_CI = numeric(), p_B_D_AB_mean_scaled_sup_CI = numeric(),
					p_A_plus_p_B_D_AB_scaled_mean = numeric(), p_A_plus_p_B_D_AB_scaled_mean_inf_CI = numeric(), p_A_plus_p_B_D_AB_scaled_mean_sup_CI = numeric(),
					p_A_plus_p_B_D_AB_mean_scaled = numeric(), p_A_plus_p_B_D_AB_mean_scaled_inf_CI = numeric(), p_A_plus_p_B_D_AB_mean_scaled_sup_CI = numeric(),
					Class_dist = numeric(), n_sample = numeric())
        
write.table(data_tot, paste(i,mut,"D_AB_mean.txt",sep = "_"), quote = FALSE, append = FALSE, sep = "\t")

dist_class <- data %>% distinct(sort(data$Class_dist))

dist_class <- head(dist_class[,1],-1)

for (l in dist_class)
{
    data_sub <- data[which(data$Class_dist == l),]

    n <- nrow(data_sub)
    
    v_D_AB_boot <- numeric()
	v_D_AB_2_boot <- numeric()
    v_var_D_AB_boot <- numeric()
	v_D_AB_sqrd_boot <- numeric()
	v_D_AB_sqrd_2_boot <- numeric()
	v_p_A_p_B_D_AB_boot <- numeric()
	v_p_A_p_B_D_AB_2_boot <- numeric()
	v_p_A_D_AB_boot <- numeric()
	v_p_A_D_AB_2_boot <- numeric()
    v_cov_p_A_D_AB_boot <- numeric()
	v_p_B_D_AB_boot <- numeric()
	v_p_B_D_AB_2_boot <- numeric()
    v_cov_p_B_D_AB_boot <- numeric()
	v_p_A_plus_p_B_D_AB_boot <- numeric()
	v_p_A_plus_p_B_D_AB_2_boot <- numeric()
    
    for (m in c(1:nbSampl))
    {
        data_sub_samp <- numeric()
        
        data_sub_samp <- data_sub[sample(seq_len(n),n, TRUE),]
        
        v_D_AB_boot <- c(v_D_AB_boot, mean(data_sub_samp$D_AB)/mean(data_sub_samp$pq_AB))
						
		v_var_D_AB_boot <- c(v_var_D_AB_boot, (mean(data_sub_samp$D_AB_sqrd) - (mean(data_sub_samp$D_AB)*mean(data_sub_samp$D_AB)))/mean(data_sub_samp$pq_AB))

		v_D_AB_2_boot <- c(v_D_AB_2_boot, mean(data_sub_samp$D_AB/data_sub_samp$pq_AB))
		
						
		v_D_AB_sqrd_boot <- c(v_D_AB_sqrd_boot, mean(data_sub_samp$D_AB_sqrd)/mean(data_sub_samp$pq_AB))
						
		v_D_AB_sqrd_2_boot <- c(v_D_AB_sqrd_2_boot, mean(data_sub_samp$D_AB_sqrd/data_sub_samp$pq_AB))
												
						
		v_p_A_p_B_D_AB_boot <- c(v_p_A_p_B_D_AB_boot, mean(data_sub_samp$p_A_p_B_D_AB)/mean(data_sub_samp$pq_AB))
						
		v_p_A_p_B_D_AB_2_boot <- c(v_p_A_p_B_D_AB_2_boot, mean(data_sub_samp$p_A_p_B_D_AB/data_sub_samp$pq_AB))
						
						
		v_p_A_D_AB_boot <- c(v_p_A_D_AB_boot, mean(data_sub_samp$p_A_D_AB)/mean(data_sub_samp$pq_AB))

		v_cov_p_A_D_AB_boot <- c(v_cov_p_A_D_AB_boot, (mean(data_sub_samp$p_A_D_AB) - (mean(data_sub_samp$p_A)*mean(data_sub_samp$D_AB)))/mean(data_sub_samp$pq_AB))
		
		v_p_A_D_AB_2_boot <- c(v_p_A_D_AB_2_boot, mean(data_sub_samp$p_A_D_AB/data_sub_samp$pq_AB))
						
						
		v_p_B_D_AB_boot <- c(v_p_B_D_AB_boot, mean(data_sub_samp$p_B_D_AB)/mean(data_sub_samp$pq_AB))

	    v_cov_p_B_D_AB_boot <- c(v_cov_p_B_D_AB_boot, (mean(data_sub_samp$p_B_D_AB) - (mean(data_sub_samp$p_B)*mean(data_sub_samp$D_AB)))/mean(data_sub_samp$pq_AB))
			
		v_p_B_D_AB_2_boot <- c(v_p_B_D_AB_2_boot, mean(data_sub_samp$p_B_D_AB/data_sub_samp$pq_AB))
						
						
		v_p_A_plus_p_B_D_AB_boot <- c(v_p_A_plus_p_B_D_AB_boot, mean(data_sub_samp$p_A_plus_p_B_D_AB)/mean(data_sub_samp$pq_AB))
						
		v_p_A_plus_p_B_D_AB_2_boot <- c(v_p_A_plus_p_B_D_AB_2_boot, mean(data_sub_samp$p_A_plus_p_B_D_AB/data_sub_samp$pq_AB))
    }
    
    v_D_AB <- mean(v_D_AB_boot)
					
    v_D_AB_inf_CI <- quantile(v_D_AB_boot, probs = 0.025)[[1]]
					
    v_D_AB_sup_CI <- quantile(v_D_AB_boot, probs = 0.975)[[1]]
					
    v_D_AB_2 <- mean(v_D_AB_2_boot)
					
	v_D_AB_2_inf_CI <- quantile(v_D_AB_2_boot, probs = 0.025)[[1]]
					
	v_D_AB_2_sup_CI <- quantile(v_D_AB_2_boot, probs = 0.975)[[1]]

    v_var_D_AB <- mean(v_var_D_AB_boot)
      
    v_var_D_AB_inf_CI <- quantile(v_var_D_AB_boot, probs = 0.025)[[1]]
      
    v_var_D_AB_sup_CI <- quantile(v_var_D_AB_boot, probs = 0.975)[[1]]
					
	v_D_AB_sqrd <- mean(v_D_AB_sqrd_boot)
					
	v_D_AB_sqrd_inf_CI <- quantile(v_D_AB_sqrd_boot, probs = 0.025)[[1]]
					
	v_D_AB_sqrd_sup_CI <- quantile(v_D_AB_sqrd_boot, probs = 0.975)[[1]]
					
	v_D_AB_sqrd_2 <- mean(v_D_AB_sqrd_2_boot)
					
	v_D_AB_sqrd_2_inf_CI <- quantile(v_D_AB_sqrd_2_boot, probs = 0.025)[[1]]
					
	v_D_AB_sqrd_2_sup_CI <- quantile(v_D_AB_sqrd_2_boot, probs = 0.975)[[1]]
										
	v_p_A_p_B_D_AB <- mean(v_p_A_p_B_D_AB_boot)
					
	v_p_A_p_B_D_AB_inf_CI <- quantile(v_p_A_p_B_D_AB_boot, probs = 0.025)[[1]]
					
	v_p_A_p_B_D_AB_sup_CI <- quantile(v_p_A_p_B_D_AB_boot, probs = 0.975)[[1]]
					
	v_p_A_p_B_D_AB_2 <- mean(v_p_A_p_B_D_AB_2_boot)
					
	v_p_A_p_B_D_AB_2_inf_CI <- quantile(v_p_A_p_B_D_AB_2_boot, probs = 0.025)[[1]]
					
	v_p_A_p_B_D_AB_2_sup_CI <- quantile(v_p_A_p_B_D_AB_2_boot, probs = 0.975)[[1]]
					
	v_p_A_D_AB <- mean(v_p_A_D_AB_boot)
					
	v_p_A_D_AB_inf_CI <- quantile(v_p_A_D_AB_boot, probs = 0.025)[[1]]
					
	v_p_A_D_AB_sup_CI <- quantile(v_p_A_D_AB_boot, probs = 0.975)[[1]]

    v_cov_p_A_D_AB <- mean(v_cov_p_A_D_AB_boot)
      
    v_cov_p_A_D_AB_inf_CI <- quantile(v_cov_p_A_D_AB_boot, probs = 0.025)[[1]]
      
    v_cov_p_A_D_AB_sup_CI <- quantile(v_cov_p_A_D_AB_boot, probs = 0.975)[[1]]
					
	v_p_A_D_AB_2 <- mean(v_p_A_D_AB_2_boot)
					
	v_p_A_D_AB_2_inf_CI <- quantile(v_p_A_D_AB_2_boot, probs = 0.025)[[1]]
					
	v_p_A_D_AB_2_sup_CI <- quantile(v_p_A_D_AB_2_boot, probs = 0.975)[[1]]
					
	v_p_B_D_AB <- mean(v_p_B_D_AB_boot)
					
	v_p_B_D_AB_inf_CI <- quantile(v_p_B_D_AB_boot, probs = 0.025)[[1]]
					
	v_p_B_D_AB_sup_CI <- quantile(v_p_B_D_AB_boot, probs = 0.975)[[1]]

    v_cov_p_B_D_AB <- mean(v_cov_p_B_D_AB_boot)
      
    v_cov_p_B_D_AB_inf_CI <- quantile(v_cov_p_B_D_AB_boot, probs = 0.025)[[1]]
      
    v_cov_p_B_D_AB_sup_CI <- quantile(v_cov_p_B_D_AB_boot, probs = 0.975)[[1]]
					
	v_p_B_D_AB_2 <- mean(v_p_B_D_AB_2_boot)
					
	v_p_B_D_AB_2_inf_CI <- quantile(v_p_B_D_AB_2_boot, probs = 0.025)[[1]]
					
	v_p_B_D_AB_2_sup_CI <- quantile(v_p_B_D_AB_2_boot, probs = 0.975)[[1]]
					
	v_p_A_plus_p_B_D_AB <- mean(v_p_A_plus_p_B_D_AB_boot)
					
	v_p_A_plus_p_B_D_AB_inf_CI <- quantile(v_p_A_plus_p_B_D_AB_boot, probs = 0.025)[[1]]
					
	v_p_A_plus_p_B_D_AB_sup_CI <- quantile(v_p_A_plus_p_B_D_AB_boot, probs = 0.975)[[1]]
					
	v_p_A_plus_p_B_D_AB_2 <- mean(v_p_A_plus_p_B_D_AB_2_boot)
					
	v_p_A_plus_p_B_D_AB_2_inf_CI <- quantile(v_p_A_plus_p_B_D_AB_2_boot, probs = 0.025)[[1]]
					
	v_p_A_plus_p_B_D_AB_2_sup_CI <- quantile(v_p_A_plus_p_B_D_AB_2_boot, probs = 0.975)[[1]]

    write.table(data.frame(D_AB_scaled_mean = v_D_AB, D_AB_scaled_mean_inf_CI = v_D_AB_inf_CI, D_AB_scaled_mean_sup_CI = v_D_AB_sup_CI,
					D_AB_mean_scaled = v_D_AB_2, D_AB_mean_scaled_inf_CI = v_D_AB_2_inf_CI, D_AB_mean_scaled_sup_CI = v_D_AB_2_sup_CI,
                    var_D_AB_scaled_mean = v_var_D_AB, var_D_AB_scaled_mean_inf_CI = v_var_D_AB_inf_CI, var_D_AB_scaled_mean_sup_CI =v_var_D_AB_sup_CI,
					D_AB_sqrd_scaled_mean = v_D_AB_sqrd, D_AB_sqrd_scaled_mean_inf_CI = v_D_AB_sqrd_inf_CI, D_AB_sqrd_scaled_mean_sup_CI = v_D_AB_sqrd_sup_CI,
					D_AB_sqrd_mean_scaled = v_D_AB_sqrd_2, D_AB_sqrd_mean_scaled_inf_CI = v_D_AB_sqrd_2_inf_CI, D_AB_sqrd_mean_scaled_sup_CI = v_D_AB_sqrd_2_sup_CI,
					p_A_p_B_D_AB_scaled_mean = v_p_A_p_B_D_AB, p_A_p_B_D_AB_scaled_mean_inf_CI = v_p_A_p_B_D_AB_inf_CI, p_A_p_B_D_AB_scaled_mean_sup_CI = v_p_A_p_B_D_AB_sup_CI,
					p_A_p_B_D_AB_mean_scaled = v_p_A_p_B_D_AB_2, p_A_p_B_D_AB_mean_scaled_inf_CI = v_p_A_p_B_D_AB_2_inf_CI, p_A_p_B_D_AB_mean_scaled_sup_CI = v_p_A_p_B_D_AB_2_sup_CI,
					p_A_D_AB_scaled_mean = v_p_A_D_AB, p_A_D_AB_scaled_mean_inf_CI = v_p_A_D_AB_inf_CI, p_A_D_AB_scaled_mean_sup_CI = v_p_A_D_AB_sup_CI,
					cov_p_A_Delta_AB_scaled_mean = v_cov_p_A_D_AB, cov_p_A_Delta_AB_scaled_mean_inf_CI = v_cov_p_A_D_AB_inf_CI, cov_p_A_Delta_AB_scaled_mean_sup_CI = v_cov_p_A_D_AB_sup_CI,
                    p_A_D_AB_mean_scaled = v_p_A_D_AB_2, p_A_D_AB_mean_scaled_inf_CI = v_p_A_D_AB_2_inf_CI, p_A_D_AB_mean_scaled_sup_CI = v_p_A_D_AB_2_sup_CI,
					p_B_D_AB_scaled_mean = v_p_B_D_AB, p_B_D_AB_scaled_mean_inf_CI = v_p_B_D_AB_inf_CI, p_B_D_AB_scaled_mean_sup_CI = v_p_B_D_AB_sup_CI,
					cov_p_B_D_AB_scaled_mean = v_cov_p_B_D_AB, cov_p_B_D_AB_scaled_mean_inf_CI = v_cov_p_B_D_AB_inf_CI, cov_p_B_D_AB_scaled_mean_sup_CI = v_cov_p_B_D_AB_sup_CI,
                    p_B_D_AB_mean_scaled = v_p_B_D_AB_2, p_B_D_AB_mean_scaled_inf_CI = v_p_B_D_AB_2_inf_CI, p_B_D_AB_mean_scaled_sup_CI = v_p_B_D_AB_2_sup_CI,
					p_A_plus_p_B_D_AB_scaled_mean = v_p_A_plus_p_B_D_AB, p_A_plus_p_B_D_AB_scaled_mean_inf_CI = v_p_A_plus_p_B_D_AB_inf_CI, p_A_plus_p_B_D_AB_scaled_mean_sup_CI = v_p_A_plus_p_B_D_AB_sup_CI,
					p_A_plus_p_B_D_AB_mean_scaled = v_p_A_plus_p_B_D_AB_2, p_A_plus_p_B_D_AB_mean_scaled_inf_CI = v_p_A_plus_p_B_D_AB_2_inf_CI, p_A_plus_p_B_D_AB_mean_scaled_sup_CI = v_p_A_plus_p_B_D_AB_2_sup_CI,
					Class_dist = l, n_sample = n), paste(i,mut,"D_AB_mean.txt",sep = "_"), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
}

