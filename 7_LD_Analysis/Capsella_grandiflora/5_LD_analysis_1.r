rm(list = ls())
setwd(".../7_LD_Analysis/Capsella_grandiflora/")
l <- 1

SNP_Sift <- read.table(paste("Cg_",l,"_Sift_2.txt",sep =""), header=TRUE, sep="\t")
Sift_SNP <- read.table(paste("Sift_Cg_",l,".txt",sep =""), header=TRUE, sep="\t")
SNP_Sift <- SNP_Sift[which(SNP_Sift$Neslia != "NA"),]
nrow_doc <- nrow(SNP_Sift)

v_POS <- numeric()
v_CHROM <- character()
v_ind_chr <- character()
v_nucl_Neslia <- character()
v_nucl <- character()
v_SIFT_SCORE <- numeric()

headers <- data.frame(POS = v_POS, CHROM = v_CHROM, ind_chr = v_ind_chr, nucl_Neslia = v_nucl_Neslia, nucl = v_nucl, SIFT_SCORE = v_SIFT_SCORE)

write.table(headers, paste("Cg",l,"_NA.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Cg",l,"_neutr.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Cg",l,"_m_del.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Cg",l,"_del.txt",sep=""), quote = FALSE, sep = "\t")

sub_SNP <- SNP_Sift[grepl("ind", colnames(SNP_Sift))]
ncol <- ncol(sub_SNP)

for (i in c(1:nrow_doc))
{
  POS <- SNP_Sift$POS[i]
  sub_site <- SNP_Sift[which(SNP_Sift$POS == POS),]
  sub_SNP_line <- sub_SNP[i,]
  sub_SNP_line_no_na <- sub_SNP_line[,which(sub_SNP_line[1,]!= ".")]
  ident <- ifelse(sub_site$Neslia==sub_SNP_line_no_na,1,0)
  ident_2 <- ifelse(sub_SNP_line_no_na[1,1]==sub_SNP_line_no_na,1,0)
  
  if (sum(ident_2) == length(sub_SNP_line_no_na) | sum(ident) == 0)
  {
    next
  }
  
  all_lines <- data.frame(POS = v_POS, CHROM = v_CHROM, ind_chr = v_ind_chr, nucl_Neslia = v_nucl_Neslia, nucl = v_nucl, SIFT_SCORE = v_SIFT_SCORE)
  sub_SIFT <- Sift_SNP [which((Sift_SNP$POS == POS) & (Sift_SNP$New_allele != "NA")),]
  nrow_sub <- nrow(sub_SIFT)
  
  Nes <- as.character(SNP_Sift$Neslia[i])
  
  for (j in c(1:ncol))
  {
    nucl_ind <- as.character(sub_SNP_line[,j])
    
    for (k in c(1:nrow_sub))
    {
      if(nucl_ind == ".")
      {
        line <- data.frame(POS = POS, CHROM = l, ind_chr = colnames(sub_SNP)[j],
                           nucl_Neslia = Nes, nucl = NA, SIFT_SCORE = NA)
        
        all_lines <- rbind(all_lines, line)
        
        break
      }
      if (nucl_ind == as.character(sub_SIFT$New_allele[k]))
      {
        line <- data.frame(POS = POS, CHROM = l, ind_chr = colnames(sub_SNP)[j],
                           nucl_Neslia = Nes, nucl = nucl_ind,
                           SIFT_SCORE = sub_SIFT$SIFT_score[k])
        
        all_lines <- rbind(all_lines, line)
        
        break
      }
      if (k == nrow_sub)
      {
        line <- data.frame(POS = POS, CHROM = l, ind_chr = colnames(sub_SNP)[j],
                           nucl_Neslia = Nes, nucl = nucl_ind, SIFT_SCORE = NA)
        
        all_lines <- rbind(all_lines, line)
      }
    }
  }
  
  all_lines_NA <- all_lines[which(is.na(all_lines$nucl) == TRUE),]
  write.table(all_lines_NA, paste("Cg",l,"_NA.txt",sep=""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
  
  all_lines_na_omit <- na.omit(all_lines)
  
  if (!all(is.na(all_lines$nucl)) & !all(is.na(all_lines$SIFT_SCORE)))
  {
      ident <- ifelse(all_lines_na_omit$nucl[1]==all_lines_na_omit$nucl,1,0)
      
      if (0 %in% ident)
      {
          if (1 %in% all_lines_na_omit$SIFT_SCORE & var(all_lines_na_omit$SIFT_SCORE) == 0)
          {
              write.table(all_lines, paste("Cg",l,"_neutr.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
          }
          
          if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1]<1 & all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1] == 1)
          {
              if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1]<=0.05)
              {
                  write.table(all_lines, paste("Cg",l,"_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              } else {
                  write.table(all_lines, paste("Cg",l,"_m_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              }
          }
          
          if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1]<1 & all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1] == 1)
          {
              if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1]<=0.05)
              {
                  write.table(all_lines, paste("Cg",l,"_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              } else {
                  write.table(all_lines, paste("Cg",l,"_m_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              }
          }
      }
  }
}



