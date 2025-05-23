rm(list = ls())
setwd(".../7_LD_Analysis/Drosophila_melanogaster/with_outgroup/")
folder=".../7_LD_Analysis/Drosophila_melanogaster/with_outgroup/"
folderAlign=".../7_LD_Analysis/Drosophila_melanogaster/with_outgroup/"
l <- "2L"

SNP_Sift <- read.table(paste(folder,"Dmel_",l,"_Sift.txt",sep =""), header=TRUE, sep="\t")
Sift_SNP <- read.table(paste(folder,"Sift_Dmel_",l,".txt",sep =""), header=TRUE, sep="\t")
align <- read.table(paste(folderAlign,"Dmel_",l,"_Dyak_NPSeq_masked_dan_sorted_complement.tab",sep =""), header=TRUE, sep="\t")
nrow_doc <- nrow(SNP_Sift)

v_POS <- numeric()
v_CHROM <- character()
v_ind <- character()
v_nucl <- character()
v_Dyak <- character()
n_Dyak <- character()
v_SIFT_SCORE <- numeric()

headers <- data.frame(POS = v_POS, CHROM = v_CHROM, ind = v_ind, nucl = v_nucl, SIFT_SCORE = v_SIFT_SCORE, Dyak = v_Dyak)

write.table(headers, paste("Dmel_",l,"_neutr.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Dmel_",l,"_m_del.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Dmel_",l,"_del.txt",sep=""), quote = FALSE, sep = "\t")
write.table(headers, paste("Dmel_",l,"_NA.txt",sep=""), quote = FALSE, sep = "\t")

sub_SNP <- SNP_Sift[grepl("ZI", colnames(SNP_Sift))]
ncol <- ncol(sub_SNP)

for (i in c(1:nrow_doc))
{
  POS <- SNP_Sift$POS[i]
  sub_site <- SNP_Sift[which(SNP_Sift$POS == POS),]
  sub_align <- align[which(align$Pos == POS),]
  if (nrow(sub_align) > 0)
  {
    n_Dyak <- sub_align$TARG
  } else
  {
    n_Dyak <- NA
  }
  sub_SNP_line <- sub_SNP[i,]
  sub_SNP_line_no_na <- sub_SNP_line[,which(sub_SNP_line[1,]!= "N")]
  
  if ((length(sub_SNP_line_no_na) == 0) | (length(sub_SNP_line_no_na) == 1))
  {
      next
  }
  
  ident <- ifelse(sub_SNP_line_no_na[1,1]==sub_SNP_line_no_na,1,0)
  
  if (sum(ident) == length(sub_SNP_line_no_na))
  {
    next
  }
  
  all_lines <- data.frame(POS = v_POS, CHROM = v_CHROM, ind = v_ind, nucl = v_nucl, SIFT_SCORE = v_SIFT_SCORE)
  sub_SIFT <- Sift_SNP[which(Sift_SNP$POS == POS),]
  nrow_sub <- nrow(sub_SIFT)
  
  if (nrow_sub > 0)
  {
    for (j in c(1:ncol))
    {
      nucl_ind <- as.character(sub_SNP_line[,j])
    
      for (k in c(1:nrow_sub))
      {
        if(nucl_ind == "N")
        {
          line <- data.frame(POS = POS, CHROM = l, ind = colnames(sub_SNP)[j],
                           nucl = NA, SIFT_SCORE = NA)
        
          all_lines <- rbind(all_lines, line)
        
          break
        }
        if (nucl_ind == as.character(sub_SIFT$New_allele[k]))
        {
          line <- data.frame(POS = POS, CHROM = l, ind = colnames(sub_SNP)[j],
                           nucl = nucl_ind,
                           SIFT_SCORE = sub_SIFT$SIFT_score[k])
        
          all_lines <- rbind(all_lines, line)
        
          break
        }
        if (k == nrow_sub)
        {
          line <- data.frame(POS = POS, CHROM = l, ind = colnames(sub_SNP)[j],
                           nucl = nucl_ind, SIFT_SCORE = NA)
        
          all_lines <- rbind(all_lines, line)
        }
      }
    }
  
    all_lines_na_omit <- na.omit(all_lines)
  
    if (!all(is.na(all_lines$nucl)) & !all(is.na(all_lines$SIFT_SCORE)))
    {
        ident <- ifelse(all_lines_na_omit$nucl[1]==all_lines_na_omit$nucl,1,0)
      
        if (0 %in% ident)
        {
          all_lines$Dyak <- rep(n_Dyak, nrow(all_lines))
        
          if (1 %in% all_lines_na_omit$SIFT_SCORE & var(all_lines_na_omit$SIFT_SCORE) == 0)
          {
              write.table(all_lines, paste("Dmel_",l,"_neutr.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
          }
          
          if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1]<1 & all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1] == 1)
          {
              if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1]<=0.05)
              {
                  write.table(all_lines, paste("Dmel_",l,"_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              } else {
                  write.table(all_lines, paste("Dmel_",l,"_m_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              }
          }
          
          if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1]<1 & all_lines_na_omit$SIFT_SCORE[which(ident %in% 0)][1] == 1)
          {
              if (all_lines_na_omit$SIFT_SCORE[which(ident %in% 1)][1]<=0.05)
              {
                  write.table(all_lines, paste("Dmel_",l,"_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              } else {
                  write.table(all_lines, paste("Dmel_",l,"_m_del.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
              }
          }
          
          sub_na <- all_lines[which(is.na(all_lines$nucl) == TRUE),]
          write.table(sub_na, paste("Dmel_",l,"_NA.txt",sep = ""), quote = FALSE, sep = "\t", append = TRUE, col.names = FALSE, row.names = FALSE)
      }
    }
  }
}



