
#!/usr/bin/env Rscript

setwd(".../8_SV_Analysis/5_SV_Analysis/")

ID <- read.table(".../Accession_SRA_Number/ID_ind", header=TRUE, sep="\t")

for (i in c(1:8))
{
	setwd(paste(".../8_SV_Analysis/5_SV_Analysis/match_SV_Cg",i,sep=""))
	list_files_delly <- list.files(pattern = '*smoove.txt*')
	for (j in list_files_delly)
	{
		data <- read.table(j, header=TRUE, sep="\t")
		data_new <- data[which(data$overlap>0.05 & data$overlap<1),]
		ID <- ID[which(ID$Species == "Cg"),]
		data_ind_no_block <- ID[which(!(ID$ID %in% unique(data$ID)) ),]$ID
		if (nrow(data_new!=0))
		{
			data_new_ind_block <- unique(data_new$ID)
			data_new_ind_no_block <- sample(data_ind_no_block,5)
			block <- unique(data$block)
			write.table(data_new, paste("Cg",i,"_SV_PASS_block_",block,"_smoove_filter.txt",sep = ""), quote = FALSE, sep = "\t")
			write.table(data_new_ind_block, paste("Cg",i,"_SV_PASS_block_",block,"_smoove_list_IND.txt",sep = ""), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
			write.table(data_new_ind_no_block, paste("Cg",i,"_SV_PASS_no_block_",block,"_smoove_list_IND.txt",sep = ""), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
		}
	}
}
