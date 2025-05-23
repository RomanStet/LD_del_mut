args <- commandArgs(trailingOnly = TRUE)

species <- as.character(args[1])
scaffold <- as.character(args[2])
start <- as.numeric(args[3])
end <- as.numeric(args[4])
block <- as.numeric(args[5])

size_dup_max <- 5000000

ind_folder <- ".../Accession_SRA_Number/"
block_folder <- ".../8_SV_Analysis/1_Block_detection/"

delly_calls <- ".../8_SV_Analysis/3_SV_calling_Delly/"
smoove_calls <- ".../8_SV_Analysis/3_SV_calling_Smoove/"

ind_file <- read.table(paste(ind_folder,"ID_ind",sep = ""), header=TRUE, sep="\t")

block_ind <- read.table(paste(block_folder,species,scaffold,"_block_stats_ind.txt",sep = ""), header=TRUE, sep="\t")

v_ind <- block_ind[which(block_ind$block==block),]$ind

block_ind_write_delly <- data.frame()
block_ind_write_smoove <- data.frame()

for (i in v_ind)
{
	ID <- ind_file[which(as.character(ind_file$Species)==species & ind_file$Number == i),]$ID[1]
	line <- block_ind[which(block_ind$block==block & block_ind$ind == i),]
	line$ID <- ID
	if (file.exists(paste(delly_calls,ID,".table",sep = "")))
	{
		dup_delly <- read.table(paste(delly_calls,ID,".table",sep = ""), header=FALSE, sep=" ")
		dup_delly <- dup_delly[,seq(1,9,1)]
		colnames(dup_delly) <- c("scaffold","SV","genotype","POS","CIPOS","END","CIEND","QUAL","FILTER")
	
		dup_delly_match <- dup_delly[which(as.character(dup_delly$scaffold)==paste("SCF_",scaffold,sep = "") &
		((((dup_delly$POS+dup_delly$CIPOS)<end) & ((dup_delly$POS+dup_delly$CIPOS)>start)) |
		(((dup_delly$END+dup_delly$CIEND)>start) & ((dup_delly$END+dup_delly$CIEND)<end)) |
		(((dup_delly$POS+dup_delly$CIPOS)<start) & ((dup_delly$END+dup_delly$CIEND)>end))) & ((dup_delly$END+dup_delly$CIEND-(dup_delly$POS+dup_delly$CIPOS))<size_dup_max))
		,] # records all the cases for which there is an overlap between a SV and a block and for SV not larger than size_dup_max
	
		if(nrow(dup_delly_match)!=0)
		{
			for (j in c(1:nrow(dup_delly_match)))
			{
				line$filter <- "PASS"
				POS_MIN <- dup_delly_match$POS[j]+dup_delly_match$CIPOS[j]
				END_MAX <- dup_delly_match$END[j]+dup_delly_match$CIEND[j]
			
				if ((start>POS_MIN) & (end<END_MAX)) # if the block is completely included in the SV
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (end-start)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_delly_match$POS[j]
					line$ENDSV <- dup_delly_match$END[j]
					line$MAXENDSV <- END_MAX
				}
				
				if ((start<POS_MIN) & (end>END_MAX)) # if the SV is completely included in the block
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (END_MAX-POS_MIN)/(end-start)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_delly_match$POS[j]
					line$ENDSV <- dup_delly_match$END[j]
					line$MAXENDSV <- END_MAX
				} 

				if ((start<POS_MIN) & (end>POS_MIN) & (end<END_MAX)) # if the SV and the block overlap on the right end of the block (or on the left end of the SV)
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (end-POS_MIN)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_delly_match$POS[j]
					line$ENDSV <- dup_delly_match$END[j]
					line$MAXENDSV <- END_MAX
				}

				if ((start<END_MAX) & (start>POS_MIN) & (end>END_MAX)) # if the SV and the block overlap on the left end of the block (or on the right end of the SV)
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (END_MAX-start)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_delly_match$POS[j]
					line$ENDSV <- dup_delly_match$END[j]
					line$MAXENDSV <- END_MAX
				}
			
				if (as.character(dup_delly_match$genotype[j])=="0/1")
				{
					line$genotype <- "Het"
				} else if (as.character(dup_delly_match$genotype[j])=="1/1") {
					line$genotype <- "Hom"
				} else {
					line$genotype <- "NA"
				}
				
				line$QUAL <- dup_delly_match$QUAL[j]
				
				block_ind_write_delly <- rbind(block_ind_write_delly,line)
			}
		} else {
			line$filter <- "NA"
			line$ratio <- "NA"
			line$overlap <- "NA"
			line$MINSTARTSV <- "NA"
			line$STARTSV <- "NA"
			line$ENDSV <- "NA"
			line$MAXENDSV <- "NA"
			line$genotype <- "NA"
			line$QUAL <- "NA"
			block_ind_write_delly <- rbind(block_ind_write_delly,line)
		}
	} else {
		line$filter <- "NA"
		line$ratio <- "NA"
		line$overlap <- "NA"
		line$MINSTARTSV <- "NA"
		line$STARTSV <- "NA"
		line$ENDSV <- "NA"
		line$MAXENDSV <- "NA"
		line$genotype <- "NA"
		line$QUAL <- "NA"
		block_ind_write_delly <- rbind(block_ind_write_delly,line)
	}
	
	if (file.exists(paste(smoove_calls,ID,"_results/",ID,".table",sep = "")))
	{
		dup_smoove <- read.table(paste(smoove_calls,ID,"_results/",ID,".table",sep = ""), header=FALSE, sep=" ")
		dup_smoove <- dup_smoove[,seq(1,9,1)]
		colnames(dup_smoove) <- c("scaffold","SV","genotype","POS","CIPOS","END","CIEND","QUAL","FILTER")
	
		dup_smoove_match <- dup_smoove[which(as.character(dup_smoove$scaffold)==paste("SCF_",scaffold,sep = "") &
		((((dup_smoove$POS+dup_smoove$CIPOS)<end) & ((dup_smoove$POS+dup_smoove$CIPOS)>start)) |
		(((dup_smoove$END+dup_smoove$CIEND)>start) & ((dup_smoove$END+dup_smoove$CIEND)<end)) |
		(((dup_smoove$POS+dup_smoove$CIPOS)<start) & ((dup_smoove$END+dup_smoove$CIEND)>end))) & ((dup_smoove$END+dup_smoove$CIEND-(dup_smoove$POS+dup_smoove$CIPOS))<size_dup_max))
		,] # records all the cases for which there is an overlap between a SV and a block and for SV not larger than size_dup_max
	
		line <- block_ind[which(block_ind$block==block & block_ind$ind == i),]
		line$ID <- ID
	
		if(nrow(dup_smoove_match)!=0)
		{
			for (j in c(1:nrow(dup_smoove_match)))
			{
				line$filter <- "PASS"

				POS_MIN <- dup_smoove_match$POS[j]+dup_smoove_match$CIPOS[j]
				END_MAX <- dup_smoove_match$END[j]+dup_smoove_match$CIEND[j]
			
				if ((start>POS_MIN) & (end<END_MAX)) # if the block is completely included in the SV
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (end-start)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_smoove_match$POS[j]
					line$ENDSV <- dup_smoove_match$END[j]
					line$MAXENDSV <- END_MAX
				}
				
				if ((start<POS_MIN) & (end>END_MAX)) # if the SV is completely included in the block
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (END_MAX-POS_MIN)/(end-start)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_smoove_match$POS[j]
					line$ENDSV <- dup_smoove_match$END[j]
					line$MAXENDSV <- END_MAX
				} 

				if ((start<POS_MIN) & (end>POS_MIN) & (end<END_MAX)) # if the SV and the block overlap on the right end of the block (or on the left end of the SV)
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (end-POS_MIN)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_smoove_match$POS[j]
					line$ENDSV <- dup_smoove_match$END[j]
					line$MAXENDSV <- END_MAX
				}

				if ((start<END_MAX) & (start>POS_MIN) & (end>END_MAX)) # if the SV and the block overlap on the left end of the block (or on the right end of the SV)
				{
					line$ratio <- (end-start)/(END_MAX-POS_MIN)
					line$overlap <- (END_MAX-start)/(END_MAX-POS_MIN)
					line$MINSTARTSV <- POS_MIN
					line$STARTSV <- dup_smoove_match$POS[j]
					line$ENDSV <- dup_smoove_match$END[j]
					line$MAXENDSV <- END_MAX
				}
			
				if (as.character(dup_smoove_match$genotype[j])=="0/1")
				{
					line$genotype <- "Het"
				} else if (as.character(dup_smoove_match$genotype[j])=="1/1") {
					line$genotype <- "Hom"
				} else {
					line$genotype <- "NA"
				}
				
				line$QUAL <- dup_smoove_match$QUAL[j]
				
				block_ind_write_smoove <- rbind(block_ind_write_smoove,line)
			}
		} else {
			line$filter <- "NA"
			line$ratio <- "NA"
			line$overlap <- "NA"
			line$MINSTARTSV <- "NA"
			line$STARTSV <- "NA"
			line$ENDSV <- "NA"
			line$MAXENDSV <- "NA"
			line$genotype <- "NA"
			line$QUAL <- "NA"
			block_ind_write_smoove <- rbind(block_ind_write_smoove,line)
		}
	} else {
		line$filter <- "NA"
		line$ratio <- "NA"
		line$overlap <- "NA"
		line$MINSTARTSV <- "NA"
		line$STARTSV <- "NA"
		line$ENDSV <- "NA"
		line$MAXENDSV <- "NA"
		line$genotype <- "NA"
		line$QUAL <- "NA"
		block_ind_write_smoove <- rbind(block_ind_write_smoove,line)
	}
}

colnames(block_ind_write_delly) <- c(colnames(block_ind),"ID","filter","ratio","overlap","MINSTARTSV","STARTSV","ENDSV","MAXENDSV","genotype","QUAL") 

write.table(block_ind_write_delly, paste(species,scaffold,"_SV_PASS_block_",block,"_delly.txt",sep = ""), quote = FALSE, row.names = FALSE, sep = "\t")

colnames(block_ind_write_smoove) <- c(colnames(block_ind),"ID","filter","ratio","overlap","MINSTARTSV","STARTSV","ENDSV","MAXENDSV","genotype","QUAL") 

write.table(block_ind_write_smoove, paste(species,scaffold,"_SV_PASS_block_",block,"_smoove.txt",sep = ""), quote = FALSE, row.names = FALSE, sep = "\t")

