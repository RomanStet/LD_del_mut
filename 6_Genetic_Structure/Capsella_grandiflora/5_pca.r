rm(list = ls())
setwd(".../6_Genetic_Structure/Capsella_grandiflora/")

pca <- read.table("./Cg_Cr145_plink.eigenvec")
head(pca)
eigenval <- scan("./Cg_Cr145_plink.eigenval")
pca <- pca[,-1]
names(pca)[1] <- "ind"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))

pve <- data.frame(PC = 1:20, pve = eigenval/sum(eigenval)*100)

ID <- pca[,1]

ID_ind <- data.frame(ID=ID, ind=c(1:182))

colnames(ID_ind) <- c("ID","ind")

ind_excl <- c("27K","145A","146J")
v_excl <- c()
for (i in c(1:nrow(pca)))
{
	if (pca$ind[i] %in% ind_excl)
	{
		v_excl <- c(v_excl,"1")
	} else {
		v_excl <- c(v_excl,"0")
	}
}
pca$excl <- as.factor(v_excl)

pca$ind <- c(1:182)

g1 <- ggplot(pca, aes(PC1, PC2)) + geom_text(aes(label=ind, color =excl), hjust=0, vjust=0, family="serif") + coord_equal() + 
	xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) + ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) + 
	xlim(c(min(pca$PC1),max(pca$PC1)+(1/6)*(max(pca$PC1)-min(pca$PC1)))) +
	theme(text=element_text(size=14,  family="serif"), legend.position = "none",
	panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.5),
	panel.grid.major = element_line(colour="grey90",linetype = "solid"), 
	panel.grid.minor = element_blank(),
	plot.title = element_text(size=20,hjust=0.5),aspect.ratio=2/3) +
	scale_color_manual(values = c("black", "red"))
	
pca <- read.table("./Cg_Cr145_plink2.eigenvec")
head(pca)
eigenval <- scan("./Cg_Cr145_plink2.eigenval")
pve <- data.frame(PC = 1:20, pve = eigenval/sum(eigenval)*100)
pca <- pca[,-1]
names(pca)[1] <- "ind"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))

ind_excl <- c("121B","152P","153G","165I","190U","193N","25I","61G")
v_excl <- c()
for (i in c(1:nrow(pca)))
{
	if (pca$ind[i] %in% ind_excl)
	{
		v_excl <- c(v_excl,"1")
	} else {
		v_excl <- c(v_excl,"0")
	}
}
pca$excl <- as.factor(v_excl)

v_ind <- numeric()

for (i in c(1:nrow(pca)))
{
	sub_ID_ind <- ID_ind[which(as.character(pca$ind[i])==as.character(ID_ind$ID)),]	
		
	v_ind <- c(v_ind, sub_ID_ind$ind[1])
}

pca$ind <- v_ind

g2 <- ggplot(pca, aes(PC1, PC2)) + geom_text(aes(label=ind, color =excl), hjust=0, vjust=0, family="serif") + coord_equal() + 
	xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) + ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)")) + 
	xlim(c(min(pca$PC1),max(pca$PC1)+(1/6)*(max(pca$PC1)-min(pca$PC1)))) +
	theme(text=element_text(size=14,  family="serif"), legend.position = "none",
	panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.5),
	panel.grid.major = element_line(colour="grey90",linetype = "solid"), 
	panel.grid.minor = element_blank(),
	plot.title = element_text(size=20,hjust=0.5),aspect.ratio=2/3) +
	scale_color_manual(values = c("black", "red"))

pdf(".../PCA_Cg.pdf",10,4)
	
ggdraw(xlim = c(0, 1), ylim = c(0, 0.5),clip = "on") +
  draw_plot(g1, 0, 0, 0.5, 0.5) +
  draw_plot(g2, 0.5, 0, 0.5, 0.5) +
  draw_plot_label(c("A", "B"), c(0, 0.5), c(0.5, 0.5), size = 17)

dev.off()


