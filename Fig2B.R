
# Constrained Analysis of Principal Coordinates (CAP) based on Bray-Curtis distances for the microbiota
rm(list=ls()) 

#design
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK")  
design<-design[design$Sample=="Grus nigricollis",]


otu<- read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")
colSums(otu)
otu<-otu[,colnames(otu)%in% rownames(design)]


otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)
all_bDAT<-otu_Flattening
bDAT <- all_bDAT[, rownames(design) ]

taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")

colnames(taxonomy)

bTAX<-taxonomy
bTAX <- bTAX[rownames(bDAT),]
bTAX$OTU_ID <- rownames(bTAX)
bDAT_field <- bDAT[, rownames(design) ]

library(vegan)
# set.seed(000)     
# bDAT_field_rare <- t(rrarefy(t(bDAT_field), min(colSums(bDAT_field)) ))
# remove rows having a sum count = 0
bDAT_field_rare<-bDAT_field
bDAT_field_rare <- bDAT_field_rare[rowSums(bDAT_field_rare) >= 0,]   
# dim(bDAT_field_rare)
library(phyloseq)
library(ggplot2)
library(plyr)

field_phy <- phyloseq(sample_data(design), 
                      otu_table(bDAT_field_rare, taxa_are_rows=T), 
                      tax_table(as.matrix(bTAX[rownames(bDAT_field_rare),])) )


head(design)
# field_CAP_bray <- ordinate(field_phy, method="CAP", ~sample_type/plant_genotype, distance="bray")

field_CAP_bray <- ordinate(field_phy, method="CAP", ~SamplingSeason, distance="bray")

variability_table <- function(cca){
  
  chi <- c(cca$tot.chi, cca$CCA$tot.chi, cca$CA$tot.chi)
  variability_table <- cbind(chi, chi / chi[1])
  colnames(variability_table) <- c("inertia", "proportion")
  rownames(variability_table) <- c("total", "constrained", "unconstrained") 
  return(variability_table)
  
}

field_CAP_bray_var_tbl <- variability_table(field_CAP_bray)

# ANOVA
set.seed(000)
field_CAP_bray_anova <- anova.cca(field_CAP_bray, permutations=999)

# library(pander)
# pander(field_CAP_bray_anova[1:4])

# plot

field_phy@sam_data[["SamplingSeason"]] <- factor(field_phy@sam_data[["SamplingSeason"]],levels = c("Spring","Summer", "Autumn","Winter"))  

title <- paste("[~SamplingSeason: ",
               format(field_CAP_bray_var_tbl["constrained", "proportion"] * 100, digits=2, nsmall=1),
               "% of variance, P = ",
               format(field_CAP_bray_anova[1, 4], digits=2),
               "]", sep = "")


library(ggsci)



pdf("Field_CAP_group_only_microbiota_change_color_grus.pdf" ,width=6, height=5)

p2 <- plot_ordination(field_phy, field_CAP_bray, color ="SamplingSeason" )
p2 <- p2 + geom_point(size=3)
p2 <- p2 + scale_color_manual(values=c("#FED439FF","#7AC5CD","#46732EFF","#8B5742"))
p2 <- p2 + ggtitle(title)
p2 <- p2 + theme(plot.title = element_text(size=9, face = "bold"))
p2
dev.off()





















































