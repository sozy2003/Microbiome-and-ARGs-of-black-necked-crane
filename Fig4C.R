
# The relationship between microbial and arg betadiversity. 

# clean environment variables
rm(list=ls()) 
# load(file = "Figure4A,B.RData")
#16s
# load related packages
if(!require(ggplot2))install.packages("ggplot2")
library("ggplot2") 
library("dplyr")
library("ggpmisc")
library("vegan")
# Set ggplot2 ploting parameter
main_theme <-  theme(panel.background=element_blank(),
                     panel.grid=element_blank(),
                     axis.line.x=element_line(size=.5, colour="black"),
                     axis.line.y=element_line(size=.5, colour="black"),
                     axis.ticks=element_line(color="black"),
                     axis.text=element_text(color="black", size=7),
                     legend.position="right",
                     legend.background=element_blank(),
                     legend.key=element_blank(),
                     legend.text= element_text(size=7),
                     text=element_text(family="sans", size=7))
#  Design of experiment
design <- read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK")
design<-design[design$Sample=="Grus nigricollis",]
#bray_curtis distance
otu<- read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")
otu<-otu[,colnames(otu)%in% rownames(design)]
otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)
otu_Flattening<-t(otu_Flattening)
betadiv <- vegdist(otu_Flattening,method = "bray")
betadiv<- as.matrix(betadiv)
betadiv = betadiv[rownames(design), rownames(design)]


dis <- as.dist(betadiv)
SamplingSeason <- factor(design$SamplingSeason, levels = c("Spring", "Summer",
                                                               "Autumn","Winter"))
mod <- betadisper(dis, SamplingSeason, type = "centroid")

response <- mod$distances

beta <- data.frame(response=response, 
                   SamplingLocationName=design$SamplingLocationName, 
                   SamplingSeason=design$SamplingSeason)
#arg#######

library(vegan) 
library(tidyr)
otu_arg<-read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")
otu_table_t<- as.data.frame(t(otu_arg))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID

otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]


otu_arg<-as.data.frame(t(otu_table_t))
otu_arg<-otu_arg[,colnames(otu_arg)%in% rownames(design)]
otu_Flattening_arg = t(t(otu_arg)/colSums(otu_arg,na=T)) * 100 

otu_Flattening_arg<-t(otu_Flattening_arg)
betadiv_arg <- vegdist(otu_Flattening_arg,method = "bray")
betadiv_arg<- as.matrix(betadiv_arg)
betadiv_arg <-  betadiv_arg[row.names(design)%in%row.names(design),] 

betadiv_arg = betadiv_arg[rownames(design), rownames(design)]
dis_arg <- as.dist(betadiv_arg)
mod_arg <- betadisper(dis_arg, SamplingSeason, type = "centroid")
response_arg <- mod_arg$distances



beta_arg <- data.frame(response_arg, SamplingSeason=design$SamplingSeason)
beta_all<-cbind(beta,beta_arg)
beta_all<-beta_all[,-5]
beta_all$SamplingSeason <- factor(beta_all$SamplingSeason,
                                        levels = c("Spring", "Summer",
                                                   "Autumn","Winter"))

library(ggsci)

p4<- ggplot(beta_all,aes(x = response, y = response_arg))+
  
  geom_point(aes(fill=SamplingSeason),size=2.5,shape=21)+
  geom_smooth(beta_all, mapping=aes(x = response, y = response_arg),method = "lm",color="#0099CC")+
  scale_y_continuous(name = "Bray-Curtis ARG dissimilarity")+
  scale_x_continuous(name = "Bray-Curtis microbiome dissimilarity")
p4<-p4+annotate("text",label="spearman:r==0.8642~p<0.01",family="Times",parse=T,x=0.55,y=0.2,color="#0099CC",size=4)+
  scale_fill_manual(values=c("#FED439FF",
                             "#7AC5CD","#46732EFF",
                             "#8B5742"))+main_theme

p4

# ggsave("spearman_BC_arg_micro_changecolor_arg.pdf", p4,width =6, height =4)




set.seed(000)
mantel(betadiv_arg,betadiv,method="spearman")









