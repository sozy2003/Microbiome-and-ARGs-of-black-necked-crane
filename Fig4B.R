
# The relationship between microbial and arg alpha diversity. 

# clean environment variables
rm(list=ls()) 
# load related packages
if(!require(ggpmisc))install.packages("ggpmisc")
library("ggplot2") 
library("ggpmisc")
library(vegan) 
library(tidyr)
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

design <- read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK")
design<-design[design$Sample=="Grus nigricollis",]

otu<- read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")
otu<-otu[,colnames(otu)%in% rownames(design)]

otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)

otu_Flattening<-t(otu_Flattening)
shannon <- diversity(otu_Flattening, index="shannon", MARGIN = 1)
simpson <- diversity(otu_Flattening, index="simpson", MARGIN = 1)
richness <- rowSums( otu_Flattening != 0)
alphadiv <- data.frame(richness=richness, shannon=shannon, simpson=simpson)



otu_arg<-read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")
library(tidyr)
otu_table_t<- as.data.frame(t(otu_arg))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID

otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]


otu_arg<-as.data.frame(t(otu_table_t))
otu_arg<-otu_arg[,colnames(otu_arg)%in% rownames(design)]
otu_Flattening_arg = t(t(otu_arg)/colSums(otu_arg,na=T)) * 100 

otu_Flattening_arg<-t(otu_Flattening_arg)

shannon_arg <- diversity(otu_Flattening_arg, index="shannon", MARGIN = 1)
simpson_arg <- diversity(otu_Flattening_arg, index="simpson", MARGIN = 1)
richness_arg <- rowSums( otu_Flattening_arg != 0)
alphadiv_arg <- data.frame(richness_arg=richness_arg, shannon_arg=shannon_arg, simpson_arg=simpson_arg)

alphadiv_arg<-alphadiv_arg[row.names(alphadiv),]
alphadiv_all<-cbind(alphadiv,alphadiv_arg)
colnames(design)
alphadiv_final<-merge(alphadiv_all,design[,c("SamplingSeason","SamplingLocationName")],by="row.names")

cor.test(alphadiv_final$richness, alphadiv_final$richness_arg, method = "spearman")# <0.01 0.9711

#plot

alphadiv_final$SamplingSeason <- factor(alphadiv_final$SamplingSeason,
                                        levels = c("Spring", "Summer",
                                                               "Autumn","Winter"))

p5<- ggplot(alphadiv_final,aes(x = richness, y = richness_arg))+
  
  geom_point(aes(fill=SamplingSeason),size=2.5,shape=21)+

  geom_smooth(alphadiv_final, mapping=aes(x = richness, y = richness_arg),method = "lm",color="#0099CC")+
  scale_y_continuous(name = "Richness ARG")+
  scale_x_continuous(name = "Richness microbiome")


p5<-p5+annotate("text",label="spearman:r==0.9711~p<0.01",family="Times",parse=T,x=100000,y=0.2,color="#0099CC",size=4)+
  scale_fill_manual(values=c("#FED439FF",
                             "#7AC5CD","#46732EFF",
                             "#8B5742"))+main_theme
p5

# ggsave(paste("spearman_richness_arg_micro_changecolor_grus",".pdf", sep=""), p5,width =6, height =4 )











