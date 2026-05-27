
# Inter-individual variation represented by Bray-Curtis distances
rm(list=ls()) 

library("ggplot2") 
library("vegan")

# Set ggplot2 drawing parameter
main_theme = theme(panel.background=element_blank(),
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
# Design of experiment
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK")  #读取实验设计，方便分组
design<-design[design$Sample=="Grus nigricollis",]
otu<- read.delim("protein_TMP.txt", row.names= 1,  header=T, sep="\t")



library(tidyr)
otu_table_t<- as.data.frame(t(otu))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID

otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]

otu_table<-as.data.frame(t(otu_table_t))
otu<-otu_table

otu<-otu[,colnames(otu)%in% rownames(design)]


otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)


colSums(otu)

otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)

library(tidyr)
otu_Flattening<-t(otu_Flattening)
betadiv <- vegdist(otu_Flattening,method = "bray")
betadiv<- as.matrix(betadiv)
design <-  design[row.names(design)%in%row.names(betadiv),] 
betadiv =betadiv[rownames(design), rownames(design)] 

bray_curtis<-betadiv

library(vegan)
dis <- as.dist(bray_curtis)
SamplingSeason <- factor(design$SamplingSeason, levels = c("Spring", "Summer","Autumn","Winter"))
mod <- betadisper(dis, SamplingSeason, type = "centroid")

response <- mod$distances
beta <- data.frame(response=response, 
                   SamplingLocationName=design$SamplingLocationName, 
                   SamplingSeason=design$SamplingSeason,
                   SamplingYear=design$SamplingYear)

beta$SamplingSeason <- factor(beta$SamplingSeason, levels = c("Spring", "Summer","Autumn","Winter"))
colnames(beta)
library(ggsci)
p=ggplot(beta,aes(x=SamplingSeason,y=response,fill=SamplingSeason))+
  geom_boxplot(aes(x=SamplingSeason,y=response,fill=SamplingSeason))+
  labs(x="SamplingSeason", y="bray_curtis") + theme_classic()
p=p+geom_jitter(position=position_jitter(0.17), size=0.001, alpha=0.3)
# geom_smooth(method = "lm", formula = y ~ poly(x,3))
p=p+main_theme+ scale_fill_manual(values=c("#FED439FF",
                                           "#7AC5CD","#46732EFF",
                                           "#8B5742"))
p.boxplot=p
p.boxplot
# ggsave("beta__BC_boxplot_arg_TMP_changecolor_grus.pdf", p.boxplot, width = 6, height =4)

library(lme4)

m2 <- lmer(response~SamplingSeason+(1|SamplingLocationName), beta, REML=T)
car::Anova(m2)
library(performance)
check_normality(m2)  #
check_homogeneity(m2)

library(emmeans)
EMM1 <- emmeans(m2, ~ SamplingSeason)
pairs(EMM1,adjust="BH")










