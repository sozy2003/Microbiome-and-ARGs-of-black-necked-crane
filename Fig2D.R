
# alpha diversity of gut microbiota
rm(list=ls()) 
if(!require(ggplot2))install.packages("ggplot2")
library("ggplot2") 
library(ggsignif)
library(tidyr)
library(vegan)
library(car)
# Set ggplot2 drawing parameter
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

#   Design of experiment
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 

design<-design[design$Sample=="Grus nigricollis",]


#alpha diversity
# alphadiv <-  read.table("vegan.txt", header=T, row.names= 1, sep="\t")
otu<- read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")


colSums(otu)

otu<-otu[,colnames(otu)%in% rownames(design)]
otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)




otu_Flattening<-t(otu_Flattening)
shannon <- diversity(otu_Flattening, index="shannon", MARGIN = 1)
simpson <- diversity(otu_Flattening, index="simpson", MARGIN = 1)
richness <- rowSums( otu_Flattening != 0)
alphadiv_coi_fla <- data.frame(richness=richness, shannon=shannon, simpson=simpson)
alphadiv <-alphadiv_coi_fla




# design$group<-paste(design$SamplingSeason, design$Sample, sep="_")
design<-design[rownames(design)%in% rownames (alphadiv),]
alphadiv <-  alphadiv[rownames(design), ]
# write.table(alphadiv,"alphadiv_coi.txt",row.names= T, sep="\t")
#conbine the two data frames
alpha = cbind(alphadiv, design)


alpha$SamplingSeason <- factor(alpha$SamplingSeason,levels = c("Spring", "Summer",
                                             "Autumn","Winter"))





p=ggplot(alpha,aes(x=SamplingSeason,y=richness,fill=SamplingSeason))+
  geom_boxplot(alpha=1, outlier.size=0, size=0.7, width=0.5)+
  geom_point(aes(x=SamplingSeason,y=richness,),alpha=1)+
  labs(x="SamplingSeason", y="Richness") +
  scale_fill_manual()+
  theme_classic()

p=p+scale_fill_manual(values=c("#FED439FF",
                               "#7AC5CD","#46732EFF",
                               "#8B5742"))

p 

# ggsave(paste("alpha_poin_richness_only_microbiota_changecolor_grus",".pdf", sep=""), p, width =6, height =4 )


library("lme4")

mr<-glmer(richness~SamplingSeason+(1|SamplingLocationName), data =alpha, family = poisson(link = "log"))
anova(mr)#
car::Anova(mr)


library(emmeans)
EMM1 <- emmeans(mr, ~ SamplingSeason)
pairs(EMM1,adjust="BH")





















