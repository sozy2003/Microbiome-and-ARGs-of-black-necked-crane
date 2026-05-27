
# alpha diversity of ARGs
rm(list=ls()) 

# load related packages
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


design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design<-design[design$Sample=="Grus nigricollis",]



otu<- read.delim("protein_TMP.txt", row.names= 1,  header=T, sep="\t")
head(otu)
colSums(otu)


library(tidyr)
otu_table_t<- as.data.frame(t(otu))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID
otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]
otu<-as.data.frame(t(otu_table_t))
otu<-otu[,colnames(otu)%in% rownames(design)]

otu_Flattening = t(t(otu)/colSums(otu,na=T)) * 100 
colSums(otu_Flattening)



otu_Flattening<-t(otu_Flattening)
shannon <- diversity(otu_Flattening, index="shannon", MARGIN = 1)
simpson <- diversity(otu_Flattening, index="simpson", MARGIN = 1)
richness <- rowSums( otu_Flattening != 0)
alphadiv_coi_fla <- data.frame(richness=richness, shannon=shannon, simpson=simpson)
alphadiv <-alphadiv_coi_fla

design$group<-paste(design$SamplingSeason, design$Sample, sep="_")
design<-design[rownames(design)%in% rownames (alphadiv),]
alphadiv <-  alphadiv[rownames(design), ]

alpha = cbind(alphadiv, design)


alpha$group <- factor(alpha$group,levels = c("Spring_Grus nigricollis", "Summer_Grus nigricollis",
                                             "Summer_Water", "Summer_Mud","Summer_Horse","Summer_Sheep",
                                             "Summer_Yak","Autumn_Grus nigricollis","Winter_Grus nigricollis"))#改x轴标签



library(ggsci)
p=ggplot(alpha,aes(x=group,y=shannon,fill=group))+
  geom_boxplot(alpha=1, outlier.size=0, size=0.7, width=0.5)+
  geom_point(aes(x=group,y=shannon,),alpha=1)+
  labs(x="group", y="Shannon Index") +
  scale_fill_manual()+
  theme_classic()+theme( axis.text.x = element_text(angle = 345,vjust = 0.25,hjust = 0.16))

p=p+scale_fill_simpsons()
                                        
p 


#ggsave(paste("alpha_point_shannon_arg_protein_tmp",".pdf", sep=""), p, width =6.5, height =3.5 )

p=ggplot(alpha,aes(x=group,y=richness,fill=SamplingSeason))+
  geom_boxplot(alpha=1, outlier.size=0, size=0.7, width=0.5)+
  geom_point(aes(x=SamplingSeason,y=richness,),alpha=1)+
  labs(x="SamplingSeason", y="Richness Index") 
  theme_classic()+theme( axis.text.x = element_text(angle = 345,vjust = 0.25,hjust = 0.16))

p=p+scale_fill_simpsons()
p
                                        
  #ggsave(paste("alpha_poin_richness_arg_protein_tmp",".pdf", sep=""), width =6.5, height =3.5 )



alpha$SamplingSeason<-factor(alpha$SamplingSeason,levels=c("Spring","Summer","Autumn","Winter"))




p=ggplot(alpha,aes(x=SamplingSeason,y=richness,fill=SamplingSeason))+
  geom_boxplot(alpha=1, outlier.size=0, size=0.7, width=0.5)+
  geom_point(aes(x=SamplingSeason,y=richness,),alpha=1)+
  labs(x="SamplingSeason", y="Richness Index") +
theme_classic()
# +theme( axis.text.x = element_text(angle = 345,vjust = 0.25,hjust = 0.16))

p=p+scale_fill_manual(values=c("#FED439FF",
                               "#7AC5CD","#46732EFF",
                               "#8B5742"))+main_theme
p

#ggsave(paste("alpha_poin_richness_arg_protein_tmp_change_color_onlygrus",".pdf", sep=""), width =6, height =4)



library(car)
library(performance)
library("lme4")
c<-glmer(richness~SamplingSeason+(1|SamplingLocationName), data =alpha, family = poisson(link = "log"))
anova(c)#
car::Anova(c)

library(emmeans)
EMM1 <- emmeans(c, ~ SamplingSeason)
pairs(EMM1,adjust="BH")



#simpson  
mr<-lmer(simpson~SamplingSeason+(1|SamplingLocationName), data =alpha)
anova(mr)
car::Anova(mr)


check_normality(mr) 
check_homogeneity(mr)


p1<-powerTransform(mr)
m<- lmer(bcPower(simpson, p1$roundlam)~SamplingSeason+(1|SamplingLocationName), alpha, REML=T)
car::Anova(m)


#shannon
mr<-lmer(shannon~SamplingSeason+(1|SamplingLocationName), data =alpha)
anova(mr)#
car::Anova(mr)


check_normality(mr) #
check_homogeneity(mr)#


library(emmeans)
EMM1 <- emmeans(mr, ~ SamplingSeason)
pairs(EMM1,adjust="BH")






