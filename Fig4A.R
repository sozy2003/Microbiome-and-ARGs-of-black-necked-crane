#procrustes
# clean environment variables
rm(list=ls()) 

#Procrustes analysis
library("vegan")
library("ggplot2")
library("cowplot")

#bray-curtis similarity of diet and microbiome, Mantel test 
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design<-design[design$Sample=="Grus nigricollis",]



microbiota =  read.table("tax_only_microbiota_TPM_change_name2.txt", header=T, row.names= 1, sep="\t") 
rowSums(microbiota)
microbiota<-microbiota[,colnames(microbiota)%in% rownames(design)]

microbiota = t(t(microbiota)/colSums(microbiota,na=T)) * 100 
colSums(microbiota)
ARG= read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")

library(tidyr)
otu_table_t<- as.data.frame(t(ARG))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID

otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]


ARG<-as.data.frame(t(otu_table_t))

ARG<-ARG[,colnames(ARG)%in% rownames(design)]
ARG = t(t(ARG)/colSums(ARG,na=T)) * 100 
colSums(ARG)
df1=t(microbiota)
df2=t(ARG)

dist.abund <- vegdist(df1, method = "bray")
dist.abund <- as.dist(dist.abund)
mdist.abund = vegdist(df2, method = "bray")
mdist.abund <- as.dist(mdist.abund)


dpcoa <- as.data.frame(cmdscale(dist.abund)) 
mpcoa <- as.data.frame(cmdscale(mdist.abund))
mpcoa <-  mpcoa[row.names(mpcoa)%in%row.names(dpcoa),]

#procrustes analysis
pro <- procrustes(X = dpcoa, Y = mpcoa, scale = TRUE,symmetric = TRUE)
set.seed(000)
pro_test <- protest(dpcoa,mpcoa,perm=9999)
eigen <- sqrt(pro$svd$d)
percent_var <- signif(eigen/sum(eigen), 4)*100

beta_pro <- data.frame(pro$X)
trans_pro <- data.frame(pro$Yrot)
beta_pro$UserName <- rownames(beta_pro)
beta_pro$type <- "Microbiome"

colnames(design)
group=design[,c(4,5,8)]
group=group[row.names(group)%in%row.names(dpcoa),]
beta_pro=cbind(beta_pro,group)

trans_pro$UserName <- rownames(trans_pro)
trans_pro$type <- "ARG"
group=design[,c(4,5,8)]
group=group[row.names(group)%in%row.names(dpcoa),]

trans_pro=cbind(trans_pro,group)
colnames(trans_pro) <- colnames(beta_pro)
pval <- signif(pro_test$signif, 1)
plot <- rbind(beta_pro, trans_pro)

#plot
library(ggsci)

plot$SamplingSeason <- factor(plot$SamplingSeason,levels = c("Spring", "Summer",
                                                         "Autumn","Winter"))
grass_food_micro <- ggplot(plot) +
  geom_point(size = 4, alpha=0.75, aes(x = V1, y = V2, color =SamplingSeason,shape = type))+ 
  # scale_color_manual(values=c("#FFCC00",
  #                                      "#FFCCFF","#FF66CC","#FF6699","#FF99CC","#CC99CC","#CC66CC","#33CC33",
  #                                      "#3399CC")) +
  
  scale_color_manual(values=c("#FED439FF",
                              "#7AC5CD","#46732EFF",
                              "#8B5742"))+
  theme_classic() +
  scale_x_continuous()+
  scale_y_continuous()+
  geom_line(aes(x= V1, y=V2, group=UserName), col = "darkgrey", linewidth=0.2) +
  theme(panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=10,colour="black"),
        legend.position = 'bottom',
        axis.text = element_text(size=10,colour="black"),
        axis.title = element_text(size=13,colour="black"),
        aspect.ratio = 1) +
  guides(color = guide_legend(ncol = 1)) +
  xlab(paste0("PC 1 [",percent_var[1],"%]")) +
  ylab(paste0("PC 2 [",percent_var[2],"%]")) +
  annotate("text", x = 0.07, y = -0.13, label = paste0("P=",pval), size = 4) 

grass_food_micro_leg <- get_legend(grass_food_micro) 

p<-grass_food_micro + theme(legend.position = "right")
p
#ggsave("ARG_microbiome_Procrustes_changecolor_grus.pdf", p, width = 6.5, height = 3.5)





















# 
# 
