# clean environment variables
rm(list=ls()) 

#install and load the packages
if(!require(reshape2))install.packages("reshape2")
if(!require(ggalluvial))install.packages("ggalluvial")
library(tidyr)
library("reshape2", quietly=T, warn.conflicts=F)
library("ggalluvial")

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
# Design of experiment
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design<-design[design$Sample=="Grus nigricollis",]

arg <-  read.delim("D:/project/grus_arg/card/protein/protein_TMP.txt", row.names= 1,  header=T, sep="\t")
head(arg)
library(tidyr)
arg_t<- as.data.frame(t(arg))
arg_t$ID<-row.names(arg_t)
arg_t<- separate(arg_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(arg_t)<-arg_t$ID

arg_t<-arg_t[,!colnames(arg_t)%in% c("ID", "xxx")]
arg_t[1:3,1:3]
arg_t<-arg_t[rownames(arg_t)%in% rownames(design),]
taxonomy_arg = read.delim("D:/project/grus_arg/card/protein/protein.txt", row.names= 1,header=T, sep="\t")
head(taxonomy_arg)
colnames(taxonomy_arg)
taxonomy_arg<-taxonomy_arg[,colnames(taxonomy_arg)%in% c("AMR.Gene.Family","Resistance.Mechanism","Drug.Class","Antibiotic")]

arg_design<-merge(design[,c("SamplingSeason","SamplingLocationName")],arg_t,by="row.names")
arg_design = aggregate(arg_design[,-c(1:3)], by=arg_design[2], FUN=sum)
row.names(arg_design)<-arg_design$SamplingSeason
arg_design<-arg_design[,-1]
arg<-as.data.frame(t(arg_design))

tax_count_arg = merge(taxonomy_arg, arg, by="row.names")
head(tax_count_arg)
row.names(tax_count_arg)<-tax_count_arg$Row.names
tax_count_arg<-tax_count_arg[,!colnames(tax_count_arg)=="Row.names"]
#micro
taxonomy= read.delim("nucleotide2.txt", row.names= 1,header=T, sep="\t")
head(taxonomy)
taxonomy<-taxonomy[rownames(taxonomy)%in% rownames(taxonomy_arg),]
tax_count_arg<-tax_count_arg[rownames(tax_count_arg)%in% rownames(taxonomy),]
taxonomy_p<-taxonomy[,colnames(taxonomy)%in% c("Phylum","Genus")]
tax_all<-merge(taxonomy_p,tax_count_arg,by="row.names")
tax_all<-tax_all[,c(3,4,8:11)]
tax_all$Drug.Class <- ifelse(grepl(";", tax_all$Drug.Class), 
                             "multidrug", tax_all$Drug.Class)

tax_F<-tax_all[tax_all$Genus %in% c("Campylobacter","Staphylococcus","Enterobacter","Haemophilus",
                                    "Bacteroides",
                                    "Parabacteroides","Helicobacter","Escherichia" ,"Ruminococcus"),]

library(tidyr)
df2<-gather(tax_F, key="SamplingSeason", value="value", 3:6)
str(df2)
library(ggsci)
ggplot(data=df2,aes(Genus,value,fill=Drug.Class))+
  geom_bar(stat="identity",position="stack",  width=0.7,size=0.25)+
  theme(axis.text.x = element_text(angle = 325,vjust = 0.2,hjust = 0.2))
df3<-df2
df3$Drug.Class <- ifelse(df3$Drug.Class %in% c("elfamycin antibiotic", "fluoroquinolone antibiotic", 
                                               "fusidane antibiotic", "isoniazid-like antibiotic", 
                                               "multidrug", "peptide antibiotic", 
                                               "phosphonic acid antibiotic", "pleuromutilin antibiotic",
                                               "rifamycin antibiotic"), df3$Drug.Class, "Low Abundance")

p<-ggplot(data=df3,aes(Genus,value,fill=Drug.Class))+
  geom_bar(stat="identity",position="stack",  width=0.7,size=0.25)+
  theme(axis.text.x = element_text(angle = 325,vjust = 0.2,hjust = 0.2))+
  
  scale_fill_manual(values=c("#C2A074","#E6AD88","#B19167","#4F3C19","#7E6148","#CCCC99","#CCCC66","#80796B",
                             "#808180","#666633"))+
  main_theme+
  
  labs( y="Abundance")

p

# ggsave("harmaful_micorobiota_arg.pdf", p,  width = 6, height = 4)
head(df3)
df3<-df3[df3$value>0,]
df3$SamplingSeason <- factor(df3$SamplingSeason,
                                  levels = c("Spring", "Summer",
                                             "Autumn","Winter"))
p2<-ggplot(data=df3,aes(Genus,value,fill=Drug.Class))+
  geom_bar(stat="identity",position="stack",  width=0.7,size=0.25)+
  theme(axis.text.x = element_text(angle = 325,vjust = 0.2,hjust = 0.2))+
  
  scale_fill_manual(values=c("#C2A074","#E6AD88","#B19167","#4F3C19","#7E6148",
                             "#CCCC99","#CCCC66","#80796B",
                             "#808180","#666633"))+
  main_theme+facet_wrap(. ~ SamplingSeason,scales = "free_y")

labs( y="Abundance")

p2
# ggsave("harmaful_micorobiota_arg_facet_wrap_only_grus.pdf", p2,  width = 6, height = 4)














