
# Relative abundance of ARGs grouped by antibiotic drug class
rm(list=ls()) 

if(!require(reshape2))install.packages("reshape2")
if(!require(ggalluvial))install.packages("ggalluvial")
library("reshape2", quietly=T, warn.conflicts=F)
library("ggalluvial")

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


design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design<-design[design$Sample=="Grus nigricollis",]

otu_table = read.delim("protein_TMP.txt", row.names= 1,  header=T, sep="\t")


library(tidyr)
otu_table_t<- as.data.frame(t(otu_table))
otu_table_t$ID<-row.names(otu_table_t)
otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID
otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]
otu_table<-as.data.frame(t(otu_table_t))
otu_table<-otu_table[,colnames(otu_table)%in% rownames(design)]

taxonomy = read.delim("protein.txt", row.names= 1,header=T, sep="\t")
colnames(taxonomy)
taxonomy_sub<-taxonomy[,colnames(taxonomy)%in% c("AMR.Gene.Family","Resistance.Mechanism","Drug.Class","Antibiotic")]
tax_count = merge(taxonomy_sub, otu_table, by="row.names")


tax_count_sum = aggregate(tax_count[,-(1:5)], by=tax_count[2], FUN=sum) 
tax_count_sum$Drug.Class <- ifelse(grepl(";", tax_count_sum$Drug.Class), 
                                   "Multidrug", tax_count_sum$Drug.Class)
multidrug<-tax_count_sum[tax_count_sum$Drug.Class=="Multidrug",]
tax_count_sum = aggregate(tax_count_sum[,-(1)], by=tax_count_sum[1], FUN=sum) 
rownames(tax_count_sum) = tax_count_sum$Drug.Class

tax_count_sum = tax_count_sum[,-1]
tax_count_sum = tax_count_sum[!rownames(tax_count_sum)=="Unassigned",]
per = t(t(tax_count_sum)/colSums(tax_count_sum,na=T)) * 100 

mean_sort = per[(order(-rowSums(per))), ] 
colSums(mean_sort)
mean_sort=as.data.frame(mean_sort)
other = colSums(mean_sort[10:dim(mean_sort)[1], ])
mean_sort = mean_sort[1:(10-1), ]
mean_sort = rbind(mean_sort,other)
rownames(mean_sort)[10] = c("Low Abundance")
topN=rownames(mean_sort)
mean_sort <- mean_sort[,rownames(design)]

mat=mean_sort
mat_t = t(mat)
mat_t2 = merge(design[c("SamplingSeason")], mat_t, by="row.names")
mat_t2 = mat_t2[,-1]
mat_mean = aggregate(mat_t2[,-1], by=mat_t2[1], FUN=mean) # mean
mat_mean_final = do.call(rbind, mat_mean)[-1,]

geno = mat_mean$SamplingSeason
colnames(mat_mean_final) = geno
mat_mean_final = as.data.frame(mat_mean_final)
mat_mean_final$DrugClass<-row.names(mat_mean_final)

data_all = as.data.frame(melt(mat_mean_final, id.vars=c("DrugClass")))

data_all$variable <- factor(data_all$variable,levels = c("Spring", "Summer",
                                                         "Autumn","Winter"))
data_all

data_all$value<-as.numeric(data_all$value)

p = ggplot( data_all, aes(x = variable, y = value, alluvium = DrugClass, stratum=DrugClass)) +
  geom_alluvium(aes(fill = DrugClass), alpha = 0.75) +
  geom_stratum(aes(fill=DrugClass))+
  
  labs(x="group", y="Relative Abundance (%)")+
  main_theme +
  scale_fill_manual(values=c("#C2A074",
                             "#E6AD88","#B19167","#4F3C19","#ADB6B6FF","#808180B2","#B28569","#80796BFF",
                             "#647281","#666633"))
tax.alluvium=p

tax.alluvium

# ggsave("tax_alluvium_protein_DrugClass_Multidrug_grus.pdf", tax.alluvium, width = 6, height = 4)


















