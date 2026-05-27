
#Relative abundance of gut microbiota at the family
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

otu_table = read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")

otu_table<-otu_table[,colnames(otu_table)%in% rownames(design)]


# taxonomy for each OTU
taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")
colnames(taxonomy)
tax_count = merge(taxonomy, otu_table, by="row.names")

# group by family
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[7], FUN=sum) 
row.names(tax_count_sum)<-tax_count_sum[,1]

tax_count_sum = tax_count_sum[,-1]
tax_count_sum = tax_count_sum[!rownames(tax_count_sum)=="Unassigned",]
per = t(t(tax_count_sum)/colSums(tax_count_sum,na=T)) * 100 



mean_sort = per[(order(-rowSums(per))), ] 
colSums(mean_sort)
# mean_sort <-mean_sort[-2,]
# top10,including Low abundance
mean_sort=as.data.frame(mean_sort)
other = colSums(mean_sort[10:dim(mean_sort)[1], ])
mean_sort = mean_sort[1:(10-1), ]
mean_sort = rbind(mean_sort,other)
rownames(mean_sort)[10] = c("Low Abundance")
topN=rownames(mean_sort)

mat=mean_sort

mat_t = t(mat)
mat_t<-as.data.frame(mat_t)
# mat_t$id<-row.names(mat_t)
# library(tidyr)
# mat_t<- separate(mat_t,id, c("ID", "ac"),sep = "\\.")
# row.names(mat_t)<-mat_t$ID
# mat_t<-mat_t[,!colnames(mat_t)%in% c("ac","ID")]



mat_t2 = merge(design[c("SamplingSeason")], mat_t, by="row.names")

mat_t2 = mat_t2[,-1]

mat_mean = aggregate(mat_t2[,-1], by=mat_t2[1], FUN=mean) 
mat_mean_final = do.call(rbind, mat_mean)[-1,]


geno = mat_mean$SamplingSeason
colnames(mat_mean_final) = geno

mat_mean_final = as.data.frame(mat_mean_final)

mat_mean_final$family= rownames(mat_mean_final)

data_all = as.data.frame(melt(mat_mean_final, id.vars=c("family")))

data_all$variable <- factor(data_all$variable,levels = c("Spring", "Summer",
                                                         "Autumn","Winter"))

data_all
data_all$value<-as.numeric(data_all$value)


cl<-c("#C29A75","#7A8AA3","#A2705D","#7A8AA3","#6F7E92","#ADB6B6FF","#824645","#925B51","#647281","#B28569") 
p = ggplot( data_all, aes(x = variable, y = value, alluvium = family, stratum=family)) +
  geom_alluvium(aes(fill = family), alpha = 0.75) +
  geom_stratum(aes(fill=family))+
  # theme(axis.text.x = element_text(angle = 345,vjust = 0.2,hjust = 0.2))+
  labs(x="group", y="Relative Abundance (%)")+
  main_theme +scale_fill_manual(values =cl)
tax.alluvium=p

tax.alluvium
# ggsave("tax_alluvium_family_only_microbiota2_grus.pdf", tax.alluvium, width = 6, height = 4)
taxonomy_family<-taxonomy[!duplicated(taxonomy$Family),]
taxonomy_family<-taxonomy_family[taxonomy_family$Family %in%rownames(mat_mean_final),]



















