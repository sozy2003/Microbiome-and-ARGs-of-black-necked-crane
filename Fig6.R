# clean enviroment object
rm(list=ls()) 

# install.packages("pcutils")
# install.packages("MetaNet")


library(phyloseq)
library(igraph)
library(network)
library(sna)
library(tidyverse)
library(ggClusterNet)
library(Biostrings)
library(phyloseq)
library(ggClusterNet)
library(tidyverse)
library(Biostrings)
library(readxl)
library(ggraph)
library(dplyr)
library(ggrepel)
library(tidyr)
#################################################################################################################################
#spring####################################
Envnetplot<- paste("./arg_highlight_harmaful_micorbiota_spring_genus",sep = "")


otu_table = read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")


otu_table<-otu_table[,c(1:6)]


taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")



tax_count = merge(taxonomy, otu_table, by="row.names")

tax_count[1:9,1:9]
#genus
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[8], FUN=sum) 
row.names(tax_count_sum)<-tax_count_sum$Genus
tax_count_sum = tax_count_sum[,-1]


# tax_count_sum<-tax_count_sum[rownames(tax_count_sum) %in% c("Campylobacter","Staphylococcus",
#                                                             "Enterobacter","Haemophilus","Bacteroides",
#                                                             "Parabacteroides","Helicobacter","Escherichia" ,"Ruminococcus"),]




taxonomy_genus<-taxonomy[!duplicated(taxonomy$Genus),]
rownames(taxonomy_genus)<-taxonomy_genus$Genus
taxonomy_genus<-taxonomy_genus[,-1]
taxonomy_genus<-taxonomy_genus[rownames(tax_count_sum),]

taxonomy_genus<-taxonomy_genus[,c(2:6)]



#arg 

ARG= read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")


otu_table_t<- as.data.frame(t(ARG))
otu_table_t$ID<-row.names(otu_table_t)

otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID

otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]


ARG<-as.data.frame(t(otu_table_t))

ARG<-ARG[,c(1:6)]


taxonomy_arg = read.delim("D:/project/grus_arg/card/protein/protein.txt", row.names= 1,header=T, sep="\t")

taxonomy_arg<-taxonomy_arg[,colnames(taxonomy_arg)%in% c("Best_Hit_ARO","Resistance.Mechanism","Drug.Class","Antibiotic")]

tax_count_arg = merge(taxonomy_arg, ARG, by="row.names")

# tax_count_sum_arg = aggregate(tax_count_arg[,-(1:5)], by=tax_count_arg[3], FUN=sum) 
# rownames(tax_count_sum_arg) = tax_count_sum_arg$Drug.Class
# tax_count_sum_arg<-tax_count_sum_arg[,-1]
# 
# taxonomy_arg<-taxonomy_arg[!duplicated(taxonomy_arg$Drug.Class),]
# rownames(taxonomy_arg)<-taxonomy_arg$Drug.Class

taxonomy_arg$drug_class<-taxonomy_arg$Drug.Class

colnames(taxonomy_arg)<-colnames(taxonomy_genus)

#design
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design$group<-paste(design$SamplingSeason, design$Sample, sep="_")


psARG = phyloseq(sample_data(design),
                 otu_table(as.matrix(ARG), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_arg)))



ps16s = phyloseq(sample_data(design),
                 otu_table(as.matrix(tax_count_sum), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_genus)))




ps.merge <- ggClusterNet::merge16S_ITS(ps16s = ps16s,
                                       psITS = psARG,
                                       dat2.lab = "ARG")



map =  phyloseq::sample_data(ps.merge)

head(map)
map$Group = "ARG"
phyloseq::sample_data(ps.merge) <- map


  result <- corBionetwork(ps = ps.merge,
                          N = 0,
                          
                          r.threshold = 0.8, 
                          p.threshold = 0.05,
                          group = "Group",
                          # env = data1, 
                          # envGroup = Gru,
                          # layout = "fruchtermanreingold",
                          path = Envnetplot,
                          fill = "Phylum", 
                          size = "igraph.degree", 
                          scale = TRUE, 
                          bio = TRUE, 
                          zipi = F, 
                          step = 1000, 
                          width = 12,
                          label = TRUE,
                          height = 10,
                          big = TRUE,
                          select_layout = TRUE,
                          layout_net = "model_maptree2",
                          clu_method = "cluster_fast_greedy"
                          
                          
  )
  
  tem <- model_maptree(cor =result[[5]],
                       method = "cluster_fast_greedy",
                       seed = 12
  )
  node_model = tem[[2]]
  head(node_model)
  
  p = result[[1]]
  p


data = result[[2]]
edge<-result[[3]]
node<-result[[4]]
cor=result[[5]]
#zipi

result4 = nodeEdge(cor = cor,zero = T)

edge_z = result4[[1]]

node_z = result4[[2]]

igraph  = igraph::graph_from_data_frame(edge_z, directed = FALSE, vertices = node_z)
res = ZiPiPlot(igraph = igraph, method = "cluster_fast_greedy")
zipi_plot<-res[[1]]
zipi_plot

ZiPi <- res[[2]]

# ggsave("./arg_highlight_harmaful_micorbiota_spring_genus/arg_net_work_spring_genus_zipi.pdf", zipi_plot, width = 6, height = 4)

# write.table(ZiPi,"./arg_highlight_harmaful_micorbiota_spring_genus/ZiPi_core.txt",sep="\t",row.names=T,quote =FALSE)

edge$cor <- factor(edge$cor,levels = c("+", "-"))  



# node$Phylum[node$group == 'ARG'] <- 'ARG'
# node$Genus[node$group == 'ARG'] <- 'ARG'
node$Genus <- ifelse(grepl(";", node$Genus), 
                                   "Multidrug", node$Genus)

colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]
node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)
node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))

node_net$Genus <- ifelse(node_net$Genus %in% c("Campylobacter","Staphylococcus",
                                               "Enterobacter","Haemophilus","Bacteroides",
                                               "Parabacteroides","Helicobacter","Escherichia",
                                               "Ruminococcus") & node_net$group == "bac", 
                         node_net$Genus, 
                         ifelse(node_net$group == "bac", "Other microbiota", node_net$Genus))
#########
table(node_net$Genus)
################
library(dplyr)
edge$cor_har<-"other"
edge <- edge %>%
  mutate(cor_har = case_when(
    OTU_2 == "bac_Campylobacter" ~ cor, 
    TRUE ~ cor_har                      
  ))
###

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor_har)),
                              data = edge,linewidth=0.26,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=Genus,shape=filed), data = node_net,size=4) +
  scale_color_manual(values = c("#FF0000", "#CCCCCC","#2F3F60","#C2A074", "#E6AD88", 
                                "#B19167", "#D2AF81FF", "#CCCC99", "#8491B4B2",
                                "#999999","#CCCC66","#80796BFF",
                                "#808180B2","#666633"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
   # geom_text_repel(aes(X1, X2,label=Genus),size=2, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_spring_genus/arg_net_work_spring_genus.pdf", pnet, width = 6, height = 5)

plotname1 = paste(Envnetplot,"/network_all.pdf",sep = "")
ggsave(plotname1, p,width = 20,height = 19)
tablename <- paste(Envnetplot,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
tablename <- paste(Envnetplot,"/node_model_imformation",".csv",sep = "")
write.csv(node_model,tablename)

tablename <- paste(Envnetplot,"/nodeG_plot",".csv",sep = "")
write.csv(result[[4]],tablename)
tablename <- paste(Envnetplot,"/edge_plot",".csv",sep = "")
write.csv(result[[3]],tablename)
tablename <- paste(Envnetplot,"/cor_matrix",".csv",sep = "")
write.csv(result[[5]],tablename)

####################################################################################################
#summer###################################
rm(list=ls()) 
Envnetplot<- paste("./arg_highlight_harmaful_micorbiota_summer_genus",sep = "")


otu_table = read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")


otu_table<- otu_table[,grepl("^C\\d", colnames(otu_table))]


taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")



tax_count = merge(taxonomy, otu_table, by="row.names")

tax_count[1:9,1:9]
#genus
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[8], FUN=sum) 
row.names(tax_count_sum)<-tax_count_sum$Genus
tax_count_sum = tax_count_sum[,-1]


# tax_count_sum<-tax_count_sum[rownames(tax_count_sum) %in% c("Campylobacter","Staphylococcus",
#                                                             "Enterobacter","Haemophilus","Bacteroides",
#                                                             "Parabacteroides","Helicobacter","Escherichia" ,"Ruminococcus"),]

taxonomy_genus<-taxonomy[!duplicated(taxonomy$Genus),]
rownames(taxonomy_genus)<-taxonomy_genus$Genus
taxonomy_genus<-taxonomy_genus[,-1]
taxonomy_genus<-taxonomy_genus[rownames(tax_count_sum),]

taxonomy_genus<-taxonomy_genus[,c(2:6)]
#arg 
ARG= read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")

library(tidyr)
otu_table_t<- as.data.frame(t(ARG))
otu_table_t$ID<-row.names(otu_table_t)
otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID
otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]
ARG<-as.data.frame(t(otu_table_t))
ARG<-ARG[,colnames(ARG)%in% colnames(otu_table) ]
taxonomy_arg = read.delim("D:/project/grus_arg/card/protein/protein.txt", row.names= 1,header=T, sep="\t")
taxonomy_arg<-taxonomy_arg[,colnames(taxonomy_arg)%in% c("Best_Hit_ARO","Resistance.Mechanism","Drug.Class","Antibiotic")]
tax_count_arg = merge(taxonomy_arg, ARG, by="row.names")

taxonomy_arg$drug_class<-taxonomy_arg$Drug.Class

colnames(taxonomy_arg)<-colnames(taxonomy_genus)
#design
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design$group<-paste(design$SamplingSeason, design$Sample, sep="_")

psARG = phyloseq(sample_data(design),
                 otu_table(as.matrix(ARG), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_arg)))
ps16s = phyloseq(sample_data(design),
                 otu_table(as.matrix(tax_count_sum), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_genus)))

ps.merge <- ggClusterNet::merge16S_ITS(ps16s = ps16s,
                                       psITS = psARG,
                                       dat2.lab = "ARG")



map =  phyloseq::sample_data(ps.merge)

head(map)
map$Group = "ARG"
phyloseq::sample_data(ps.merge) <- map
result <- corBionetwork(ps = ps.merge,
                        N = 0,
                        
                        r.threshold = 0.8, 
                        p.threshold = 0.05,
                        group = "Group",
                        # env = data1, 
                        # envGroup = Gru,
                        # layout = "fruchtermanreingold",
                        path = Envnetplot,
                        fill = "Phylum", 
                        size = "igraph.degree", 
                        scale = TRUE, 
                        bio = TRUE, 
                        zipi = F, 
                        step = 1000, 
                        width = 12,
                        label = TRUE,
                        height = 10,
                        big = TRUE,
                        select_layout = TRUE,
                        layout_net = "model_maptree2",
                        clu_method = "cluster_fast_greedy"
                        
                        
)

tem <- model_maptree(cor =result[[5]],
                     method = "cluster_fast_greedy",
                     seed = 12
)
node_model = tem[[2]]
head(node_model)

p = result[[1]]
p


data = result[[2]]
edge<-result[[3]]
node<-result[[4]]
cor=result[[5]]
#zipi

result4 = nodeEdge(cor = cor,zero = T)
edge_z = result4[[1]]
node_z = result4[[2]]
igraph  = igraph::graph_from_data_frame(edge_z, directed = FALSE, vertices = node_z)
res = ZiPiPlot(igraph = igraph, method = "cluster_fast_greedy")
zipi_plot<-res[[1]]
zipi_plot

ZiPi <- res[[2]]

# ggsave("./arg_highlight_harmaful_micorbiota_summer_genus/arg_net_work_summer_genus_zipi.pdf", zipi_plot, width = 6, height = 4)
# write.table(ZiPi,"./arg_highlight_harmaful_micorbiota_summer_genus/ZiPi_core.txt",sep="\t",row.names=T,quote =FALSE)
edge$cor <- factor(edge$cor,levels = c("+", "-"))  

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)

colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]
node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)


node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))

node_net$Genus <- ifelse(node_net$Genus %in% c("Campylobacter","Staphylococcus",
                                               "Enterobacter","Haemophilus","Bacteroides",
                                               "Parabacteroides","Helicobacter","Escherichia",
                                               "Ruminococcus") & node_net$group == "bac", 
                         node_net$Genus, 
                         ifelse(node_net$group == "bac", "Other microbiota", node_net$Genus))
#########
table(node_net$Genus)
################
library(dplyr)
edge$cor_har<-"other"
edge <- edge %>%
  mutate(cor_har = case_when(
    OTU_2 == "bac_Escherichia" ~ cor, 
    TRUE ~ cor_har                      
  ))
###


pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor_har)),
                              data = edge,linewidth=0.26,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=Genus,shape=filed), data = node_net,size=4) +
  scale_color_manual(values = c("#FF0000", "#CCCCCC", 
                                "#669999","#C2A074","#333366","#E6AD88",  "#B19167","#D2AF81FF",
                                "#4F3C19","#CCCC99","#8491B4B2","#999999","#CCCC66","#80796BFF",
                                "#808180B2","#339999","#666633","#9999CC"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  # geom_text_repel(aes(X1, X2,label=Genus),size=2, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_summer_genus/arg_net_work_summer_genus.pdf", pnet, width = 6, height = 5)

plotname1 = paste(Envnetplot,"/network_all.pdf",sep = "")
ggsave(plotname1, p,width = 20,height = 19)
tablename <- paste(Envnetplot,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
tablename <- paste(Envnetplot,"/node_model_imformation",".csv",sep = "")
write.csv(node_model,tablename)

tablename <- paste(Envnetplot,"/nodeG_plot",".csv",sep = "")
write.csv(result[[4]],tablename)
tablename <- paste(Envnetplot,"/edge_plot",".csv",sep = "")
write.csv(result[[3]],tablename)
tablename <- paste(Envnetplot,"/cor_matrix",".csv",sep = "")
write.csv(result[[5]],tablename)



##########################################################################################################
#autumn####################################
rm(list=ls()) 
Envnetplot<- paste("./arg_highlight_harmaful_micorbiota_autumn_genus",sep = "")
otu_table = read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")
otu_table<- otu_table[,grepl("^B\\d", colnames(otu_table))]
taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")
tax_count = merge(taxonomy, otu_table, by="row.names")
tax_count[1:9,1:9]
#genus
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[8], FUN=sum) 
row.names(tax_count_sum)<-tax_count_sum$Genus
tax_count_sum = tax_count_sum[,-1]
taxonomy_genus<-taxonomy[!duplicated(taxonomy$Genus),]
rownames(taxonomy_genus)<-taxonomy_genus$Genus
taxonomy_genus<-taxonomy_genus[,-1]
taxonomy_genus<-taxonomy_genus[rownames(tax_count_sum),]
taxonomy_genus<-taxonomy_genus[,c(2:6)]
ARG= read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")
library(tidyr)
otu_table_t<- as.data.frame(t(ARG))
otu_table_t$ID<-row.names(otu_table_t)
otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID
otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]


ARG<-as.data.frame(t(otu_table_t))
ARG<-ARG[,colnames(ARG)%in% colnames(otu_table) ]


taxonomy_arg = read.delim("D:/project/grus_arg/card/protein/protein.txt", row.names= 1,header=T, sep="\t")
taxonomy_arg<-taxonomy_arg[,colnames(taxonomy_arg)%in% c("Best_Hit_ARO","Resistance.Mechanism","Drug.Class","Antibiotic")]
tax_count_arg = merge(taxonomy_arg, ARG, by="row.names")
taxonomy_arg$drug_class<-taxonomy_arg$Drug.Class
colnames(taxonomy_arg)<-colnames(taxonomy_genus)

#design
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design$group<-paste(design$SamplingSeason, design$Sample, sep="_")

psARG = phyloseq(sample_data(design),
                 otu_table(as.matrix(ARG), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_arg)))



ps16s = phyloseq(sample_data(design),
                 otu_table(as.matrix(tax_count_sum), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_genus)))

ps.merge <- ggClusterNet::merge16S_ITS(ps16s = ps16s,
                                       psITS = psARG,
                                       dat2.lab = "ARG")

map =  phyloseq::sample_data(ps.merge)

head(map)
map$Group = "ARG"
phyloseq::sample_data(ps.merge) <- map


result <- corBionetwork(ps = ps.merge,
                        N = 0,
                        
                        r.threshold = 0.8, 
                        p.threshold = 0.05,
                        group = "Group",
                        # env = data1, 
                        # envGroup = Gru,
                        # layout = "fruchtermanreingold",
                        path = Envnetplot,
                        fill = "Phylum", 
                        size = "igraph.degree", 
                        scale = TRUE, 
                        bio = TRUE, 
                        zipi = F, 
                        step = 1000, 
                        width = 12,
                        label = TRUE,
                        height = 10,
                        big = TRUE,
                        select_layout = TRUE,
                        layout_net = "model_maptree2",
                        clu_method = "cluster_fast_greedy"
                        
                        
)

tem <- model_maptree(cor =result[[5]],
                     method = "cluster_fast_greedy",
                     seed = 12
)
node_model = tem[[2]]
head(node_model)

p = result[[1]]
p


data = result[[2]]
edge<-result[[3]]
node<-result[[4]]
cor=result[[5]]
#zipi

result4 = nodeEdge(cor = cor,zero = T)
edge_z = result4[[1]]
node_z = result4[[2]]
igraph  = igraph::graph_from_data_frame(edge_z, directed = FALSE, vertices = node_z)
res = ZiPiPlot(igraph = igraph, method = "cluster_fast_greedy")
zipi_plot<-res[[1]]
zipi_plot

ZiPi <- res[[2]]

# ggsave("./arg_highlight_harmaful_micorbiota_autumn_genus/arg_net_work_autumn_genus_zipi.pdf", zipi_plot, width = 6, height = 4)
# write.table(ZiPi,"./arg_highlight_harmaful_micorbiota_autumn_genus/ZiPi_core.txt",sep="\t",row.names=T,quote =FALSE)
edge$cor <- factor(edge$cor,levels = c("+", "-"))  
# node$Phylum[node$group == 'ARG'] <- 'ARG'
# node$Genus[node$group == 'ARG'] <- 'ARG'

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)

colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]


node_arg<-node[node$elements %in% edge_only$OTU_1,]

node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)


node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))
node_net$Genus <- ifelse(node_net$Genus %in% c("Campylobacter","Staphylococcus",
                                               "Enterobacter","Haemophilus","Bacteroides",
                                               "Parabacteroides","Helicobacter","Escherichia",
                                               "Ruminococcus") & node_net$group == "bac", 
                         node_net$Genus, 
                         ifelse(node_net$group == "bac", "Other microbiota", node_net$Genus))
#########
table(node_net$Genus)
################
pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor_har)),
                              data = edge,linewidth=0.26,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=Genus,shape=filed), data = node_net,size=4) +
  scale_color_manual(values = c( "#CCCCCC",  
                                 "#669999","#C2A074","#E6AD88","#B19167","#D2AF81FF",
                                 "#4F3C19",  "#CCCC99", "#8491B4B2","#999999","#CCCC66","#80796BFF",
                                 "#808180B2","#339999","#666633"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  # geom_text_repel(aes(X1, X2,label=Genus),size=2, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_autumn_genus/arg_net_work_autumn_genus.pdf", pnet, width = 6, height = 5)

plotname1 = paste(Envnetplot,"/network_all.pdf",sep = "")
ggsave(plotname1, p,width = 20,height = 19)
tablename <- paste(Envnetplot,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
tablename <- paste(Envnetplot,"/node_model_imformation",".csv",sep = "")
write.csv(node_model,tablename)

tablename <- paste(Envnetplot,"/nodeG_plot",".csv",sep = "")
write.csv(result[[4]],tablename)
tablename <- paste(Envnetplot,"/edge_plot",".csv",sep = "")
write.csv(result[[3]],tablename)
tablename <- paste(Envnetplot,"/cor_matrix",".csv",sep = "")
write.csv(result[[5]],tablename)

###############################################################################
#winrer####################################
Envnetplot<- paste("./arg_highlight_harmaful_micorbiota_winter_genus",sep = "")
otu_table = read.delim("tax_only_microbiota_TPM_change_name2.txt", row.names= 1,  header=T, sep="\t")
otu_table<- otu_table[,grepl("^D\\d", colnames(otu_table))]
taxonomy = read.delim("nucleotide2_microiota.txt", row.names= 1,header=T, sep="\t")
tax_count = merge(taxonomy, otu_table, by="row.names")
tax_count[1:9,1:9]
#genus
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[8], FUN=sum) 
row.names(tax_count_sum)<-tax_count_sum$Genus
tax_count_sum = tax_count_sum[,-1]
taxonomy_genus<-taxonomy[!duplicated(taxonomy$Genus),]
rownames(taxonomy_genus)<-taxonomy_genus$Genus
taxonomy_genus<-taxonomy_genus[,-1]
taxonomy_genus<-taxonomy_genus[rownames(tax_count_sum),]
taxonomy_genus<-taxonomy_genus[,c(2:6)]
#arg 
ARG= read.table("D:/project/grus_arg/card/protein/protein_TMP.txt", header=T, row.names= 1, sep="\t")
library(tidyr)
otu_table_t<- as.data.frame(t(ARG))
otu_table_t$ID<-row.names(otu_table_t)
otu_table_t<- separate(otu_table_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(otu_table_t)<-otu_table_t$ID
otu_table_t<-otu_table_t[,!colnames(otu_table_t)%in% c("ID", "xxx")]
ARG<-as.data.frame(t(otu_table_t))
ARG<-ARG[,colnames(ARG)%in% colnames(otu_table) ]
taxonomy_arg = read.delim("D:/project/grus_arg/card/protein/protein.txt", row.names= 1,header=T, sep="\t")
taxonomy_arg<-taxonomy_arg[,colnames(taxonomy_arg)%in% c("Best_Hit_ARO","Resistance.Mechanism","Drug.Class","Antibiotic")]
tax_count_arg = merge(taxonomy_arg, ARG, by="row.names")
taxonomy_arg$drug_class<-taxonomy_arg$Drug.Class
colnames(taxonomy_arg)<-colnames(taxonomy_genus)
#design
design = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 
design$group<-paste(design$SamplingSeason, design$Sample, sep="_")
# tax_count_sum_arg<-tax_count_sum_arg[,colnames(tax_count_sum)]
# tax_count_sum<-tax_count_sum[,colnames(tax_count_sum_arg)]
psARG = phyloseq(sample_data(design),
                 otu_table(as.matrix(ARG), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_arg)))


ps16s = phyloseq(sample_data(design),
                 otu_table(as.matrix(tax_count_sum), taxa_are_rows=TRUE),
                 tax_table(as.matrix(taxonomy_genus)))




ps.merge <- ggClusterNet::merge16S_ITS(ps16s = ps16s,
                                       psITS = psARG,
                                       dat2.lab = "ARG")



map =  phyloseq::sample_data(ps.merge)

head(map)
map$Group = "ARG"
phyloseq::sample_data(ps.merge) <- map


result <- corBionetwork(ps = ps.merge,
                        N = 0,
                        
                        r.threshold = 0.8, 
                        p.threshold = 0.05,
                        group = "Group",
                        # env = data1, 
                        # envGroup = Gru,
                        # layout = "fruchtermanreingold",
                        path = Envnetplot,
                        fill = "Phylum", 
                        size = "igraph.degree", 
                        scale = TRUE, 
                        bio = TRUE, 
                        zipi = F, 
                        step = 1000, 
                        width = 12,
                        label = TRUE,
                        height = 10,
                        big = TRUE,
                        select_layout = TRUE,
                        layout_net = "model_maptree2",
                        clu_method = "cluster_fast_greedy"
                        
                        
)

tem <- model_maptree(cor =result[[5]],
                     method = "cluster_fast_greedy",
                     seed = 12
)
node_model = tem[[2]]
head(node_model)

p = result[[1]]
p


data = result[[2]]
edge<-result[[3]]
node<-result[[4]]
cor=result[[5]]
#zipi

result4 = nodeEdge(cor = cor,zero = T)
edge_z = result4[[1]]
node_z = result4[[2]]

igraph  = igraph::graph_from_data_frame(edge_z, directed = FALSE, vertices = node_z)
res = ZiPiPlot(igraph = igraph, method = "cluster_fast_greedy")
zipi_plot<-res[[1]]
zipi_plot

ZiPi <- res[[2]]

# ggsave("./arg_highlight_harmaful_micorbiota_winter_genus/arg_net_work_winter_genus_zipi.pdf", zipi_plot, width = 6, height = 4)

# write.table(ZiPi,"./arg_highlight_harmaful_micorbiota_winter_genus/ZiPi_core.txt",sep="\t",row.names=T,quote =FALSE)
edge$cor <- factor(edge$cor,levels = c("+", "-"))  



# node$Phylum[node$group == 'ARG'] <- 'ARG'
# node$Genus[node$group == 'ARG'] <- 'ARG'

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)



colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]


node_arg<-node[node$elements %in% edge_only$OTU_1,]

node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)


node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))

node_net$Genus <- ifelse(node_net$Genus %in% c("Campylobacter","Staphylococcus",
                                               "Enterobacter","Haemophilus","Bacteroides",
                                               "Parabacteroides","Helicobacter","Escherichia",
                                               "Ruminococcus") & node_net$group == "bac", 
                         node_net$Genus, 
                         ifelse(node_net$group == "bac", "Other microbiota", node_net$Genus))
#########
################
library(dplyr)
edge$cor_har<-"other"
edge <- edge %>%
  mutate(cor_har = case_when(
    OTU_2 %in%c("bac_Ruminococcus","bac_Helicobacter")  ~ cor, 
    TRUE ~ cor_har                      
  ))
edge$cor_har <- factor(edge$cor_har,levels = c("+", "-","other"))  
pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor_har)),
                              data = edge,linewidth=0.26,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=Genus,shape=filed), data = node_net,size=4) +
  scale_color_manual(values = c("#FF0000","#3333CC", "#CCCCCC", 
                                "#669999","#C2A074","#E6AD88",  "#B19167","#D2AF81FF",
                                "#6699CC",
                                "#4F3C19","#CCCC99","#999999","#CCCC66","#80796BFF",
                                "#808180B2","#339999","#666633","#CC6600"))+
    scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  # geom_text_repel(aes(X1, X2,label=Genus),size=2, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_winter_genus/arg_net_work_winter_genus.pdf", pnet, width = 6, height = 5)

plotname1 = paste(Envnetplot,"/network_all.pdf",sep = "")
ggsave(plotname1, p,width = 20,height = 19)
tablename <- paste(Envnetplot,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
tablename <- paste(Envnetplot,"/node_model_imformation",".csv",sep = "")
write.csv(node_model,tablename)

tablename <- paste(Envnetplot,"/nodeG_plot",".csv",sep = "")
write.csv(result[[4]],tablename)
tablename <- paste(Envnetplot,"/edge_plot",".csv",sep = "")
write.csv(result[[3]],tablename)
tablename <- paste(Envnetplot,"/cor_matrix",".csv",sep = "")
write.csv(result[[5]],tablename)






























