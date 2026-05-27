
rm(list=ls())
library(ggrepel)
library(ggplot2)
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
design$group<-paste(design$SamplingSeason, design$Sample, sep="_")

table(design$group)

Autumn_Grus_nigricollis<-read.csv("arg_highlight_harmaful_micorbiota_autumn_genus/ARG_Gephi_edge.csv")

Spring_Grus_nigricollis<-read.csv("arg_highlight_harmaful_micorbiota_spring_genus/ARG_Gephi_edge.csv")

Summer_Grus_nigricollis<-read.csv("arg_highlight_harmaful_micorbiota_summer_genus/ARG_Gephi_edge.csv")

Winter_Grus_nigricollis<-read.csv("arg_highlight_harmaful_micorbiota_winter_genus/ARG_Gephi_edge.csv")


autumn_grus<-table(Autumn_Grus_nigricollis$cor)
spring_grus<-table(Spring_Grus_nigricollis$cor)
Summer_grus<-table(Summer_Grus_nigricollis$cor)
winter_grus<-table(Winter_Grus_nigricollis$cor)

data_cor<-rbind(autumn_grus,spring_grus,Summer_grus,winter_grus)

colnames(data_cor)<-c("negative_cor","positive_cor")

group<-c("Autumn_Grus nigricollis","Spring_Grus nigricollis","Summer_Grus nigricollis","Winter_Grus nigricollis")

data_cor<-cbind(data_cor,group)

data_cor<-as.data.frame(data_cor)



# str(data_cor)
# data_cor$group <- as.factor(data_cor$group )
data_cor$group <- factor(data_cor$group,levels = c("Spring_Grus nigricollis", "Summer_Grus nigricollis",
                                                   "Autumn_Grus nigricollis","Winter_Grus nigricollis"))



str(data_cor)
data_cor$negative_cor<-as.numeric(data_cor$negative_cor)
data_cor$positive_cor<-as.numeric(data_cor$positive_cor)


p<-ggplot(data_cor,aes(x = group, y = negative_cor,fill=group))+
  geom_bar(stat="summary",fun=mean,position="dodge")+
  scale_fill_manual(values = c("#FED439FF","#7AC5CD","#46732EFF","#8B5742"))+
  labs(x="group")+theme(axis.text.x = element_text(angle = 325,vjust = 0.2,hjust = 0.2))
p

p2<-ggplot(data_cor,aes(x = group, y = positive_cor,fill=group))+
  geom_bar(stat="summary",fun=mean,position="dodge")+
  scale_fill_manual(values = c("#FED439FF","#7AC5CD","#46732EFF","#8B5742"))+
  labs(x="group")+theme(axis.text.x = element_text(angle = 325,vjust = 0.2,hjust = 0.2))
p2




# ggsave("arg_micro_box_pos_neg_cor_genus.pdf",p_cor, width = 11, height =4)

library(reshape2)
data_all = as.data.frame(melt(data_cor, id.vars=c("group")))
str(data_all)
library(dplyr)
data_all <- data_all %>%
  mutate(value = ifelse(variable == "negative_cor", -abs(value), value))

data_all$group <- factor(data_all$group,levels = c("Spring_Grus nigricollis", "Summer_Grus nigricollis",
                                                   "Autumn_Grus nigricollis","Winter_Grus nigricollis"))

P<-ggplot(data_all, aes(group, value, fill = variable)) + 
  geom_col() + scale_fill_manual(values = c("#7AC5CD","#CC9999"))+
  main_theme

  P
  # ggsave("arg_micro_box_pos_neg_cor_genus_new.pdf",P, width = 6, height =5)

#######spring#####
rm(list=ls())

node<-read.csv("arg_highlight_harmaful_micorbiota_spring_genus/nodeG_plot.csv")

edge<-read.csv("arg_highlight_harmaful_micorbiota_spring_genus/edge_plot.csv")

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)


colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]

node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)

node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))


edge$cor <- factor(edge$cor,levels = c("+", "-"))  



pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
   geom_text_repel(aes(X1, X2,label=Genus),size=2.5, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_spring_genus/arg_network_spring_genus_negative.pdf", pnet, width = 6, height = 5)



edge_negative<-edge[edge$cor=="-",]

node_negative<-node_micro[node_micro$X%in% edge_negative$OTU_2,]

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.0, data = node_negative)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

ggsave("./arg_highlight_harmaful_micorbiota_spring_genus/arg_network_spring_genus_negative_V2.pdf",
       pnet, width = 6, height = 5)



#######summer#####
rm(list=ls())

node<-read.csv("arg_highlight_harmaful_micorbiota_summer_genus/nodeG_plot.csv")

edge<-read.csv("arg_highlight_harmaful_micorbiota_summer_genus/edge_plot.csv")

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)


colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]

node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)

node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))


edge$cor <- factor(edge$cor,levels = c("+", "-"))  

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.5, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_summer_genus/arg_network_genus_negative.pdf", pnet, width = 6, height = 5)



edge_negative<-edge[edge$cor=="-",]

node_negative<-node_micro[node_micro$X%in% edge_negative$OTU_2,]

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.0, data = node_negative)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

 ggsave("./arg_highlight_harmaful_micorbiota_summer_genus/arg_network_genus_negative_V2.pdf",
pnet, width = 6, height = 5)
#######autumn#####
rm(list=ls())

node<-read.csv("arg_highlight_harmaful_micorbiota_autumn_genus/nodeG_plot.csv")

edge<-read.csv("arg_highlight_harmaful_micorbiota_autumn_genus/edge_plot.csv")

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)


colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]

node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)

node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))


edge$cor <- factor(edge$cor,levels = c("+", "-"))  



pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.5, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

# ggsave("./arg_highlight_harmaful_micorbiota_autumn_genus/arg_network_spring_genus_negative.pdf", pnet, width = 6, height = 5)



edge_negative<-edge[edge$cor=="-",]

node_negative<-node_micro[node_micro$X%in% edge_negative$OTU_2,]

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.0, data = node_negative)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

#  ggsave("./arg_highlight_harmaful_micorbiota_autumn_genus/arg_network_genus_negative_V2.pdf",
# pnet, width = 6, height = 5)


#######winter#####
rm(list=ls())

node<-read.csv("arg_highlight_harmaful_micorbiota_winter_genus/nodeG_plot.csv")

edge<-read.csv("arg_highlight_harmaful_micorbiota_winter_genus/edge_plot.csv")

node$Genus <- ifelse(grepl(";", node$Genus), 
                     "Multidrug", node$Genus)


colnames(edge)
edge_only<-edge[,c("OTU_1","OTU_2")]

node_arg<-node[node$elements %in% edge_only$OTU_1,]
node_micro<-node[node$elements %in% edge_only$OTU_2,]
colnames(node_micro)

node_net<-rbind(node_arg,node_micro)
node_net$filed<-factor(node_net$filed,levels = c("bac","ARG"))


edge$cor <- factor(edge$cor,levels = c("+", "-"))  

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.5, data = node_net)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet
# ggsave("./arg_highlight_harmaful_micorbiota_winter_genus/arg_network_spring_genus_negative.pdf", pnet, width = 6, height = 5)

edge_negative<-edge[edge$cor=="-",]

node_negative<-node_micro[node_micro$X%in% edge_negative$OTU_2,]

pnet <- ggplot() + geom_curve(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = as.factor(cor)),
                              data = edge,linewidth=0.5,curvature = -0.2,alpha = 0.5) +
  geom_point(aes(X1, X2,color=filed,shape=filed), data = node_net,size=4.5) +
  scale_color_manual(values = c("#CCCCCC", "#3333CC","#CC9999","#CC9966"))+
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  scale_shape_manual(values = c(19, 18))+
  geom_text_repel(aes(X1, X2,label=Genus),size=2.0, data = node_negative)+
  
  # discard default grid + titles in ggplot2
  theme(panel.background = element_blank()) +
  # theme(legend.position = "none") +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
pnet

ggsave("./arg_highlight_harmaful_micorbiota_winter_genus/arg_network_genus_negative_v2.pdf",
pnet, width = 6, height = 5)



















