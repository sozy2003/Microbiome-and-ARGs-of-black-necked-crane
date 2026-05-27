
# Source Track

rm(list=ls()) 
options(scipen = 200)
options(warn = -1)
library(tidyr)
library(dplyr)
library(reshape2)
library(ggplot2)
library(vegan)
metadata = read.table("metadata_metagenome_forseason.txt", header=T, row.names= 1, sep="\t",fileEncoding = "GBK") 

metadata$group<-paste(metadata$SamplingSeason, metadata$Sample, sep="_")


metadata<-metadata[!metadata$SamplingSeason %in%c("Spring","Autumn","Winter"),]


arg =  read.table("protein_TMP.txt", header=T, row.names= 1, sep="\t") 


arg_t<- as.data.frame(t(arg))
arg_t$ID<-row.names(arg_t)

arg_t<- separate(arg_t,ID, c("ID", "xxx"),sep = "\\.")
row.names(arg_t)<-arg_t$ID

arg_t<-arg_t[,!colnames(arg_t)%in% c("ID", "xxx")]

arg<-as.data.frame(t(arg_t))


column_indices <- which(grepl("^C|^H|^Y|^S|^W|^M", names(arg)))
arg <- arg[, column_indices]

arg = t(t(arg)/colSums(arg,na=T)) 
colSums(arg)

otus2 = t(as.matrix(arg))
otus<-ceiling(otus2)
common.sample.ids = intersect(rownames(metadata), rownames(otus))  
otus = otus[common.sample.ids,]
metadata = metadata[common.sample.ids,]  


if(length(common.sample.ids) <= 1) {
  message = paste(sprintf('Error: there are %d sample ids in common'),
                  'between the metadata file and data table')
  stop(message)
}



metadata$SourceSink[metadata$Sample%in%c("Mud", "Water", "Sheep", "Yak", "Horse")] <- "source"



metadata$SourceSink[metadata$group =="Summer_Grus nigricollis"] <- "Grus"




train.ix = which(metadata$SourceSink=='source')  
test.ix = which(metadata$SourceSink=='Grus')   

if(is.element('Description',colnames(metadata)))desc = metadata$Description   
envs = metadata$group 

source('SourceTracker.r') 
 alpha1 =alpha2 =  0.001
st = sourcetracker(otus[train.ix,], envs[train.ix])

 results = predict(st,otus[test.ix,], alpha1=alpha1, alpha2=alpha2)

 save.image(file = "source_track_summer_grus_sink_nootherseason.RData")

load (file = "source_track_summer_grus_sink_nootherseason.RData")
##########plot####################
 proportions <- results$proportions
 
 metadata_sub <- metadata[rownames(metadata)%in%rownames(results$proportions),]
 
 proportions <- proportions[rownames(metadata_sub),]
 proportions <- as.data.frame(proportions)
 
 proportions <- cbind(proportions, group=metadata_sub$group)
 
 proportions.long <- pivot_longer(proportions, cols=-group)
 proportions.long <- as.data.frame(proportions.long)
 colnames(proportions.long) <- c("group", "source", "proportion")
 mat_t2 <- proportions 
 mat_t2$samply<-row.names(mat_t2)
 mat_mean_final <-  do.call(rbind, mat_t2)[-10,]
  geno <-  mat_t2$samply
 colnames(mat_mean_final) <-  geno
 mat_mean_final<-mat_mean_final[-10,]
 mat_mean_final <-  as.data.frame(mat_mean_final)
 mat_mean_final$source <-  rownames(mat_mean_final)
 mat_mean_final
 mat_mean_final<-mat_mean_final[-c(7,8),]
 data_all <-  as.data.frame(melt(mat_mean_final, id.vars=c("source")))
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

 data_all$source <- factor(data_all$source,levels = c("Summer_Water", "Summer_Mud","Summer_Horse","Summer_Sheep",
                                              "Summer_Yak","Unknown"))
 p <-  ggplot(data_all, aes(x=variable, y = as.numeric(value), fill = source )) + 
   geom_bar(stat = "identity",position="fill", width=0.7)+ 
   scale_y_continuous(labels = scales::percent) + 
    scale_fill_manual(values = c( "#778899","#D2B48C", "#CD5C5C","#CC99CC","#E0EEEE",
                                  "#F0F0E6" ))+
   xlab("")+ylab("Percentage (%)")+
   main_theme
 
 p
 mat_mean_final_calculate<-mat_mean_final[,-21]
 str(mat_mean_final_calculate)
 mat_mean_final_calculate %>% mutate(across(where(is.character), as.numeric))  -> mat_mean_final_calculate
 mat_mean_final_calculate<-as.data.frame(t(mat_mean_final_calculate))
 
 colnames(mat_mean_final_calculate)

