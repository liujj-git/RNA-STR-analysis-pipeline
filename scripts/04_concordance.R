# Genotype agreement, reference deviation and sequence differences | Fig. 4, S10-S11, S13-S14
# Run from the repository root with Rscript run.R 04.

library(readxl)
library(vcfR)
library(tidyr)
library(ggplot2)
library(data.table)
####input
##config
config<-read.table(input("GRCh38.hipstr_reference.refine.bed"))
##sample_info
repeated_samples<-as.data.frame(read_xlsx(input("VBsampleinfo.xlsx"),sheet = "repeatability"))
colnames(repeated_samples)<-repeated_samples[1,]
repeated_samples<-repeated_samples[-1,]
sample_info<-as.data.frame(read_xlsx(input("VBsampleinfo.xlsx"),sheet = "concordance"))
colnames(sample_info)<-sample_info[1,]
sample_info<-sample_info[-1,]
##rawvcf,GT,DP
raw_vcf<-read.vcfR(input("pstr.recode.vcf.gz"))
GT<-extract.gt(raw_vcf,element = "GT")
DP<-extract.gt(raw_vcf,element = "DP")

DP<-as.data.frame(DP)
DP<-data.frame("locus"=rownames(DP),gather(DP,key = "sample",value = "DP"))
DP<-na.omit(DP)
DP$DP <- as.numeric(DP$DP)
##pSTR group (annotation)
pSTR_group<-read.table(prior("02", "STR_annotation_group.txt"),header = T)

####allele sequence
##processing
#allele sequence
allele_ladder<-data.frame("locus"=raw_vcf@fix[,3],
                          "Ref"=raw_vcf@fix[,4],
                          "Alt"=raw_vcf@fix[,5])
allele_ladder<-na.omit(gather(allele_ladder,key = "allele_group",value = "sequence",-locus)) #Ref & Alt
temp1<-allele_ladder[!grepl(",",allele_ladder$sequence),]
temp2<-allele_ladder[grepl(",",allele_ladder$sequence),]
#allele group
temp3<-do.call(rbind,apply(temp2, 1, function(x){
  alt_allele<-unlist(strsplit(x[3],","))
  data.frame("locus"=x[1],
             "allele_group"=1:length(alt_allele),
             "sequence"=alt_allele,
             row.names = NULL)
}))
temp3<-temp3[nchar(temp3$sequence)!=0,]
temp1<-rbind(temp1,temp3)
temp1$allele_group[temp1$allele_group=="Ref"]<-0
temp1$allele_group[temp1$allele_group=="Alt"]<-1
#ncopy label
temp1$period_size<-as.numeric(config[match(temp1$locus,config[,6]),4])
temp2<-nchar(temp1[,3])%/%temp1[,4]
temp3<-nchar(temp1[,3])%%temp1[,4]
temp3[temp3!=0]<-paste(".",temp3[temp3!=0],sep = "")
temp3[temp3==0]<-""
temp1$ncopy<-paste(temp2,temp3,sep = "") #ncopy
temp1$ncopy_label<-paste(temp1$locus,temp1$ncopy,sep = "@")
temp2<-as.data.frame(table(temp1$ncopy_label))
temp2[,1]<-as.character(temp2[,1])
temp2<-temp2[temp2$Freq!=1,1]
setDT(temp1) #data.table
temp1[!temp1$ncopy_label%in%temp2,ncopy_label := ncopy]
temp1[temp1$ncopy_label%in%temp2,ncopy_label :={
  paste(ncopy, seq_along(ncopy), sep = "_")
},by=ncopy_label]
temp1$unique_label<-paste(temp1$locus,temp1$allele_group,sep = "@")
allele_ladder<-temp1
#output:allele_sequence.concordance.txt
allele_ladder<-allele_ladder[,c("locus","period_size","allele_group","sequence","ncopy","ncopy_label")]
allele_ladder<-allele_ladder[order(allele_ladder$locus),]
write.table(allele_ladder,file="allele_sequence.concordance.txt",col.names = T,row.names = F,quote = F,sep = "\t")
allele_sequence<-allele_ladder
allele_sequence$ncopy<-as.numeric(allele_sequence$ncopy)
rm(raw_vcf,allele_ladder)

sample_GTcounts<-data.frame()
for (i in seq_along(repeated_samples$individual)) {
  temp1<-data.frame("individual"=repeated_samples$individual[i],
                    "group"="duplication1",
                    "sample"=repeated_samples$R1[i],
                    "GTcounts"=length(na.omit(GT[,colnames(GT)==repeated_samples$R1[i]])))
  temp2<-data.frame("individual"=repeated_samples$individual[i],
                    "group"="duplication2",
                    "sample"=repeated_samples$R2[i],
                    "GTcounts"=length(na.omit(GT[,colnames(GT)==repeated_samples$R2[i]])))
  sample_GTcounts<-rbind(sample_GTcounts,temp1,temp2)
}
sample_GTcounts<-sample_GTcounts[order(sample_GTcounts$GTcounts,decreasing = T),]
sample_GTcounts$individual<-factor(sample_GTcounts$individual,levels = unique(sample_GTcounts$individual))
sample_GTcounts$sample<-factor(sample_GTcounts$sample,levels =sample_GTcounts$sample)
sample_GTcounts$group<-factor(sample_GTcounts$group,levels = c("duplication1","duplication2"))
sharedlocus_counts_df<-data.frame()
for (i in repeated_samples$individual) {
  temp1<-as.character(repeated_samples$R1[repeated_samples$individual==i])
  temp2<-as.character(repeated_samples$R2[repeated_samples$individual==i])
  temp3<-GT[,match(c(temp2,temp1),colnames(GT))]
  temp4<-data.frame("individual"=i,
                    "duplication1"=temp1,
                    "duplication2"=temp2,
                    "duplication1_locus_counts"=length(na.omit(temp3[,1])),
                    "duplication2_locus_counts"=length(na.omit(temp3[,2])),
                    "shared_locus_counts"=nrow(na.omit(temp3)))
  sharedlocus_counts_df<-rbind(sharedlocus_counts_df,temp4)
}
#concordance_repeated_df
concordance_repeated_df<-data.frame()
for (i in repeated_samples$individual) {
  temp1<-repeated_samples$R1[repeated_samples$individual==i]
  temp2<-repeated_samples$R2[repeated_samples$individual==i]

  temp3<-as.data.frame(na.omit(GT[,match(c(temp2,temp1),colnames(GT))]))
  temp3<-gather(data.frame("locus"=rownames(temp3),temp3),key = "sample",value = "GT",-"locus")
  temp3<-separate(temp3,col = "GT",into=c("v1","v2"),sep = "\\|")
  temp3[as.numeric(temp3$v1)>as.numeric(temp3$v2),c("v1","v2")]<-
    temp3[as.numeric(temp3$v1)>as.numeric(temp3$v2),c("v2","v1")]
  temp3<-unite(temp3,c("v1","v2"),col = "GT",sep = ",")
  temp3<-spread(temp3,key = "sample",value = "GT")
  rownames(temp3)<-temp3$locus
  temp3<-temp3[,-1]
  temp4<-temp3[temp3[,1]==temp3[,2],]
  df1<-data.frame("individual"=i,
                  "duplication1"=temp1,
                  "duplication2"=temp2,
                  "locus"=rownames(temp4),
                  "GT1"=temp4[,1],
                  "GT2"=temp4[,2],
                  "concordance"=2) #identical GT counts
  concordance_repeated_df<-rbind(concordance_repeated_df,df1)
  temp3<-temp3[temp3[,1]!=temp3[,2],]
  if(nrow(temp3)!=0){
    df2<-data.frame() #half_identical or completely_different
    for (p in 1:nrow(temp3)) {
      GT1<-sort(as.numeric(unlist(strsplit(temp3[p,1],","))))
      GT2<-sort(as.numeric(unlist(strsplit(temp3[p,2],","))))
      temp4<-ifelse(length(intersect(GT1,GT2))==1,1,# one shared allele
                    0)
      df2<-rbind(df2,data.frame("individual"=i,
                                "duplication1"=temp1,
                                "duplication2"=temp2,
                                "locus"=rownames(temp3)[p],
                                "GT1"=paste(GT1,collapse = ","),
                                "GT2"=paste(GT2,collapse = ","),
                                "concordance"=temp4))
    }
    concordance_repeated_df<-rbind(concordance_repeated_df,df2)
  }
}
concordance_repeated_df$DP1<-as.numeric(DP$DP[match(paste(concordance_repeated_df$duplication1,
                                               concordance_repeated_df$locus,sep="@"),
                                         paste(DP$sample,DP$locus,sep="@"))])
concordance_repeated_df$DP2<-as.numeric(DP$DP[match(paste(concordance_repeated_df$duplication2,
                                               concordance_repeated_df$locus,sep="@"),
                                         paste(DP$sample,DP$locus,sep="@"))])
write.table(concordance_repeated_df,file="concordance_repeated_df.txt",
            col.names = T,row.names = F,quote = F,sep="\t")
concordance_repeated_sample_df<-data.frame()
concordance_repeated_sample_df2<-data.frame()
for (p in c(0,10,20,30)) {
  temp4<-concordance_repeated_df[concordance_repeated_df$DP1>=p&concordance_repeated_df$DP2>=p,]
  if(nrow(temp4)!=0){
    for (i in unique(temp4$individual)) {
      temp1<-as.data.frame(table(temp4[temp4$individual==i,"concordance"]))
      temp1$percentage<-temp1$Freq/sum(temp1$Freq)
      temp2<-data.frame("DPthreshold"=p,
                        "individual"=i,
                        "group"=as.character(temp1$Var1),
                        "percentage"=temp1$percentage,
                        "counts"=temp1$Freq)
      concordance_repeated_sample_df<-rbind(concordance_repeated_sample_df,temp2)
      temp3<-data.frame("DPthreshold"=p,
                        "individual"=i,
                        "counts"=sum(temp1$Freq))
      concordance_repeated_sample_df2<-rbind(concordance_repeated_sample_df2,temp3)
    }
  }
}
temp1<-concordance_repeated_sample_df2[concordance_repeated_sample_df2$DPthreshold==0,]
temp1<-temp1[order(temp1$counts,decreasing = F),]
concordance_repeated_sample_df$individual<-factor(concordance_repeated_sample_df$individual,
                                                  levels = temp1$individual)
concordance_repeated_sample_df$DPthreshold<-factor(concordance_repeated_sample_df$DPthreshold,
                                                  levels = c(0,10,20,30))
concordance_repeated_sample_df$group<-factor(concordance_repeated_sample_df$group,
                                    levels = c(0,1,2),
                                    labels = c("non_identical","partial_identical","identical"))
halfidentical_repeated_df<-concordance_repeated_df[concordance_repeated_df$concordance==1,
                                                   c("individual","duplication1","duplication2",
                                                     "locus","GT1","GT2","DP1","DP2")]
halfidentical_repeated_df<-separate(halfidentical_repeated_df,
                                    col="GT1",into = c("GT1_A1","GT1_A2"),sep = ",")
halfidentical_repeated_df<-separate(halfidentical_repeated_df,
                                    col="GT2",into = c("GT2_A1","GT2_A2"),sep = ",")
for (i in 1:nrow(halfidentical_repeated_df)) {
  temp1<-halfidentical_repeated_df[i,c("GT1_A1","GT1_A2")]
  temp2<-halfidentical_repeated_df[i,c("GT2_A1","GT2_A2")]
  temp3<-unique(intersect(temp1,temp2))
  halfidentical_repeated_df$dif_GT1[i]<-ifelse(length(temp1[temp1!=temp3])!=0,temp1[temp1!=temp3],temp3)
  halfidentical_repeated_df$dif_GT2[i]<-ifelse(length(temp2[temp2!=temp3])!=0,temp2[temp2!=temp3],temp3)
}
temp1<-match(paste(halfidentical_repeated_df$locus,halfidentical_repeated_df$dif_GT1,sep = "@"),
             paste(allele_sequence$locus,allele_sequence$allele_group,sep = "@"))
temp2<-match(paste(halfidentical_repeated_df$locus,halfidentical_repeated_df$dif_GT2,sep = "@"),
             paste(allele_sequence$locus,allele_sequence$allele_group,sep = "@"))
halfidentical_repeated_df$ncopy1<-as.numeric(allele_sequence$ncopy[temp1])
halfidentical_repeated_df$ncopy2<-as.numeric(allele_sequence$ncopy[temp2])
halfidentical_repeated_df$dif_step<-abs(halfidentical_repeated_df$ncopy1-halfidentical_repeated_df$ncopy2)
halfidentical_repeated_df$sequence1<-allele_sequence$sequence[temp1]
halfidentical_repeated_df$sequence2<-allele_sequence$sequence[temp2]
halfidentical_repeated_df<-na.omit(halfidentical_repeated_df)
halfidentical_repeated_df2<-data.frame()
for (p in c(0,10,20,30)) {
  temp1<-halfidentical_repeated_df[halfidentical_repeated_df$DP1>=p&
                                      halfidentical_repeated_df$DP2>=p,]
  if(nrow(temp1)!=0){
    temp2<-as.data.frame(table(temp1$dif_step[temp1$dif_step%%1==0&
                                            temp1$dif_step<=10]))
    temp2<-temp2[order(temp2$Freq,decreasing = T),]
    halfidentical_repeated_df2<-rbind(halfidentical_repeated_df2,data.frame("DPthreshold"=p,temp2))
  }
}
colnames(halfidentical_repeated_df2)<-c("DPthreshold","dif_step","counts")
halfidentical_repeated_df2$dif_step<-as.numeric(as.character(halfidentical_repeated_df2$dif_step))
halfidentical_repeated_df2$DPthreshold<-factor(halfidentical_repeated_df2$DPthreshold,levels = c(0,10,20,30))
halfidentical_repeated_df2$group[halfidentical_repeated_df2$dif_step==0]<-"sequence_discordance"
halfidentical_repeated_df2$group[halfidentical_repeated_df2$dif_step>0]<-"positive_length_discordance"
halfidentical_repeated_df2$group[halfidentical_repeated_df2$dif_step<0]<-"negative_length_discordance"
iav_locus<-as.data.frame(table(halfidentical_repeated_df$locus))
colnames(iav_locus)<-c("locus","halfidentical_genotypepair_counts")
temp1<-as.data.frame(table(halfidentical_repeated_df$locus[halfidentical_repeated_df$dif_step==0]))
iav_locus$iav_counts<-temp1$Freq[match(iav_locus$locus,temp1$Var1)]
iav_locus$iav_counts[is.na(iav_locus$iav_counts)]<-0
iav_locus$percentage<-iav_locus$iav_counts/iav_locus$halfidentical_genotypepair_counts
iav_sequence<-halfidentical_repeated_df[halfidentical_repeated_df$dif_step==0,
                                        c("locus","ncopy1","ncopy2","sequence1","sequence2")]
df1<-data.frame()
for (i in 1:nrow(iav_sequence)) {
  temp1<-data.frame("S1"=unlist(strsplit(iav_sequence$sequence1[i],"")),
                    "S2"=unlist(strsplit(iav_sequence$sequence2[i],"")))
  temp1$concordance[temp1$S1==temp1$S2]<-1
  temp1$concordance[temp1$S1!=temp1$S2]<-0
  temp2<-data.frame("locus"=iav_sequence$locus[i],
                    "allele_length"=nchar(iav_sequence$sequence1[i]),
                    "dif_location"=as.numeric(rownames(temp1[temp1$concordance==0,])),
                    "base1"=temp1$S1[temp1$concordance==0],
                    "base2"=temp1$S2[temp1$concordance==0])
  for (p in 1:nrow(temp2)) {
    temp2$changed_base_pattern[p]<-paste(sort(as.character(temp2[p,c("base1","base2")])),collapse = "_")
  }
  df1<-rbind(df1,temp2)
}
df1$dif_location_percentage<-df1$dif_location/df1$allele_length
iav_sequence<-df1
iav_sequence$changed_base_pattern<-gsub("_","|",iav_sequence$changed_base_pattern)
iav_difbase_counts<-data.frame("iav"=unique(paste(iav_sequence$locus,"_",iav_sequence$allele_length,
                               "@",iav_sequence$dif_location,sep="")))
iav_difbase_counts<-separate(iav_difbase_counts,col="iav",into = c("iav","dif_location"),sep = "@")
iav_difbase_counts<-as.data.frame(table(iav_difbase_counts$iav))
iav_changed_base_pattern<-data.frame()
for (i in c(unique(pSTR_group$final_group),"Total")) {
  if(i!="Total"){
    temp1<-pSTR_group$locus[pSTR_group$final_group==i]
    temp2<-iav_sequence[iav_sequence$locus%in%temp1,]
    temp3<-as.data.frame(table(temp2$changed_base_pattern[
      paste(temp2$locus,temp2$allele_length,sep = "_")%in%as.character(iav_difbase_counts[iav_difbase_counts$Freq==1,1])
    ]))# retain single substitutions
    colnames(temp3)<-c("pattern","counts")
    temp3$percentage<-temp3$counts/sum(temp3$counts)
  }else{
    temp2<-iav_sequence
    temp3<-as.data.frame(table(temp2$changed_base_pattern[
      paste(temp2$locus,temp2$allele_length,sep = "_")%in%as.character(iav_difbase_counts[iav_difbase_counts$Freq==1,1])
    ]))# retain single substitutions
    colnames(temp3)<-c("pattern","counts")
    temp3$percentage<-temp3$counts/sum(temp3$counts)
  }
  iav_changed_base_pattern<-rbind(iav_changed_base_pattern,
                                  data.frame("region"=i,temp3))
}
iav_changed_base_pattern$label<-paste(iav_changed_base_pattern$counts,
                                      " (",round(iav_changed_base_pattern$percentage,4)*100,"%)",sep = "")
od<-iav_changed_base_pattern[iav_changed_base_pattern$region=="Total",]
od<-od[order(od$percentage,decreasing = T),]
iav_changed_base_pattern$pattern<-factor(iav_changed_base_pattern$pattern,
                                         levels = as.character(od$pattern))
iav_changed_base_pattern$region<-factor(iav_changed_base_pattern$region,
                                        levels = c("CDS","5_UTR","3_UTR","intron","intergenic","Total"))
iav_changed_base_pattern2<-iav_sequence[paste(iav_sequence$locus,iav_sequence$allele_length,sep = "_")%in%
                                          as.character(iav_difbase_counts[iav_difbase_counts$Freq==1,1]),
                                        c("locus","changed_base_pattern","dif_location_percentage")]
temp1<-as.data.frame(table(iav_changed_base_pattern2$changed_base_pattern))
temp1<-temp1[order(temp1$Freq,decreasing = T),]
iav_changed_base_pattern2$changed_base_pattern<-factor(iav_changed_base_pattern2$changed_base_pattern,
                                                       levels = as.character(temp1$Var1))
colnames(iav_changed_base_pattern2)[2]<-"Base_Variant_patterns"

sample_GTcounts2<-data.frame()
for (i in seq_along(unique(c(sample_info$RNA,sample_info$DNA)))) {
  temp1<-unique(c(sample_info$RNA,sample_info$DNA))[i]
  print(temp1)
  if(temp1%in%sample_info$RNA){
    temp2<-data.frame("individual"=temp1,
                      "group"="RNA",
                      "sample"=temp1,
                      "GTcounts"=length(na.omit(GT[,colnames(GT)==temp1])))
  }else{
    temp2<-data.frame("individual"=unique(sample_info$RNA[sample_info$DNA==temp1]),
                      "group"="DNA",
                      "sample"=temp1,
                      "GTcounts"=length(na.omit(GT[rownames(GT)%in%DP$locus[DP$sample==temp1&DP$DP>=3]
                        ,colnames(GT)==temp1])))
  }
  sample_GTcounts2<-rbind(sample_GTcounts2,temp2)
}
sample_GTcounts2<-sample_GTcounts2[order(sample_GTcounts2$GTcounts,decreasing = T),]
sample_GTcounts2$individual<-factor(sample_GTcounts2$individual,levels = unique(sample_GTcounts2$individual))
sample_GTcounts2$sample<-factor(sample_GTcounts2$sample,levels =unique(sample_GTcounts2$sample))
sample_GTcounts2$group<-factor(sample_GTcounts2$group,levels = c("RNA","DNA"))
sharedlocus_counts_df2<-data.frame()
for (i in 1:nrow(sample_info)) {
  temp1<-as.character(sample_info$RNA[i])
  temp2<-as.character(sample_info$DNA[i])
  print(c(temp1,temp2))
  temp3<-GT[rownames(GT)%in%DP$locus[DP$sample==temp1&DP$DP>=3],# RNA DP >= 3
            match(c(temp1,temp2),colnames(GT))]
  temp4<-data.frame("individual"=temp1,
                    "RNA"=temp1,
                    "DNA"=temp2,
                    "RNA_locus_counts"=length(na.omit(temp3[,1])),
                    "DNA_locus_counts"=length(na.omit(temp3[,2])),
                    "shared_locus_counts"=nrow(na.omit(temp3)))
  sharedlocus_counts_df2<-rbind(sharedlocus_counts_df2,temp4)
}
#concordance_compared_df
concordance_compared_df<-data.frame()
for (i in 1:nrow(sample_info)) {
  temp1<-as.character(sample_info$RNA[i])
  temp2<-as.character(sample_info$DNA[i])

  temp3<-as.data.frame(na.omit(GT[rownames(GT)%in%DP$locus[DP$sample==temp1&DP$DP>=3],
                                  match(c(temp1,temp2),colnames(GT))]))
  temp3<-gather(data.frame("locus"=rownames(temp3),temp3),key = "sample",value = "GT",-"locus")
  temp3<-separate(temp3,col = "GT",into=c("v1","v2"),sep = "\\|")
  temp3[as.numeric(temp3$v1)>as.numeric(temp3$v2),c("v1","v2")]<-
    temp3[as.numeric(temp3$v1)>as.numeric(temp3$v2),c("v2","v1")]
  temp3<-unite(temp3,c("v1","v2"),col = "GT",sep = ",")
  temp3<-spread(temp3,key = "sample",value = "GT")
  rownames(temp3)<-temp3$locus
  temp3<-temp3[,-1]
  temp4<-temp3[temp3[,1]==temp3[,2],]
  df1<-data.frame("individual"=temp1,
                  "RNA"=temp1,
                  "DNA"=temp2,
                  "locus"=rownames(temp4),
                  "GT_RNA"=temp4[,colnames(temp4)==temp1],
                  "GT_DNA"=temp4[,colnames(temp4)==temp2],
                  "concordance"=2) #identical GT counts
  concordance_compared_df<-rbind(concordance_compared_df,df1)
  temp3<-temp3[temp3[,1]!=temp3[,2],]
  if(nrow(temp3)!=0){
    df2<-data.frame() #half_identical or completely_different
    for (p in 1:nrow(temp3)) {
      GT1<-sort(as.numeric(unlist(strsplit(temp3[p,colnames(temp3)==temp1],","))))
      GT2<-sort(as.numeric(unlist(strsplit(temp3[p,colnames(temp3)==temp2],","))))
      temp4<-ifelse(length(intersect(GT1,GT2))==1,1,# one shared allele
                    0)
      df2<-rbind(df2,data.frame("individual"=temp1,
                                "RNA"=temp1,
                                "DNA"=temp2,
                                "locus"=rownames(temp3)[p],
                                "GT_RNA"=paste(GT1,collapse = ","),
                                "GT_DNA"=paste(GT2,collapse = ","),
                                "concordance"=temp4))
    }
    concordance_compared_df<-rbind(concordance_compared_df,df2)
  }
}
concordance_compared_df$DP_RNA<-as.numeric(DP$DP[match(paste(concordance_compared_df$RNA,
                                                             concordance_compared_df$locus,sep="@"),
                                                    paste(DP$sample,DP$locus,sep="@"))])
concordance_compared_df$DP_DNA<-as.numeric(DP$DP[match(paste(concordance_compared_df$DNA,
                                                             concordance_compared_df$locus,sep="@"),
                                                    paste(DP$sample,DP$locus,sep="@"))])
write.table(concordance_compared_df,file="concordance_compared_df.txt",
            col.names = T,row.names = F,quote = F,sep="\t")
nrow(concordance_compared_df[concordance_compared_df$DP_RNA<=10,])/nrow(concordance_compared_df)
nrow(concordance_compared_df[concordance_compared_df$DP_RNA>=30,])/nrow(concordance_compared_df)
concordance_compared_sample_df<-data.frame()
concordance_compared_sample_df2<-data.frame()
for (p in c(0,10,20,30)) {
  temp4<-concordance_compared_df[concordance_compared_df$DP_RNA>=p,]
  if(nrow(temp4)!=0){
    for (i in unique(temp4$individual)) {
      temp1<-as.data.frame(table(temp4[temp4$individual==i,"concordance"]))
      temp1$percentage<-temp1$Freq/sum(temp1$Freq)
      temp2<-data.frame("DPthreshold"=p,
                        "individual"=i,
                        "group"=as.character(temp1$Var1),
                        "percentage"=temp1$percentage,
                        "counts"=temp1$Freq)
      concordance_compared_sample_df<-rbind(concordance_compared_sample_df,temp2)
      temp3<-data.frame("DPthreshold"=p,
                        "individual"=i,
                        "counts"=sum(temp1$Freq))
      concordance_compared_sample_df2<-rbind(concordance_compared_sample_df2,temp3)
    }
  }
}
temp1<-concordance_compared_sample_df2[concordance_compared_sample_df2$DPthreshold==0,]
temp1<-temp1[order(temp1$counts,decreasing = F),]
concordance_compared_sample_df$individual<-factor(concordance_compared_sample_df$individual,
                                                  levels = temp1$individual)
concordance_compared_sample_df$DPthreshold<-factor(concordance_compared_sample_df$DPthreshold,
                                                   levels = c(0,10,20,30))
concordance_compared_sample_df$group<-factor(concordance_compared_sample_df$group,
                                             levels = c(0,1,2),
                                             labels = c("non_identical","partial_identical","identical"))
halfidentical_compared_df<-concordance_compared_df[concordance_compared_df$concordance==1,
                                                   c("individual","RNA","DNA",
                                                     "locus","GT_RNA","GT_DNA","DP_RNA","DP_DNA")]
halfidentical_compared_df<-separate(halfidentical_compared_df,
                                    col="GT_RNA",into = c("GT_RNA_A1","GT_RNA_A2"),sep = ",")
halfidentical_compared_df<-separate(halfidentical_compared_df,
                                    col="GT_DNA",into = c("GT_DNA_A1","GT_DNA_A2"),sep = ",")
for (i in 1:nrow(halfidentical_compared_df)) {
  temp1<-halfidentical_compared_df[i,c("GT_RNA_A1","GT_RNA_A2")]
  temp2<-halfidentical_compared_df[i,c("GT_DNA_A1","GT_DNA_A2")]
  temp3<-unique(intersect(temp1,temp2))
  halfidentical_compared_df$dif_GT_RNA[i]<-ifelse(length(temp1[temp1!=temp3])!=0,temp1[temp1!=temp3],temp3)
  halfidentical_compared_df$dif_GT_DNA[i]<-ifelse(length(temp2[temp2!=temp3])!=0,temp2[temp2!=temp3],temp3)
}
temp1<-match(paste(halfidentical_compared_df$locus,halfidentical_compared_df$dif_GT_RNA,sep = "@"),
             paste(allele_sequence$locus,allele_sequence$allele_group,sep = "@"))
temp2<-match(paste(halfidentical_compared_df$locus,halfidentical_compared_df$dif_GT_DNA,sep = "@"),
             paste(allele_sequence$locus,allele_sequence$allele_group,sep = "@"))
halfidentical_compared_df$ncopy_RNA<-as.numeric(allele_sequence$ncopy[temp1])
halfidentical_compared_df$ncopy_DNA<-as.numeric(allele_sequence$ncopy[temp2])
halfidentical_compared_df$dif_step<-halfidentical_compared_df$ncopy_RNA-halfidentical_compared_df$ncopy_DNA
halfidentical_compared_df$sequence_RNA<-allele_sequence$sequence[temp1]
halfidentical_compared_df$sequence_DNA<-allele_sequence$sequence[temp2]
halfidentical_compared_df<-na.omit(halfidentical_compared_df)
halfidentical_compared_df2<-data.frame()
for (p in c(0,10,20,30)) {
  temp1<-halfidentical_compared_df[halfidentical_compared_df$DP_RNA>=p,]
  if(nrow(temp1)!=0){
    temp2<-as.data.frame(table(temp1$dif_step[temp1$dif_step%%1==0&
                                                temp1$dif_step<=10&
                                                temp1$dif_step>=-10]))
    temp2<-temp2[order(temp2$Freq,decreasing = T),]
    halfidentical_compared_df2<-rbind(halfidentical_compared_df2,data.frame("DPthreshold"=p,temp2))
  }
}
halfidentical_type_df<-data.frame("type"=c("sequence_discordance","positive_length_discordance","negative_length_discordance"),
                                  "repeated"=c(length(halfidentical_repeated_df$dif_step[halfidentical_repeated_df$dif_step==0]),
                                               length(halfidentical_repeated_df$dif_step[halfidentical_repeated_df$dif_step>0]),
                                               length(halfidentical_repeated_df$dif_step[halfidentical_repeated_df$dif_step<0])),
                                  "compared"=c(length(halfidentical_compared_df$dif_step[halfidentical_compared_df$dif_step==0]),
                                               length(halfidentical_compared_df$dif_step[halfidentical_compared_df$dif_step>0]),
                                               length(halfidentical_compared_df$dif_step[halfidentical_compared_df$dif_step<0])))
halfidentical_type_df2<-data.frame("group"=c("repeated","compared"),
                                   "half_identical_counts"=c(sum(halfidentical_type_df$repeated),sum(halfidentical_type_df$compared)),
                                   "iav_counts"=c(halfidentical_type_df$repeated[halfidentical_type_df$type=="sequence_discordance"],
                                                  halfidentical_type_df$compared[halfidentical_type_df$type=="sequence_discordance"]),
                                  "iav_percentage"=c(halfidentical_type_df$repeated[halfidentical_type_df$type=="sequence_discordance"]/sum(halfidentical_type_df$repeated),
                                                     halfidentical_type_df$compared[halfidentical_type_df$type=="sequence_discordance"]/sum(halfidentical_type_df$compared)),
                                  "non_iav_counts"=c(sum(halfidentical_type_df$repeated[halfidentical_type_df$type!="sequence_discordance"]),
                                                     sum(halfidentical_type_df$compared[halfidentical_type_df$type!="sequence_discordance"])),
                                  "one_copy_dif_counts"=c(nrow(halfidentical_repeated_df[abs(halfidentical_repeated_df$dif_step)==1,]),
                                                          nrow(halfidentical_compared_df[abs(halfidentical_compared_df$dif_step)==1,])),
                                  "one_copy_dif_percentage"=c(nrow(halfidentical_repeated_df[abs(halfidentical_repeated_df$dif_step)==1,])/
                                                                sum(halfidentical_type_df$repeated[halfidentical_type_df$type!="sequence_discordance"]),
                                                              nrow(halfidentical_compared_df[abs(halfidentical_compared_df$dif_step)==1,])/
                                                                sum(halfidentical_type_df$compared[halfidentical_type_df$type!="sequence_discordance"])))
colnames(halfidentical_compared_df2)<-c("DPthreshold","dif_step","counts")
halfidentical_compared_df2$dif_step<-as.numeric(as.character(halfidentical_compared_df2$dif_step))
halfidentical_compared_df2$DPthreshold<-factor(halfidentical_compared_df2$DPthreshold,levels = c(0,10,20,30))
halfidentical_compared_df2$group[halfidentical_compared_df2$dif_step==0]<-"sequence_discordance"
halfidentical_compared_df2$group[halfidentical_compared_df2$dif_step>0]<-"positive_length_discordance"
halfidentical_compared_df2$group[halfidentical_compared_df2$dif_step<0]<-"negative_length_discordance"
halfidentical_compared_df2$group<-factor(halfidentical_compared_df2$group,
                                         levels = c("sequence_discordance","negative_length_discordance","positive_length_discordance"))
iav_locus2<-as.data.frame(table(halfidentical_compared_df$locus))
colnames(iav_locus2)<-c("locus","halfidentical_genotypepair_counts")
temp1<-as.data.frame(table(halfidentical_compared_df$locus[halfidentical_compared_df$dif_step==0]))
iav_locus2$iav_counts<-temp1$Freq[match(iav_locus2$locus,temp1$Var1)]
iav_locus2$iav_counts[is.na(iav_locus2$iav_counts)]<-0
iav_locus2$percentage<-iav_locus2$iav_counts/iav_locus2$halfidentical_genotypepair_counts
temp1<-rbind(data.frame("group"="RNA-RNA","iav_percentage"=iav_locus$percentage[
  iav_locus$halfidentical_genotypepair_counts>=3]),
             data.frame("group"="RNA-DNA","iav_percentage"=iav_locus2$percentage[
               iav_locus2$halfidentical_genotypepair_counts>=3]))
temp1$group<-factor(temp1$group,levels = c("RNA-RNA","RNA-DNA"))
my_comparison<-list(c("RNA-RNA","RNA-DNA"))
iav_sequence2<-halfidentical_compared_df[halfidentical_compared_df$dif_step==0,
                                        c("locus","ncopy_RNA","ncopy_DNA","sequence_RNA","sequence_DNA")]
df1<-data.frame()
for (i in 1:nrow(iav_sequence2)) {
  temp1<-data.frame("S1"=unlist(strsplit(iav_sequence2$sequence_RNA[i],"")),
                    "S2"=unlist(strsplit(iav_sequence2$sequence_DNA[i],"")))
  temp1$concordance[temp1$S1==temp1$S2]<-1
  temp1$concordance[temp1$S1!=temp1$S2]<-0
  temp2<-data.frame("locus"=iav_sequence2$locus[i],
                    "allele_length"=nchar(iav_sequence2$sequence_RNA[i]),
                    "dif_location"=as.numeric(rownames(temp1[temp1$concordance==0,])),
                    "base1"=temp1$S1[temp1$concordance==0],
                    "base2"=temp1$S2[temp1$concordance==0])
  temp2$changed_base_pattern<-paste(temp2$base2,temp2$base1,sep = "_")
  df1<-rbind(df1,temp2)
}
df1$dif_location_percentage<-df1$dif_location/df1$allele_length
iav_sequence2<-df1
iav_sequence2$changed_base_pattern<-gsub("_","to",iav_sequence2$changed_base_pattern)
iav_difbase_counts2<-data.frame("iav"=unique(paste(iav_sequence2$locus,"_",iav_sequence2$allele_length,
                                                  "@",iav_sequence2$dif_location,sep="")))
iav_difbase_counts2<-separate(iav_difbase_counts2,col="iav",into = c("iav","dif_location"),sep = "@")
iav_difbase_counts2<-as.data.frame(table(iav_difbase_counts2$iav))
iav_changed_base_pattern_compared<-data.frame()
for (i in c(unique(pSTR_group$final_group),"Total")) {
  if(i!="Total"){
    temp1<-pSTR_group$locus[pSTR_group$final_group==i]
    temp2<-iav_sequence2[iav_sequence2$locus%in%temp1,]
    temp3<-as.data.frame(table(temp2$changed_base_pattern[
      paste(temp2$locus,temp2$allele_length,sep = "_")%in%as.character(iav_difbase_counts2[iav_difbase_counts2$Freq==1,1])
    ]))# retain single substitutions
    colnames(temp3)<-c("pattern","counts")
    temp3$percentage<-temp3$counts/sum(temp3$counts)
  }else{
    temp2<-iav_sequence2
    temp3<-as.data.frame(table(temp2$changed_base_pattern[
      paste(temp2$locus,temp2$allele_length,sep = "_")%in%as.character(iav_difbase_counts2[iav_difbase_counts2$Freq==1,1])
    ]))# retain single substitutions
    colnames(temp3)<-c("pattern","counts")
    temp3$percentage<-temp3$counts/sum(temp3$counts)
  }
  iav_changed_base_pattern_compared<-rbind(iav_changed_base_pattern_compared,
                                  data.frame("region"=i,temp3))
}
iav_changed_base_pattern_compared$label<-paste(iav_changed_base_pattern_compared$counts,
                                      " (",round(iav_changed_base_pattern_compared$percentage,4)*100,"%)",sep = "")
od<-iav_changed_base_pattern_compared[iav_changed_base_pattern_compared$region=="Total",]
od<-od[order(od$percentage,decreasing = T),]
iav_changed_base_pattern_compared$pattern<-factor(iav_changed_base_pattern_compared$pattern,
                                         levels = as.character(od$pattern))
iav_changed_base_pattern_compared$region<-factor(iav_changed_base_pattern_compared$region,
                                        levels = c("CDS","5_UTR","3_UTR","intron","intergenic","Total"))
iav_changed_base_compared_pattern2<-iav_sequence2[paste(iav_sequence2$locus,iav_sequence2$allele_length,sep = "_")%in%
                                          as.character(iav_difbase_counts2[iav_difbase_counts2$Freq==1,1]),
                                        c("locus","changed_base_pattern","dif_location_percentage")]
temp1<-as.data.frame(table(iav_changed_base_compared_pattern2$changed_base_pattern))
temp1<-temp1[order(temp1$Freq,decreasing = T),]
iav_changed_base_compared_pattern2$changed_base_pattern<-factor(iav_changed_base_compared_pattern2$changed_base_pattern,
                                                       levels = as.character(temp1$Var1))
colnames(iav_changed_base_compared_pattern2)[2]<-"Base_Variant_patterns"

#RNA-RNA
concordance_repeated_df$pSTRgroup<-pSTR_group[match(concordance_repeated_df$locus,pSTR_group$locus),
                                              "final_group"]
concordance_region_repeated_df<-data.frame()
concordance_region_repeated_df2<-data.frame()
for (i in unique(concordance_repeated_df$pSTRgroup)) {
  temp1<-as.data.frame(table(concordance_repeated_df[concordance_repeated_df$pSTRgroup==i,"concordance"]))
  temp1$percentage<-temp1$Freq/sum(temp1$Freq)
  temp2<-data.frame("region"=i,
                    "group"=as.character(temp1$Var1),
                    "percentage"=temp1$percentage,
                    "counts"=temp1$Freq)
  concordance_region_repeated_df<-rbind(concordance_region_repeated_df,temp2)
  temp3<-data.frame("region"=i,
                    "counts"=sum(temp1$Freq))
  concordance_region_repeated_df2<-rbind(concordance_region_repeated_df2,temp3)
}
concordance_region_repeated_df$region<-factor(concordance_region_repeated_df$region,
                                     levels = c("CDS","5_UTR","3_UTR","intron","intergenic"))
concordance_region_repeated_df$group<-factor(concordance_region_repeated_df$group,
                                    levels = c(0,1,2),
                                    labels = c("non_identical","partial_identical","identical"))
#RNA-DNA
concordance_compared_df$pSTRgroup<-pSTR_group[match(concordance_compared_df$locus,pSTR_group$locus),
                                              "final_group"]
concordance_region_compared_df<-data.frame()
concordance_region_compared_df2<-data.frame()
for (i in unique(concordance_compared_df$pSTRgroup)) {
  temp1<-as.data.frame(table(concordance_compared_df[concordance_compared_df$pSTRgroup==i,"concordance"]))
  temp1$percentage<-temp1$Freq/sum(temp1$Freq)
  temp2<-data.frame("region"=i,
                    "group"=as.character(temp1$Var1),
                    "percentage"=temp1$percentage,
                    "counts"=temp1$Freq)
  concordance_region_compared_df<-rbind(concordance_region_compared_df,temp2)
  temp3<-data.frame("region"=i,
                    "counts"=sum(temp1$Freq))
  concordance_region_compared_df2<-rbind(concordance_region_compared_df2,temp3)
}
concordance_region_compared_df$region<-factor(concordance_region_compared_df$region,
                                              levels = c("CDS","5_UTR","3_UTR","intron","intergenic"))
concordance_region_compared_df$group<-factor(concordance_region_compared_df$group,
                                             levels = c(0,1,2),
                                             labels = c("non_identical","partial_identical","identical"))
#RNA-RNA
concordance_repeated_df$locus_length<-config[match(concordance_repeated_df$locus,config[,6]),3]-
  config[match(concordance_repeated_df$locus,config[,6]),2]+1
concordance_allele_length_repeated<-concordance_repeated_df[,c("locus","concordance","locus_length")]
concordance_allele_length_repeated$concordance<-factor(concordance_allele_length_repeated$concordance,
                                              levels = c(0,1,2),
                                              labels = c("non_identical","partial_identical","identical"))
my_comparison<-list(c("non_identical","partial_identical"),
                    c("partial_identical","identical"),
                    c("non_identical","identical"))
#RNA-DNA
concordance_compared_df$locus_length<-config[match(concordance_compared_df$locus,config[,6]),3]-
  config[match(concordance_compared_df$locus,config[,6]),2]+1
concordance_allele_length_compared<-concordance_compared_df[,c("locus","concordance","locus_length")]
concordance_allele_length_compared$concordance<-factor(concordance_allele_length_compared$concordance,
                                                       levels = c(0,1,2),
                                                       labels = c("non_identical","partial_identical","identical"))
repeated_samples_compared<-repeated_samples[repeated_samples$R1%in%sample_info$RNA&
                                              repeated_samples$R2%in%sample_info$RNA,]
repeated_samples_compared_df<-data.frame()
p=1
for (i in 1:nrow(repeated_samples_compared)) {
  temp1<-concordance_compared_df$locus[concordance_compared_df$RNA==repeated_samples_compared$R1[i]&
                                         concordance_compared_df$concordance==1]
  temp2<-concordance_compared_df$locus[concordance_compared_df$RNA==repeated_samples_compared$R2[i]&
                                         concordance_compared_df$concordance==1]
  if (length(intersect(temp1,temp2))!=0){
    repeated_samples_compared_df<-rbind(repeated_samples_compared_df,
                                        data.frame("group"="partial_identical",
                                                   "individual"=repeated_samples_compared$individual[i],
                                                   "locus"=intersect(temp1,temp2)))
  }
}
for (i in 1:nrow(repeated_samples_compared)) {
  temp1<-concordance_compared_df$locus[concordance_compared_df$RNA==repeated_samples_compared$R1[i]&
                                         concordance_compared_df$concordance==0]
  temp2<-concordance_compared_df$locus[concordance_compared_df$RNA==repeated_samples_compared$R2[i]&
                                         concordance_compared_df$concordance==0]
  if (length(intersect(temp1,temp2))!=0) {
    repeated_samples_compared_df<-rbind(repeated_samples_compared_df,
                                        data.frame("group"="non_identical",
                                                   "individual"=repeated_samples_compared$individual[i],
                                                   "locus"=intersect(temp1,temp2)))
  }
}
ccd <- concordance_compared_df
al  <- allele_sequence

ncopy_lu <- setNames(as.numeric(al$ncopy), paste(al$locus, al$allele_group, sep = "@"))
ref_lu   <- setNames(as.numeric(al$ncopy[al$allele_group == 0]), al$locus[al$allele_group == 0])
ase_idx     <- function(gt, k) vapply(strsplit(gt, ","), function(x) x[k], character(1))
ase_gf      <- function(mat, locus, sample) mat[cbind(match(locus, rownames(mat)), match(sample, colnames(mat)))]
ase_dpbin   <- function(x) cut(x, c(-Inf, 10, 20, 30, Inf), c("<10","10-19","20-29",">=30"), right = FALSE)
ase_copybin <- function(x) cut(round(abs(x)), c(-Inf, 0.5, 1.5, 2.5, 3.5, 4.5, Inf), c("0","1","2","3","4",">=5"))

ccd$rna_i1 <- ase_idx(ccd$GT_RNA, 1); ccd$rna_i2 <- ase_idx(ccd$GT_RNA, 2)
ccd$dna_i1 <- ase_idx(ccd$GT_DNA, 1); ccd$dna_i2 <- ase_idx(ccd$GT_DNA, 2)
ccd$rna_c1 <- ncopy_lu[paste(ccd$locus, ccd$rna_i1, sep = "@")]
ccd$rna_c2 <- ncopy_lu[paste(ccd$locus, ccd$rna_i2, sep = "@")]
ccd$dna_c1 <- ncopy_lu[paste(ccd$locus, ccd$dna_i1, sep = "@")]
ccd$dna_c2 <- ncopy_lu[paste(ccd$locus, ccd$dna_i2, sep = "@")]
ccd$ref_c  <- ref_lu[ccd$locus]
ccd <- ccd[complete.cases(ccd[, c("rna_c1","rna_c2","dna_c1","dna_c2","ref_c")]), ]

ccd$ref_dev  <- pmax(abs(ccd$dna_c1 - ccd$ref_c), abs(ccd$dna_c2 - ccd$ref_c))
ccd$dev_bin  <- ase_copybin(ccd$ref_dev)
ccd$conc_lab <- factor(ccd$concordance, levels = c(2, 1, 0),
                       labels = c("identical","partial_identical","non_identical"))
dev_tab <- as.data.frame(table(dev_bin = ccd$dev_bin, concordance = ccd$conc_lab))
dev_tot <- tapply(dev_tab$Freq, dev_tab$dev_bin, sum)
dev_tab$pct   <- 100 * dev_tab$Freq / dev_tot[as.character(dev_tab$dev_bin)]
dev_tab$n_bin <- dev_tot[as.character(dev_tab$dev_bin)]
write.table(dev_tab, "concordance_vs_refdeviation.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
rrd <- concordance_repeated_df
rrd$r1_i1 <- ase_idx(rrd$GT1, 1); rrd$r1_i2 <- ase_idx(rrd$GT1, 2)
rrd$r2_i1 <- ase_idx(rrd$GT2, 1); rrd$r2_i2 <- ase_idx(rrd$GT2, 2)
rrd$ref_c <- ref_lu[rrd$locus]
rrd$c_r1a <- ncopy_lu[paste(rrd$locus, rrd$r1_i1, sep = "@")]
rrd$c_r1b <- ncopy_lu[paste(rrd$locus, rrd$r1_i2, sep = "@")]
rrd$c_r2a <- ncopy_lu[paste(rrd$locus, rrd$r2_i1, sep = "@")]
rrd$c_r2b <- ncopy_lu[paste(rrd$locus, rrd$r2_i2, sep = "@")]
rrd <- rrd[complete.cases(rrd[, c("ref_c","c_r1a","c_r1b","c_r2a","c_r2b")]), ]
# deviation = max distance of any allele (either replicate) from the reference
rrd$ref_dev  <- pmax(abs(rrd$c_r1a - rrd$ref_c), abs(rrd$c_r1b - rrd$ref_c),
                     abs(rrd$c_r2a - rrd$ref_c), abs(rrd$c_r2b - rrd$ref_c))
rrd$dev_bin  <- ase_copybin(rrd$ref_dev)
rrd$conc_lab <- factor(rrd$concordance, levels = c(2, 1, 0),
                       labels = c("identical","partial_identical","non_identical"))
rr_dev_tab <- as.data.frame(table(dev_bin = rrd$dev_bin, concordance = rrd$conc_lab))
rr_dev_tot <- tapply(rr_dev_tab$Freq, rr_dev_tab$dev_bin, sum)
rr_dev_tab$pct   <- 100 * rr_dev_tab$Freq / rr_dev_tot[as.character(rr_dev_tab$dev_bin)]
rr_dev_tab$n_bin <- rr_dev_tot[as.character(rr_dev_tab$dev_bin)]
write.table(rr_dev_tab, "concordance_vs_refdeviation_RNARNA.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
dp_test <- function(df, dp, label) {
  d <- data.frame(grp = ifelse(df$concordance == 2, "identical", "discordant"), dp = dp)
  d <- d[is.finite(d$dp), ]
  w  <- suppressWarnings(wilcox.test(dp ~ grp, data = d))     # 'discordant' is the first level
  n1 <- sum(d$grp == "discordant"); n2 <- sum(d$grp == "identical")
  rbis <- 1 - 2 * unname(w$statistic) / (as.numeric(n1) * as.numeric(n2))  # rank-biserial (as.numeric avoids integer overflow)
  data.frame(comparison = label,
             n_discordant = n1, median_DP_discordant = median(d$dp[d$grp == "discordant"]),
             n_identical  = n2, median_DP_identical  = median(d$dp[d$grp == "identical"]),
             p_value = w$p.value, rank_biserial = rbis)
}
dp_disc_tab <- rbind(
  dp_test(ccd, ccd$DP_RNA,            "RNA-DNA (RNA depth)"),
  dp_test(rrd, pmin(rrd$DP1, rrd$DP2), "RNA-RNA (min replicate depth)"))
write.table(dp_disc_tab, "dp_discordant_vs_identical.txt", col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
library(ggplot2); library(patchwork)

## ---- unified theme ----------------------------------------------------------
theme_jgg <- theme_classic(base_family = "Arial", base_size = 9) +
  theme(axis.title = element_text(colour = "black", size = 9),
        axis.text  = element_text(colour = "black", size = 8),
        axis.line  = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(colour = "black", size = 8, margin = margin(2, 2, 2, 2)),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        legend.key.size = unit(3, "mm"),
        plot.tag = element_text(face = "bold", size = 11))

## ---- semantic concordance palette -------------------------------------------
conc_levels <- c("identical", "partial_identical", "non_identical")
conc_labels <- c("Identical", "Partial", "Non-identical")
conc_cols   <- c(identical = "#2D6DB1", partial_identical = "#E69F00", non_identical = "#D7263D")
conc_fill   <- scale_fill_manual(values = conc_cols, breaks = conc_levels,
                                 labels = conc_labels, name = "Concordance")
cmp_cols    <- c("RNA-DNA" = "#444444", "RNA-RNA" = "#0B7A75")

depthDF <- rbind(
  data.frame(comparison = "RNA-DNA",
             grp = ifelse(ccd$concordance == 2, "Identical", "Discordant"), dp = ccd$DP_RNA),
  data.frame(comparison = "RNA-RNA",
             grp = ifelse(rrd$concordance == 2, "Identical", "Discordant"), dp = pmin(rrd$DP1, rrd$DP2)))
depthDF <- depthDF[is.finite(depthDF$dp), ]
depthDF$grp <- factor(depthDF$grp, levels = c("Discordant", "Identical"))
pDepth <- ggplot(depthDF, aes(grp, log2(dp + 1), fill = grp)) +
  geom_violin(colour = NA, alpha = 0.35, width = 0.9) +
  geom_boxplot(width = 0.28, outlier.size = 0.2, linewidth = 0.3, colour = "black") +
  facet_wrap(~comparison) +
  scale_fill_manual(values = c(Discordant = "#D7263D", Identical = "#2D6DB1"), guide = "none") +
  theme_jgg + labs(x = NULL, y = "log2(DP + 1)")

lineDF <- rbind(
  data.frame(comparison = "RNA-DNA", dev_bin = dev_tab$dev_bin,
             conc = as.character(dev_tab$concordance),    pct = dev_tab$pct),
  data.frame(comparison = "RNA-RNA", dev_bin = rr_dev_tab$dev_bin,
             conc = as.character(rr_dev_tab$concordance), pct = rr_dev_tab$pct))
lineDF <- lineDF[lineDF$conc == "identical", ]
lineDF$dev_bin <- factor(as.character(lineDF$dev_bin), levels = c("0", "1", "2", "3", "4", ">=5"))
pDev <- ggplot(lineDF, aes(dev_bin, pct, colour = comparison, linetype = comparison, group = comparison)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
  scale_colour_manual(values = cmp_cols, name = NULL) +
  scale_linetype_manual(values = c("RNA-DNA" = "solid", "RNA-RNA" = "longdash"), name = NULL) +
  scale_y_continuous(limits = c(50, 100)) +
  theme_jgg + theme(legend.position = c(0.98, 0.03), legend.justification = c(1, 0),
                    legend.background = element_rect(fill = "white", colour = "grey80")) +
  labs(x = "Max allele deviation from reference (copies)", y = "Identical calls (%)")

# C  substitution spectrum; A-to-I PAIR (A-to-G + T-to-C) highlighted (lollipop)
freq <- iav_changed_base_pattern_compared
freq <- freq[freq$region == "Total", c("pattern", "percentage")]
freq <- freq[order(-freq$percentage), ]
freq$pattern <- factor(as.character(freq$pattern), levels = as.character(freq$pattern))
.norm <- toupper(gsub("[^A-Za-z]", "", as.character(freq$pattern)))
freq$hl <- ifelse(.norm %in% c("ATOG", "TTOC"), "A-to-I (A>G/T>C)", "Other")
pSpec <- ggplot(freq, aes(pattern, 100 * percentage, colour = hl)) +
  geom_segment(aes(xend = pattern, y = 0, yend = 100 * percentage), linewidth = 0.9) +
  geom_point(aes(size = hl)) +
  scale_colour_manual(values = c("A-to-I (A>G/T>C)" = "#D7263D", "Other" = "grey60"), guide = "none") +
  scale_size_manual(values = c("A-to-I (A>G/T>C)" = 2.8, "Other" = 1.8), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  theme_jgg + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) +
  labs(x = "Substitution type", y = "% of substitutions")

# D  reproducible discordance per individual (15 pairs with matched DNA)
ind15 <- as.character(repeated_samples_compared$individual)
grid  <- expand.grid(individual = ind15,
                     group = c("partial_identical", "non_identical"), stringsAsFactors = FALSE)
cnt <- as.data.frame(table(individual = repeated_samples_compared_df$individual,
                           group      = repeated_samples_compared_df$group), stringsAsFactors = FALSE)
repDF <- merge(grid, cnt, all.x = TRUE); repDF$Freq[is.na(repDF$Freq)] <- 0
ord  <- names(sort(tapply(repDF$Freq, repDF$individual, sum)))
repDF$individual <- factor(repDF$individual, levels = ord)
repDF$group <- factor(repDF$group, levels = c("partial_identical", "non_identical"),
                      labels = c("Partial", "Non-identical"))
pRepro <- ggplot(repDF, aes(individual, Freq, fill = group)) +
  geom_col(position = position_dodge(0.78), colour = "black", width = 0.68, linewidth = 0.3) +
  scale_fill_manual(values = c("Partial" = conc_cols[["partial_identical"]],
                               "Non-identical" = conc_cols[["non_identical"]]),
                    name = "Reproducible discordance") +
  coord_flip() +
  theme_jgg + theme(axis.text.y = element_text(size = 7), legend.position = "top") +
  labs(x = "Individual", y = "Reproducible discordant loci (both replicates)")

fig3 <- (pDepth | pDev | pSpec) / pRepro +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11))
ggsave("Fig4.pdf", fig3, width = 12, height = 9, device = cairo_pdf)
cat("Fig4.pdf written (A depth / B deviation / C spectrum / D reproducibility).\n")

per_ind <- do.call(rbind, lapply(unique(ccd$individual), function(i) {
  s <- ccd[ccd$individual == i, ]
  data.frame(individual = i, identical = mean(s$concordance == 2),
             partial = mean(s$concordance == 1), non_identical = mean(s$concordance == 0))
}))
rr_per_id <- do.call(rbind, lapply(unique(concordance_repeated_df$individual), function(i) {
  s <- concordance_repeated_df[concordance_repeated_df$individual == i, ]
  data.frame(individual = i, identical = mean(s$concordance == 2),
             partial_identical = mean(s$concordance == 1), non_identical = mean(s$concordance == 0))
}))
to_long <- function(df, pcol) data.frame(
  individual = rep(df$individual, 3),
  conc = factor(rep(conc_levels, each = nrow(df)), levels = rev(conc_levels)),
  pct  = 100 * c(df$identical, df[[pcol]], df$non_identical))
order_ind <- function(df) df$individual[order(-df$identical)]
rr_long <- to_long(rr_per_id, "partial_identical"); rr_long$individual <- factor(rr_long$individual, levels = order_ind(rr_per_id))
rd_long <- to_long(per_ind,   "partial");           rd_long$individual <- factor(rd_long$individual, levels = order_ind(per_ind))
mk_comp <- function(d) ggplot(d, aes(individual, pct, fill = conc)) +
  geom_col(colour = "black", width = 0.85, linewidth = 0.25) + conc_fill +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  theme_jgg + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5)) +
  labs(x = "Individual", y = "% of loci")
ggsave("FigS10.pdf",
       (mk_comp(rr_long) / mk_comp(rd_long)) + plot_layout(guides = "collect") +
         plot_annotation(tag_levels = "A") &
         theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right"),
       width = 12, height = 8, device = cairo_pdf)

recolour_region <- function(df) {
  df$group <- factor(as.character(df$group), levels = conc_levels)
  ggplot(df, aes(region, percentage, fill = group)) +
    geom_col(position = "fill", colour = "black", linewidth = 0.25) + conc_fill + theme_jgg +
    labs(x = "Region", y = "Proportion")
}
ggsave("FigS11.pdf",
       (recolour_region(concordance_region_repeated_df) | recolour_region(concordance_region_compared_df)) +
         plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
         theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right"),
       width = 10, height = 4.5, device = cairo_pdf)

sx1 <- halfidentical_compared_df2[halfidentical_compared_df2$DPthreshold == 0, ]
sx1$group <- factor(as.character(sx1$group),
                    levels = c("negative_length_discordance", "sequence_discordance", "positive_length_discordance"),
                    labels = c("Length (RNA shorter)", "Same length (sequence)", "Length (RNA longer)"))
pSX1 <- ggplot(sx1, aes(dif_step, counts, fill = group)) +
  geom_col(colour = "black", width = 0.85, linewidth = 0.25) +
  scale_fill_manual(values = c("Length (RNA shorter)" = "#2D6DB1",
                               "Same length (sequence)" = "grey65",
                               "Length (RNA longer)" = "#D7263D"), name = NULL) +
  scale_x_continuous(breaks = seq(-10, 10, 2)) +
  theme_jgg +
  labs(x = "Allele-length difference, RNA minus DNA (repeat units)", y = "Genotype pairs")
ggsave("FigS13.pdf", pSX1, width = 7, height = 4.5, device = cairo_pdf)

pos_src <- iav_changed_base_compared_pattern2
names(pos_src)[names(pos_src) == "Base_Variant_patterns"] <- "pattern"
.normp <- toupper(gsub("[^A-Za-z]", "", as.character(pos_src$pattern)))
pos_src$grp <- ifelse(.normp %in% c("ATOG", "TTOC"), "A-to-I (A>G/T>C)", "Other (10 types)")
ggsave("FigS14.pdf",
       ggplot(pos_src, aes(dif_location_percentage, after_stat(density), colour = grp)) +
         geom_density(linewidth = 0.9) + scale_x_continuous(limits = c(0, 1)) +
         scale_colour_manual(values = c("A-to-I (A>G/T>C)" = "#D7263D", "Other (10 types)" = "grey55"), name = NULL) +
         theme_jgg +
         labs(x = "Relative position in allele (0 = 5', 1 = 3')", y = "Density"),
       width = 7, height = 4.5, device = cairo_pdf)

# Summarize the reproducibility of sequence differences in paired samples.
library(readxl); library(tidyr)

ccd <- read.table("concordance_compared_df.txt", header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE, colClasses = c(GT_RNA = "character", GT_DNA = "character"))
al  <- read.table("allele_sequence.concordance.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
al_key  <- paste(al$locus, al$allele_group, sep = "@")
al_ncpy <- as.numeric(al$ncopy)

hi <- ccd[ccd$concordance == 1, c("individual","RNA","DNA","locus","GT_RNA","GT_DNA","DP_RNA","DP_DNA")]
hi <- separate(hi, "GT_RNA", c("GT_RNA_A1","GT_RNA_A2"), sep = ",")
hi <- separate(hi, "GT_DNA", c("GT_DNA_A1","GT_DNA_A2"), sep = ",")
hi$dif_GT_RNA <- NA_character_; hi$dif_GT_DNA <- NA_character_
for (i in seq_len(nrow(hi))) {
  rna <- as.character(unlist(hi[i, c("GT_RNA_A1","GT_RNA_A2")]))
  dna <- as.character(unlist(hi[i, c("GT_DNA_A1","GT_DNA_A2")]))
  shared <- unique(intersect(rna, dna))
  dr <- rna[!rna %in% shared]; dd <- dna[!dna %in% shared]
  hi$dif_GT_RNA[i] <- if (length(dr)) dr[1] else shared[1]
  hi$dif_GT_DNA[i] <- if (length(dd)) dd[1] else shared[1]
}
mR <- match(paste(hi$locus, hi$dif_GT_RNA, sep = "@"), al_key)
mD <- match(paste(hi$locus, hi$dif_GT_DNA, sep = "@"), al_key)
hi$ncopy_RNA <- al_ncpy[mR];          hi$ncopy_DNA <- al_ncpy[mD]
hi$dif_step  <- hi$ncopy_RNA - hi$ncopy_DNA
hi$sequence_RNA <- al$sequence[mR];   hi$sequence_DNA <- al$sequence[mD]
hi <- na.omit(hi)

iavs <- hi[hi$dif_step == 0, c("locus","ncopy_RNA","ncopy_DNA","sequence_RNA","sequence_DNA")]
iav_base <- data.frame()
for (i in seq_len(nrow(iavs))) {
  b <- data.frame(S1 = unlist(strsplit(iavs$sequence_RNA[i], "")),
                  S2 = unlist(strsplit(iavs$sequence_DNA[i], "")), stringsAsFactors = FALSE)
  b$conc <- ifelse(b$S1 == b$S2, 1, 0)
  if (any(b$conc == 0))
    iav_base <- rbind(iav_base, data.frame(
      locus = iavs$locus[i], allele_length = nchar(iavs$sequence_RNA[i]),
      dif_location = as.numeric(rownames(b[b$conc == 0, ])),
      base1 = b$S1[b$conc == 0], base2 = b$S2[b$conc == 0], stringsAsFactors = FALSE))
}
iav_base$changed_base_pattern <- gsub("_", "to", paste(iav_base$base2, iav_base$base1, sep = "_"))  # DNA->RNA
combos <- unique(paste(iav_base$locus, "_", iav_base$allele_length, "@", iav_base$dif_location, sep = ""))
idc <- as.data.frame(table(sub("@.*$", "", combos)))
single_iavs <- as.character(idc$Var1[idc$Freq == 1])

cat("\n=============== (III-1) SUBSTITUTION SPECTRUM ===============\n")
key  <- paste(iav_base$locus, iav_base$allele_length, sep = "_")
spec <- as.data.frame(table(iav_base$changed_base_pattern[key %in% single_iavs]))
colnames(spec) <- c("pattern", "counts"); spec$percentage <- spec$counts / sum(spec$counts)
spec <- spec[order(-spec$percentage), ]
cat("\n-- current 12-type spectrum (Fig. 4C); pattern = DNA-to-RNA direction --\n")
print(data.frame(pattern = as.character(spec$pattern), n = spec$counts,
                 pct = sprintf("%.2f%%", 100 * spec$percentage)), row.names = FALSE)
cat(sprintf("\nsingle-nucleotide-substitution fraction among iavs: %.2f%%  (%d / %d)\n",
            100 * mean(idc$Freq == 1), sum(idc$Freq == 1), nrow(idc)))

comp <- c(A = "T", T = "A", G = "C", C = "G")
canon_pair <- function(p) {
  ab <- strsplit(as.character(p), "to")[[1]]; if (length(ab) != 2) return(NA_character_)
  paste(sort(c(paste0(ab[1], "to", ab[2]), paste0(comp[[ab[1]]], "to", comp[[ab[2]]]))), collapse = " / ")
}
spec$pair <- vapply(as.character(spec$pattern), canon_pair, character(1))
ptab <- aggregate(cbind(counts, percentage) ~ pair, spec, sum); ptab <- ptab[order(-ptab$percentage), ]
cat("\n-- reverse-complement-collapsed 6 pairs (AtoG/TtoC = A-to-I editing) --\n")
print(data.frame(pair = ptab$pair, n = ptab$counts, pct = sprintf("%.2f%%", 100 * ptab$percentage)), row.names = FALSE)

cat("\n=============== (III-2) PARTIAL-IDENTICAL BREAKDOWN ===============\n")
seq_frac <- mean(hi$dif_step == 0)
cat(sprintf("partial-identical pairs (n): %d\n", nrow(hi)))
cat(sprintf("  length discordance   (dif_step != 0): %.2f%%\n", 100 * (1 - seq_frac)))
cat(sprintf("  sequence discordance (dif_step == 0): %.2f%%\n", 100 * seq_frac))

cat("\n=============== (III-3) REPRODUCIBLE DISCORDANCE (Fig. 4D) ===============\n")
rs <- as.data.frame(read_xlsx(input("VBsampleinfo.xlsx"), sheet = "repeatability"))
colnames(rs) <- rs[1, ]; rs <- rs[-1, ]
si <- as.data.frame(read_xlsx(input("VBsampleinfo.xlsx"), sheet = "concordance"))
colnames(si) <- si[1, ]; si <- si[-1, ]
rsc <- rs[rs$R1 %in% si$RNA & rs$R2 %in% si$RNA, ]
rep_df <- data.frame()
for (i in seq_len(nrow(rsc))) for (cc in c(1, 0)) {
  l1 <- ccd$locus[ccd$RNA == rsc$R1[i] & ccd$concordance == cc]
  l2 <- ccd$locus[ccd$RNA == rsc$R2[i] & ccd$concordance == cc]
  sh <- intersect(l1, l2)
  if (length(sh)) rep_df <- rbind(rep_df, data.frame(
    group = ifelse(cc == 1, "partial_identical", "non_identical"),
    individual = rsc$individual[i], locus = sh, stringsAsFactors = FALSE))
}
all_ind <- as.character(rsc$individual)
for (g in c("partial_identical", "non_identical")) {
  s <- rep_df[rep_df$group == g, ]
  per_ind <- table(factor(s$individual, levels = all_ind))
  cat(sprintf("\n[%s]\n", g))
  cat(sprintf("  per-individual reproducible loci: range %d - %d ; %d of %d individuals = 0\n",
              min(per_ind), max(per_ind), sum(per_ind == 0), length(per_ind)))
  if (nrow(s) > 0) {
    loc_ind <- tapply(s$individual, s$locus, function(x) length(unique(x)))
    cat(sprintf("  unique loci: %d ; individual-specific (in exactly 1 individual): %.1f%%\n",
                length(loc_ind), 100 * mean(loc_ind == 1)))
    top <- sort(loc_ind, decreasing = TRUE)[1]
    cat(sprintf("  most recurrent locus: %s in %d individuals\n", names(top), as.integer(top)))
  } else cat("  (no reproducible loci in this group)\n")
}
cat("\n=========================================================================\n")
