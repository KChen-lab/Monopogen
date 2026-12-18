args = commandArgs(trailingOnly=TRUE)

options(error = function() {
  traceback(2)  # Print a detailed traceback on error
  quit(status = 1)  # Exit with an error status
})

library(data.table)
library(e1071)
library(ggplot2)
library(reshape2)
library(dplyr)
options(warn=-1)

#mat_gz <- "/rsrch8/scratch/bcb/zwang31/msk_spectrum/rst/SRR15217691/somatic/chr21.gl.filter.hc.cell.mat.gz"
#outdir <- "/rsrch8/scratch/bcb/zwang31/msk_spectrum/rst/SRR15217691/somatic/"
#region <- "chr21"

mat_gz <- args[1]
mat_gz_indel <- gsub(".mat.gz", ".indel.mat.gz", mat_gz)
outdir <- args[2]
region <- args[3]

### count SNV chuck regions that no germline SNVs included.
SNV_block <-function(summary=NULL){
  block <- 1
  last <- ".|."
  summary$region <- 0
  for(i in seq(1,nrow(summary),1)){
    if(summary[i,10]==".|."){
      if(last==".|." | last=="0|0"){;}
      else{	
        block <- block + 1
      }
      summary$region[i] <- block
    }
    last <- summary[i,10]
  }
  return(summary)
}

### generate positive and negative labels based on position distribution 
SVM_prepare <-function(x=NULL){
  svm<-list()
  cutoff <- 10 
  region_cnt <- table(x$region)
  filter <- names(region_cnt)[region_cnt>=3]
  neg_index <- which((x$region%in% filter & x$genotype==".|." &  x$dep4<=cutoff))
  neg <- x[neg_index,]
  pos_index <- which(!x$genotype==".|.")
  pos <- x[pos_index,]
  svm$neg <- neg 
  svm$pos <- pos
  svm$test <- x[-c(pos_index,neg_index),]
  return(svm)
}

### SVM trainning on 8 features, some features may not informative (depending on sequencing platforms) 
SVM_train <- function(label=NULL, dir=NULL, region=NULL){
  
  features_all <-c("QS", "VDB", "SGB", "RPB", "MQB", "MQSB", "BQB", "MQ0F")
  label$pos <- as.data.frame(label$pos)
  label$pos[label$pos=="None"] <- NA
  
  # remove features that are totally missed. 
  features<-c()
  for(f in features_all){
    if(all(is.na(label$pos[,f]))){;}
    else{
      features <-c(features,f)
    }
  }	
  # using median values to replace the missing values 
  train_x_pos <- impute(as.matrix(data.matrix(label$pos[,features])), what="median")
  
  # using the minior value of QS 
  vec <- train_x_pos[,colnames(train_x_pos)=="QS"]
  vec[vec>0.5] <- 1- vec[vec>0.5]
  train_x_pos[,1] <- vec
  
  label$neg <- as.data.frame(label$neg)
  label$neg[label$neg=="None"] <- NA
  train_x_neg <- impute(as.matrix(data.matrix(label$neg[,features])), what="median")
  vec <- train_x_neg[,colnames(train_x_neg)=="QS"]
  vec[vec>0.5] <- 1- vec[vec>0.5]
  train_x_neg[,1] <- vec
  
  label$test <- as.data.frame(label$test)
  label$test[label$test=="None"] <- NA
  test_x <- impute(as.matrix(data.matrix(label$test[,features])), what="median")
  vec <- test_x[,colnames(test_x)=="QS"]
  vec[vec>0.5] <- 1- vec[vec>0.5]
  test_x[,1] <- vec
  train_y_pos <- rep("POS", nrow(train_x_pos))
  train_y_neg <- rep("NEG", nrow(train_x_neg))
  
  # generate feature distribution plot to confirm whether SVM works or not
  pdf(file=paste0(dir,"svm_feature.", region, ".pdf"),width=4,height=5)
  for(i in features){
    plt_dt <- data.frame("Val"=c(train_x_pos[,i], train_x_neg[,i]),"Label"=c(train_y_pos,train_y_neg))
    p <- ggplot(aes(fill=Label, y=Val, x=Label),data=plt_dt) + geom_boxplot(position="dodge", alpha=0.5) + 
      ylab(i) + theme_classic()
    print(p)
  }
  dev.off()
  
  
  model <- svm(as.matrix(rbind(train_x_pos, train_x_neg)), 
               as.factor(c(train_y_pos,train_y_neg)), 
               probability=TRUE)
  pred <- predict(model, as.matrix(test_x), probability=TRUE)
  prob <- attr(pred, "probabilities")
  prob <-as.data.frame(prob)
  label$test$POS <- prob$POS
  label$test$NEG <- prob$NEG
  return(label)
}



twoloci <- function(mat=NULL, germIndex=NULL, somaticIndex=NULL,dis=NULL){
  
  #germIndex <- germlineIndex
  #somaticIndex <- somaticIndex
  somatic_dis_twoloci <-c()
  somatic_switch_twoloci <-c()
  somatic_posIndex <-c()
  germline_dis_twoloci <-c()
  germline_switch_twoloci <-c()
  
  for(i in seq(1,ncol(mat),1)){
    pos <- intersect(which(!mat[,i]=="0|0"),germIndex)
    if(length(pos)>2){
      somaticIndex_i <- somaticIndex[somaticIndex>min(pos) & somaticIndex<max(pos) & !mat[somaticIndex,i]=="0|0"]
      rd1 <- c()
      rd2 <- c()
      for(j in somaticIndex_i){
        index <- max(which(pos<j))
        lower1 <- pos[index]
        upper1 <- pos[index+1]
        if((dis[j]-dis[lower1]) > (dis[upper1]-dis[j])){
          rd1 <-c(rd1, abs(dis[upper1]-dis[j]))
          rd2 <-c(rd2, as.numeric(mat[j,i]==mat[upper1,i]))
        } else {
          rd1 <-c(rd1, abs(dis[lower1]-dis[j]))
          rd2 <-c(rd2, as.numeric(mat[j,i]==mat[lower1,i]))
        }
      }
      somatic_dis_twoloci <- c(somatic_dis_twoloci, rd1)
      somatic_switch_twoloci <- c(somatic_switch_twoloci, rd2)
      somatic_posIndex <-c(somatic_posIndex, somaticIndex_i)
      ############# extract profiles from germline SNVs only #######################
      lower <- pos[seq(1,length(pos)-1,1)]
      upper <- pos[seq(2,length(pos), 1)]
      germline_dis_twoloci <- c(germline_dis_twoloci, abs(dis[upper]-dis[lower]))
      germline_switch_twoloci <- c(germline_switch_twoloci, as.numeric(mat[lower,i]==mat[upper,i]))
    }
  }
  
  res <- list()
  res$somatic_dis <- somatic_dis_twoloci 
  res$somatic_switch <- somatic_switch_twoloci
  res$somatic_posIndex <- somatic_posIndex
  res$germline_dis <- germline_dis_twoloci 
  res$germline_switch <- germline_switch_twoloci
  return(res)
}



trioloci <- function(mat=NULL, germIndex=NULL, somaticIndex=NULL,dis=NULL){
  #germIndex <- germlineIndex
  #somaticIndex <- somaticIndex
  somatic_dis_trioloci <-c()
  somatic_switch_trioloci <-c()
  somatic_posIndex <-c()
  
  germline_dis_trioloci <-c()
  germline_switch_trioloci <-c()
  
  for(i in seq(1,ncol(mat),1)){
    pos <- intersect(which(!mat[,i]=="0|0"),germIndex)
    if(length(pos)>2){
      somaticIndex_i <- somaticIndex[somaticIndex>min(pos) & somaticIndex<max(pos) & !mat[somaticIndex,i]=="0|0"]
      rd1 <- c()
      rd2 <- c()
      rd3 <- c()
      for(j in somaticIndex_i){
        index <- max(which(pos<j))
        lower1 <- pos[index]
        upper1 <- pos[index+1]
        if(mat[lower1,i]==mat[upper1,i]){
          rd1 <-c(rd1, abs(dis[upper1]-dis[lower1]))
          rd2 <-c(rd2, as.numeric(mat[j,i]==mat[upper1,i]))
          rd3 <-c(rd3, j)
        } 
      }
      somatic_dis_trioloci <- c(somatic_dis_trioloci, rd1)
      somatic_switch_trioloci <- c(somatic_switch_trioloci, rd2)
      somatic_posIndex <-c(somatic_posIndex, rd3)
      
      ############  extract profiles from germline SNVs only #######################
      lower <- pos[seq(1,length(pos)-2,1)]
      middle <- pos[seq(2,length(pos)-1,1)]
      upper <- pos[seq(3,length(pos),1)]
      pos_filter<-which(mat[lower,i]==mat[upper,i])
      if(length(pos_filter)>1){
        upper <- upper[pos_filter]
        middle <- middle[pos_filter]
        lower <- lower[pos_filter]
        germline_dis_trioloci <- c(germline_dis_trioloci, abs(dis[upper]-dis[lower]))
        germline_switch_trioloci <- c(germline_switch_trioloci, as.numeric(mat[lower,i]==mat[middle,i]))
      }
    }
  }
  
  
  res <- list()
  res$somatic_dis <- somatic_dis_trioloci 
  res$somatic_switch <- somatic_switch_trioloci
  res$somatic_posIndex <- somatic_posIndex
  res$germline_dis <- germline_dis_trioloci 
  res$germline_switch <- germline_switch_trioloci
  return(res)
}

weigthedP <- function(dis=NULL, match=NULL, table=NULL){
  binsize <- c(0, 100,  500, 1000, 2500,  5000, 7500,  10000, 20000, 50000, 100000, 500000, 1000000000000000000)
  rd_p <-c()
  rd_w <-c()
  for(i in seq(2,length(binsize),1)){
    index <-which(dis<binsize[i] & dis>=binsize[i-1])
    if(length(index>0)){
      pval <- sum(match[index])/length(index)
      rd_p <-c(rd_p, pval)
      rd_w <-c(rd_w, (1-table$Prob[i])^2)
    }
  }
  p <- 1-sum(rd_p*rd_w)/(sum(rd_w))
  return(p)
}

calcP <- function(twoloci = NULL, trioloci=NULL, somaticIndex = NULL){
  
  binsize <- c(0, 100,200,300,400, 500, 1000, 2500,  5000, 7500,  10000, 20000, 50000, 100000, 500000, 1000000000000000000)
  table2 <- data.frame("bin"=binsize[seq(2,length(binsize),1)], "tol"=NA, "match"=NA, "Prob"=NA)
  for(i in seq(2,length(binsize),1)){
    pos <-which(twoloci$germline_dis<binsize[i] & twoloci$germline_dis>=binsize[i-1])
    if(length(pos)>100){
      table2$tol[i-1] <- length(pos)
      table2$match[i-1] <- sum(twoloci$germline_switch[pos])
      table2$Prob[i-1] <- 1-table2$match[i-1]/table2$tol[i-1] 
    }
  }
  table3 <- data.frame("bin"=binsize[seq(2,length(binsize),1)], "tol"=NA, "match"=NA, "Prob"=NA)
  for(i in seq(2,length(binsize),1)){
    pos <-which(trioloci$germline_dis<binsize[i] & trioloci$germline_dis>=binsize[i-1])
    if(length(pos)>100){
      table3$tol[i-1] <- length(pos)
      table3$match[i-1] <- sum(trioloci$germline_switch[pos])
      table3$Prob[i-1] <- 1-table3$match[i-1]/table3$tol[i-1] 
    }
  }
  
  # calculate probabilities for putative Somatic SNVs
  # two loci model 
  
  out <- data.frame("SomaticID"=somaticIndex, "p_2"=NA, "p_3"=NA, "p_final"=NA)
  lst <- sort(unique(twoloci$somatic_posIndex))
  for(i in lst){
    pos <- which(twoloci$somatic_posIndex==i)
    dis <- twoloci$somatic_dis[pos]
    match <- twoloci$somatic_switch[pos]
    p2 <- weigthedP(dis=dis, match=match, table=table2)
    out$p_2[out$SomaticID==i] <- p2
  }
  
  lst <- sort(unique(trioloci$somatic_posIndex))
  for(i in lst){
    pos <- which(trioloci$somatic_posIndex==i)
    dis <- trioloci$somatic_dis[pos]
    match <- trioloci$somatic_switch[pos]
    p3 <- weigthedP(dis=dis, match=match, table=table3)
    out$p_3[out$SomaticID==i] <- p3
  }
  
  for(i in seq(1,nrow(out),1)){
    if(!is.na(out$p_2[i]) &  !is.na(out$p_3[i])){
      out$p_final[i] <- (out$p_2[i] + out$p_3[i])/2
    }
    if(!is.na(out$p_2[i]) &  is.na(out$p_3[i])){
      out$p_final[i] <- out$p_2[i]
    }
    if(is.na(out$p_2[i]) &  !is.na(out$p_3[i])){
      out$p_final[i] <- out$p_3[i]
    }
  }
  res <- list()
  res$table2 <- table2 
  res$table3 <- table3 
  res$somaticLD <- out
  return(res)
}

somaticLD <- function(mat=NULL, svm=NULL,  dir=NULL, region=NULL, min_size=50){
  
  mat <- as.data.frame(mat)
  allID <- paste0(mat$V1,mat$V2,mat$V3,mat$V4)
  posID <- paste0(svm$pos$chr,svm$pos$pos,svm$pos$ref,svm$pos$alt)
  testID <- paste0(svm$test$chr,svm$test$pos,svm$test$ref,svm$test$alt)
  mat <-mat[which(allID%in%c(posID, testID)),]
  index <- paste0(mat$V1,mat$V2,mat$V3,mat$V4)
  germlineIndex <- which(index%in%posID)
  somaticIndex <- which(index%in%testID)
  dis <- mat$V2
  mat <- mat[,c(seq(19,ncol(mat),1))]
  n_tol <-nrow(mat)
  if(n_tol > min_size){
    twoloci <- twoloci(mat=mat, germIndex=germlineIndex, somaticIndex = somaticIndex, dis=dis)
    trioloci <- trioloci(mat=mat, germIndex=germlineIndex, somaticIndex = somaticIndex, dis=dis)
    LDrefine <- calcP(twoloci = twoloci, trioloci =  trioloci, somaticIndex = somaticIndex)
    LDrefine$somaticLD$marker <-  index[LDrefine$somaticLD$SomaticID]
    
    tp <- paste0(svm$test$chr,svm$test$pos,svm$test$ref, svm$test$alt)
    svm$test$p_twoLoci <- NA
    svm$test$p_trioLoci <- NA
    svm$test$p_LDrefine <- NA
    
    for(i in seq(1,nrow(svm$test),1)){
      pos <- which(LDrefine$somaticLD$marker==tp[i])
      if(length(pos)>0){
        svm$test$p_twoLoci[i] <- LDrefine$somaticLD$p_2[pos]
        svm$test$p_trioLoci[i] <- LDrefine$somaticLD$p_3[pos]
        svm$test$p_LDrefine[i] <- LDrefine$somaticLD$p_final[pos]
      }
    }
    
    
    res <- list()
    res$svm <- svm
    
    # adjust the phasing information based on LD refinement score
    
    dt <- res$svm$test
    
    a <- dt$p_twoLoci
    b <- dt$p_trioLoci
    flag_two <- which(a>0.5)
    a[flag_two] <- (1-a[flag_two])
    flag_trio <- which(b>0.5)
    b[flag_trio] <-(1-b[flag_trio])
    
    # adjust based on their phasing information 
    dt$p_twoLoci <- a
    dt$p_trioLoci <- b
    dt$p_LDrefine <- NA
    for(i in seq(1,nrow(dt),1)){
      if(is.na(a[i])){a[i]<-10}
      if(is.na(b[i])){b[i]<-10}
      dt$p_LDrefine[i] <- (a[i]+b[i])*0.5
      if(dt$p_LDrefine[i]>1){
        dt$p_LDrefine[i] <- NA
      }
    }
    
    
    
    baf <- (dt$dep3+dt$dep4)/(dt$dep1+dt$dep2+dt$dep3+dt$dep4)
    res$out <- data.frame("chr"=dt$chr,"pos"=dt$pos,"Ref_allele"=dt$ref,
                          "Alt_allele"=dt$alt,"Depth_total"=dt$Dep,"Depth_ref"=dt$dep1+dt$dep2,
                          "Depth_alt"=dt$dep3+dt$dep4, "SVM_pos_score"=dt$POS, "LDrefine_twoLoci_score"=dt$p_twoLoci,
                          "LDrefine_trioLoci_score"=dt$p_trioLoci, "LDrefine_merged_score"=dt$p_LDrefine,
                          "BAF_alt"=baf)
    rownames(res$out) <- paste0(res$out$chr,":",res$out$pos,":", res$out$Ref_allele,":", res$out$Alt_allele)
    res$svm$test <- dt
    res$LDrefine_somatic <- res$out
    res$LDrefine_germline2 <- LDrefine$table2
    res$LDrefine_germline3 <- LDrefine$table3
    
    table2 <- LDrefine$table2
    table3 <- LDrefine$table3
    table2$model <- "TwoLoci"
    table3$model <- "TrioLoci"
    plt_dt <- rbind(table2, table3)
    plt_dt <- plt_dt[!is.na(plt_dt$tol),]
    plt_dt$bin[plt_dt$bin>5*10^5] <- 50*10^5
    
    if(nrow(plt_dt)>1){
      p <- ggplot(plt_dt, aes(x=bin, y=Prob)) + geom_point(color="cadetblue",size=6)+
        geom_smooth(color="darksalmon") + scale_x_continuous(trans='log10') +
        theme_bw() + theme(panel.border = element_blank(), panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) + xlab("Physical distance (bp)") +
        ylab("LD refinement score") +
        theme(axis.text=element_text(size=12,angle = 45, vjust = 0.5, hjust=1),
              axis.title=element_text(size=14)) + facet_wrap(~model) + ylim(0,0.65)
      pdf(file=paste0(dir,"LDrefinement_germline.", region, ".pdf"),width=8,height=4)
      print(p)
      dev.off()
    }
    else{
      print(paste0("the No.of germline SNVs in ", region, " are not enough to perform LD refinement..., but we still return results without LD refinement."))
      # quit(status = 1, save="no")
    }
    return(res)
  }
  else{
    print(paste0("the No.of germline SNVs in ", region, " are too small (<", min_size, ") to perform LD refinement..."))
    quit(status = 1, save="no")
  }
}

################################### Main function ########################################################
# column information 
# 1: chr  2:pos 3:ref 4:alt 5:dep 6:dep1 7 dep2 8 dep3 9 dep4 
# 10:genotype 11:QS 12:VDB  13:RPB  14:MQB 15:BQB 16:MQSB 17:SGB 18:MQ0F
# 19-end genotype at single cell level 

meta_colnames <- c("chr","pos","ref","alt","Dep","dep1","dep2","dep3","dep4",
                   "genotype","QS","VDB","RPB","MQB","BQB","MQSB","SGB","MQ0F")

dt_snv <- fread(mat_gz, header = FALSE)
dt_snv <- data.frame(dt_snv)
dt_snv$V10[dt_snv$V10=="nan"] <- ".|."

lst <-c()
for(i in seq(1,nrow(dt_snv),1)){
  ref_len <- nchar(dt_snv[i,3])
  alt_len <- nchar(dt_snv[i,4])
  if(ref_len==1 & alt_len==1){
    lst <-c(lst,i)
  }
}
dt_snv <- dt_snv[lst,]
rownames(dt_snv) <- paste0(dt_snv$V1,":",dt_snv$V2,":",dt_snv$V3,":",dt_snv$V4)

print(paste0(outdir,region,".cell_snv.cellID.filter.csv"))
cellName <- read.csv(file=paste0(outdir,region,".cell_snv.cellID.filter.csv"),header=T)
cellName <- cellName[,2]

colnames(dt_snv)[1:18] <- meta_colnames
colnames(dt_snv)[19:ncol(dt_snv)]<- cellName

if(file.exists(mat_gz_indel)){
  dt_indel <- fread(mat_gz_indel, header = FALSE)
  dt_indel <- data.frame(dt_indel)
  dt_indel$V10[dt_indel$V10=="nan"] <- ".|."

  #Remove duplicated indel calling
  group_counts <- as.data.frame(table(dt_indel[, c("V1", "V2", "V3", "V4")]))
  unique_groups <- group_counts[group_counts$Freq == 1, 1:4]

  unique_groups$V1 <- as.character(unique_groups$V1)
  unique_groups$V2 <- as.integer(as.character(unique_groups$V2))
  unique_groups$V3 <- as.character(unique_groups$V3)
  unique_groups$V4 <- as.character(unique_groups$V4)

  dt_indel <- merge(dt_indel, unique_groups, by = c("V1", "V2", "V3", "V4"))
  
  rownames(dt_indel) <- paste0(dt_indel$V1,":",dt_indel$V2,":",dt_indel$V3,":",dt_indel$V4)
  
  print(paste0(outdir,region,".cell_indel.cellID.filter.csv"))
  cellName_indel <- read.csv(file=paste0(outdir,region,".cell_indel.cellID.filter.csv"),header=T)
  cellName_indel <- cellName_indel[,2]
  
  colnames(dt_indel)[1:18] <- meta_colnames
  colnames(dt_indel)[19:ncol(dt_indel)] <- cellName_indel
  
  print("cellScan Indel result found")
} else {
  dt_indel <- as.data.frame(matrix(nrow = 0, ncol = 18))
  colnames(dt_indel)[1:18] <- meta_colnames
  print("cellScan Indel result NOT found")
}

for (col_name in colnames(dt_snv)) {
  if (col_name %in% colnames(dt_indel)) {
    # Convert dt_indel column to the same type as dt_snv column
    dt_indel[[col_name]] <- as(dt_indel[[col_name]], class(dt_snv[[col_name]]))
  }
}

#merge SNV and indel cellScan table
dt <- bind_rows(dt_snv, dt_indel)
dt <- dt[order(dt$chr, dt$pos, decreasing= FALSE),]

for(j in seq(11,18,1)){
  dt[,j] <- as.numeric(dt[,j])
}

meta <- dt[, meta_colnames]
mut_mat <-dt

LDrefine_somatic <- meta 
LDrefine_somatic <- as.data.frame(LDrefine_somatic)
LDrefine_somatic$dep_ref_new <-0
LDrefine_somatic$dep_alt_new <-0
LDrefine_somatic$cell_ref <-0
LDrefine_somatic$cell_alt <-0
LDrefine_somatic$cell_ref_alt <-0
for(i in seq(1, nrow(mut_mat),1)){
  N_wild <- 0 
  N_mut <- 0 
  vec <- mut_mat[i,seq(19, ncol(mut_mat),1)]
  sta <- unname(unlist(vec))
  sta <- sta[sta!="0/0"]
  if(length(sta)>1){
    sta <- colsplit(sta,"/",c("ref","alt"))
    LDrefine_somatic$dep_ref_new[i] <- sum(sta$ref) 
    LDrefine_somatic$dep_alt_new[i] <- sum(sta$alt)
    LDrefine_somatic$cell_ref[i] <- length(which(sta$ref>0 & sta$alt==0))
    LDrefine_somatic$cell_alt[i] <- length(which(sta$ref==0 & sta$alt>0)) 
    LDrefine_somatic$cell_ref_alt[i] <- length(which(sta$ref>0 & sta$alt>0)) 
  }
}

LDrefine_somatic$dep_ref_samtools <- LDrefine_somatic$dep1 + LDrefine_somatic$dep2 
LDrefine_somatic$dep_alt_samtools <- LDrefine_somatic$dep3 + LDrefine_somatic$dep4

write.csv(LDrefine_somatic, file=paste0(outdir,region,".allVariants.csv"),quote=FALSE,row.names = FALSE)
#write.csv(LDrefine_somatic, file=paste0("test",region,".allVariants.csv"),quote=FALSE,row.names = FALSE)

### for multi-allele locus, only keep the germline variants. 

pos_multiAllele <- which(LDrefine_somatic$pos%in% names(which(table(LDrefine_somatic$pos)>1)))

multiAllele <-  LDrefine_somatic[pos_multiAllele,]
biAllele_pass <- rownames(LDrefine_somatic)[!rownames(LDrefine_somatic)%in%rownames(multiAllele)]
multiAllele_pass <- rownames(multiAllele[which(multiAllele$genotype!=".|."),])
LDrefine_somatic_pass <- LDrefine_somatic[rownames(LDrefine_somatic)%in%c(biAllele_pass, multiAllele_pass ),]

rm2 <- names(which(table(LDrefine_somatic_pass[,c("pos")])>1))
LDrefine_somatic_pass  <- LDrefine_somatic_pass[!LDrefine_somatic_pass$pos%in%rm2,]

#### we remove loci showing sequencing depth discordance between samtools and motif-based searching 
cutoff <- 1000000  # this cut-off generally works well 
rm3 <- LDrefine_somatic_pass[abs(LDrefine_somatic_pass$dep_alt_new-LDrefine_somatic_pass$dep_alt_samtools)>cutoff,]
rm3 <- rownames(rm3[rm3$genotype==".|.",])
LDrefine_somatic_pass <- LDrefine_somatic_pass[!rownames(LDrefine_somatic_pass)%in%rm3,]

meta <- meta[rownames(meta)%in%rownames(LDrefine_somatic_pass),]

dt <- dt[rownames(dt)%in%rownames(LDrefine_somatic_pass), ]

meta$dep2 <- LDrefine_somatic_pass$dep1 + LDrefine_somatic_pass$dep2
meta$dep4 <- LDrefine_somatic_pass$dep3 + LDrefine_somatic_pass$dep4
meta$dep1 <- LDrefine_somatic_pass[rownames(meta),c("dep_ref_new")]
meta$dep3 <- LDrefine_somatic_pass[rownames(meta),c("dep_alt_new")]

#SVM to determine false positive readings
mutation_block <- SNV_block(summary=meta)
svm_in <- SVM_prepare(mutation_block)
svm_out <- SVM_train(label =svm_in,dir=outdir, region=region)

### phase the allele at single cell resolution 
dt_phase <- dt
colnames(dt_phase) <- paste0("V", 1:ncol(dt_phase))
for(i in seq(1, nrow(dt),1)){
  vec <- as.character(dt[i,]) 
  dt_phase[i, seq(19, ncol(dt_phase),1)] <- "0|0"
  #if(vec[10]==".|."){
  pos <- which(vec!="0/0") 
  pos <- pos[pos>18]
  pos_split <- colsplit(vec[pos],"/",c("ref","alt"))
  pos_split[pos_split>0] <- 1
  if(vec[10]==".|." | vec[10]=="0|1" | vec[10]=="1|1"){
    pos_split <- paste0(pos_split[,1],"|", pos_split[,2])
  }
  if(vec[10]=="1|0"){
    pos_split <- paste0(pos_split[,2],"|", pos_split[,1])
  }
  dt_phase[i, pos] <- pos_split
  #}
}

final <- somaticLD(mat=dt_phase, svm=svm_out, dir=outdir, region=region)

mut_mat <- dt[rownames(final$out),]
colnames(mut_mat) <-colnames(dt)

tp <- LDrefine_somatic_pass[rownames(final$LDrefine_somatic),]
final$LDrefine_somatic$Depth_ref <- tp$dep_ref_new
final$LDrefine_somatic$Depth_alt <- tp$dep_alt_new 
final$LDrefine_somatic$Depth_total <- tp$dep_ref_new + tp$dep_alt_new 
final$LDrefine_somatic$BAF_alt <- tp$dep_alt_new/(tp$dep_ref_new + tp$dep_alt_new + 1)

write.csv(final$LDrefine_somatic,   file=paste0(outdir,region,".putativeVariants.csv"),quote=FALSE,row.names = FALSE)
write.csv(final$LDrefine_germline2, file=paste0(outdir,region,".germlineTwoLoci_model.csv"),quote=FALSE, row.names = FALSE)
write.csv(final$LDrefine_germline3, file=paste0(outdir,region,".germlineTrioLoci_model.csv"),quote=FALSE, row.names = FALSE)
saveRDS(mut_mat, file=paste0(outdir,region,".variants_mat.RDS"))

#write.csv(final$LDrefine_somatic,   file=paste0("test",region,".putativeVariants.csv"),quote=FALSE,row.names = FALSE)
#write.csv(final$LDrefine_germline2, file=paste0("test",region,".germlineTwoLoci_model.csv"),quote=FALSE, row.names = FALSE)
#write.csv(final$LDrefine_germline3, file=paste0("test",region,".germlineTrioLoci_model.csv"),quote=FALSE, row.names = FALSE)
#saveRDS(mut_mat, file=paste0("test",region,".variants_mat.RDS"))