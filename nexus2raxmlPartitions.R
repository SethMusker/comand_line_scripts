# setwd("C:/Users/Seth/Google Drive/Vincetoxicum_2022/fully_partitioned_analysis/IQTREE_results/amas_concat")

# infile<-"codons_and_noncoding_484genes_rclusterf10_amas_concat.best_scheme.nex"

args = commandArgs(trailingOnly=TRUE)

# test if there are enough arguments: if not, return an error
if(any(args=="-h") | any(args=="--help") | sum(args %in% c("-i","-o"))!=2) {
  cat("Converts character partitions in nexus format (e.g. *.best_scheme.nex from iqtree+partitionfinder) to raxml-style format.
      
      Usage:
      -i <input partitions file in nexus format>
      -o <output file name>\n")
}else{
  #alignment in
  infile<-args[which(args=="-i")+1]
  #output alignment
  outfile<-args[which(args=="-o")+1]
  
  raw_nex<-readLines(infile)
  raw_nex_list<-unname(as.list(raw_nex))
  
  is_charset<-grepl("charset",raw_nex)
  charsets<-lapply(raw_nex_list[is_charset],function(x){
    if(grepl("charset",x)){
      split1<-strsplit(x," = ")[[1]]
      setname<-strsplit(split1[1]," ")[[1]][4]
      ranges<-gsub(";","",gsub("  ",",",split1[2])) 
      paste0(setname,"=",ranges)
    }
  })
  
  model_index<-(grep("mymodels",raw_nex)+1):(grep("end;",raw_nex)-1)
  mymodels<-apply(as.matrix(raw_nex[model_index]),1,function(x){
    strsplit(trimws(x,"both"),":")[[1]][1]
  })
  
  raxml_part<-apply(cbind(mymodels,unlist(charsets)),1,function(x){
    paste0(x[1],", ",x[2])
  })
  
  # outfile<-"codons_and_noncoding_484genes_rclusterf10_amas_concat.best_scheme.raxml.partitions"
  write.table(raxml_part,
              outfile,
              quote = F,
              row.names = F,
              col.names = F,
              eol="\n")
}