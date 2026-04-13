myhelp<-"Usage:
      ***Required***
      -a <input fasta alignment> 
      -o <output file prefix (files will be written to [prefix].codon1.fasta etc.)> \n
      ***Optional***
      -f | --force <force write even if alignment length is not a multiple of 3? 0=no, 1=yes; default = 0>\n"
arguments = commandArgs(trailingOnly=TRUE)
# print(arguments)
if(any(grepl("-h",arguments) | grepl("--help",arguments))) {
  cat(myhelp)
  q()
}
# test if there are enough correct arguments: if not, return an error
if (!all(c("-a","-o") %in% arguments)) {
  stop("These two arguments must be supplied: \n\t -a <input fasta alignment> -o <output fasta>" , call.=FALSE)
} 

suppressMessages(suppressPackageStartupMessages(library(seqinr)))

isMultipleOf3<-function(vec){length(vec)%%3==0}

getCondonsFromSequence<-function(sequence,force=F){
  if(!force & !isMultipleOf3(sequence)) stop("Sequence isn't a multiple of 3 :/")
  mult3<-ifelse(isMultipleOf3(sequence),0,1) 
  c1<-sequence[seq(1, length(sequence), 3)]
  c2<-sequence[seq(2, length(sequence), 3)]
  c3<-sequence[seq(3, length(sequence), 3)]
  return(list(codon_1=c1,codon_2=c2,codon_3=c3,MultipleOf3=mult3))
}

getCodonsFromAlignment<-function(alignment,force=F){
  codon_list=list()
  i=0
  m3=0
  for(seq in alignment$nam){
    i=i+1
    seq_temp<-seqinr::s2c(alignment$seq[[i]])
    codon_list[[seq]]<-getCondonsFromSequence(seq_temp,force)
    m3=m3+codon_list[[seq]]$MultipleOf3
  }
  if(force & m3>0) warning("Sequence isn't a multiple of 3. Generating codons anyway because force=TRUE.")
  # print(summary(warnings()))
  return(codon_list)
}

writeCodons<-function(codon_list,file_prefix){
  codon_1<-lapply(codon_list,function(x)x$codon_1)
  write.fasta(codon_1,names(codon_1),paste0(file_prefix,".codon1.fa"))
  codon_2<-lapply(codon_list,function(x)x$codon_2)
  write.fasta(codon_2,names(codon_2),paste0(file_prefix,".codon2.fa"))
  codon_3<-lapply(codon_list,function(x)x$codon_3)
  write.fasta(codon_3,names(codon_3),paste0(file_prefix,".codon3.fa"))
}

#alignment in
seqfile<-arguments[which(arguments=="-a")+1]
#output alignment
outfile<-arguments[which(arguments=="-o")+1]
#force?
force_notMult3<-F
if(any(grepl("-f",arguments) | grepl("--force",arguments))){
  arguments[which(arguments=="--force")]<-"-f"
  force_notMult3<-arguments[which(arguments=="-f")+1]
  if(force_notMult3=="1"){
    force_notMult3<-T
  }
}

writeCodons(codon_list=getCodonsFromAlignment(
  read.alignment(seqfile,format="fasta"),force=force_notMult3),
  file_prefix = outfile)


## Testing ##
# data("fasta")
# 
# fasta
# names(fasta$seq)
# 
# a<-seqinr::s2c(fasta$seq[[1]])
# isMultipleOf3(a)
# getCondonsFromSequence(a)
# codon_1=lapply(getCodonsFromAlignment(fasta),function(x)x$codon_1)
# names(codon_1)
# # 
# setwd("C:/Users/Seth/Google Drive/Bayreuth stuff/comand_line_scripts/test")
# g<-read.alignment("g.fa",format="fasta")
# 
# writeCodons(getCodonsFromAlignment(g),file_prefix = "g")
# x<-getCodonsFromAlignment(g,force = T)
# 
# writeCodons(getCodonsFromAlignment(g,force = T),file_prefix = "g")




