#!/usr/bin/Rscript
args = commandArgs(trailingOnly=TRUE)

# test if there are enough arguments: if not, return an error
if(any(grepl("-h",args)) | any(grepl("--help",args)) | length(args)!=6 | sum(c(grepl("-i",args),grepl("-o",args)))!=2) {
  cat("Usage: \n -i <input fasta>\n -o <output fasta>\n EITHER\n -k <sequences to keep (comma-separated if >1)>\n OR\n -r <sequences to remove (comma-separated if >1)>\n")
}else{
  dokeep=F
  doremove=F
  #alignment in
  seqfile<-args[grep("-i",args)+1]
  #output alignment
  outfile<-args[grep("-o",args)+1]
  #sequences to keep
  # if(grepl("-k",args)) keep<-args[grep("-k",args)+1]; dokeep=TRUE
  if(any(grepl("-k",args))) {
    keep<-args[which(args=="-k")+1]
    dokeep=TRUE
    if(any(grepl(",",keep))) keep<-unlist(strsplit(keep,","))
    cat("Will keep",length(keep),"sequences.\n")
  }
  #sequences to remove
  # if(grepl("-r",args)) remove<-args[grep("-r",args)+1];doremove=TRUE
  if(any(grepl("-r",args))) {
    remove<-args[which(args=="-r")+1]
    doremove=TRUE
    if(any(grepl(",",remove))) remove<-unlist(strsplit(remove,","))
    cat("Will remove",length(remove),"sequences.\n")
    
  }
  
  #check dependency and load alignments
  if (!require(seqinr)) {install.packages("seqinr")}
  suppressPackageStartupMessages(library(seqinr))
  
  gene<-read.fasta(paste(seqfile))
  
  
  if(dokeep) {
    if(all(!keep %in% names(gene))) stop("No names specified are present in the file!")
    if(any(!keep %in% names(gene))) cat("WARNING! Some names specified are not present in the file! These are: ",
                                            keep[which(!keep %in% names(gene))],"\n")
    gene<-gene[keep]
    gene<-gene[-which(is.na(names(gene)))]
  }
  if(doremove) {
    if(all(!remove %in% names(gene))) stop("No names specified are present in the file!")
    if(any(!remove %in% names(gene))) cat("WARNING! Some names specified are not present in the file! These are: ",
                                              remove[which(!remove %in% names(gene))],"\n")
    gene<-gene[-which(names(gene)%in%remove)]
  }
  write.fasta(gene,names=names(gene),file=paste(outfile))
  
}


## testing
# test<-read.fasta(system.file("sequences/input.dat", package = "seqinr"))
# names(test)
# str(test[names(test)[c(2,4,1)]])
# str(test[-which(names(test)%in%names(test)[c(2,4,1)])])
# str(test)
