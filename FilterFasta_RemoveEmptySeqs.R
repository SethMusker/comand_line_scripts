#!/Rscript
myhelp<-"Usage:\n
      -a <input fasta alignment> \n
      -o <output fasta> \n
      -f <force overwrite? 0=no, 1=yes; default = 0>\n"
arguments = commandArgs(trailingOnly=TRUE)
print(arguments)
if(any(grepl("-h",arguments) | grepl("--help",arguments))) {
  cat(myhelp)
  q()
}
# test if there are enough correct arguments: if not, return an error
if (!all(c("-a","-o") %in% arguments)) {
  stop("These two arguments must be supplied: \n\t -a <input fasta alignment> -o <output fasta>" , call.=FALSE)
} 

#alignment in
seqfile<-arguments[which(arguments=="-a")+1]
#output alignment
outfile<-arguments[which(arguments=="-o")+1]
#force overwrite alignment?
if(any(grepl("-f",arguments) | grepl("--force",arguments))){
  arguments[which(arguments=="--force")]<-"-f"
  overwrite<-arguments[which(arguments=="-f")+1]
  if(overwrite=="1"){
    cat("Will try to overwrite output file ",outfile,".\n")
  }
}else{
  overwrite<-"0"
}

# Sequences with less than than this many non-gap sites will be removed
if(any(grepl("-m",arguments) | grepl("--min_n_sites_per_seq",arguments))){
  arguments[which(arguments=="--min_n_sites_per_seq")]<-"-m"
  MNPS<-as.numeric(arguments[which(arguments=="-m")+1])
}else{
  MNPS<-10
}

# Sites with this many non-gap sites will be removed
if(any(grepl("-p",arguments) | grepl("--min_prop_seqs_per_site",arguments))){
  arguments[which(arguments=="--min_prop_seqs_per_site")]<-"-p"
  MPPS<-as.numeric(arguments[which(arguments=="-p")+1])
}else{
  MPPS<-0.05
}


if(!file.exists(seqfile)) stop("File doesn't exist!")
if(file.exists(outfile) & overwrite=="0") stop("WARNING: Output file exists. Use -f 1 to force.")

require(seqinr)

######################
## Define functions ##
######################
# countGaps<-function(x) sum(x=="-")
# countNonGaps<-function(x) sum(x!="-")
countNonGaps<-function(x) sum(!x %in% c("-","N","n"))
exceedsNumNonGap<-function(x,num_nonGap) countNonGaps(x)>num_nonGap
exceedsPropNonGap<-function(x,prop_nonGap) (countNonGaps(x)/length(x))>prop_nonGap
getFastaWidth<-function(fa) unique(unlist(lapply(fa,length)))

trimFasta<-function(fa,min_n_sites_per_seq=10,min_prop_seqs_per_site=0.05){
  # iteratively trims until there are
  ## 1. no empty sequences AND
  ## 2. no effectively empty sites (i.e., less than 3 sequences with data at the site)
  fa_width<-getFastaWidth(fa)
  condition <- TRUE
  iter<-0
  while(condition==TRUE){
    iter<-iter+1
    cat("Trimming iteration\t",iter,"\n")
    # Find gappy sequences
    is_empty_seq<-!unlist(lapply(fa,exceedsNumNonGap,num_nonGap=min_n_sites_per_seq))
    if(any(is_empty_seq)){
      cat(sum(is_empty_seq),"out of",length(fa),"SEQUENCES have <",min_n_sites_per_seq,"sites with data (not N, not gap). Removing them.\n")
      cat("Sequences removed:",names(fa)[is_empty_seq],sep = "\n")
      fa<-fa[!is_empty_seq] 
    } else{
      cat("No empty sequences found in this iteration.\n")
    }
    # Find gappy sites
    # is_effectively_empty_site<-!apply(do.call(rbind,fa),2,exceedsNumNonGap,num_nonGap=2)
    is_effectively_empty_site<-!apply(do.call(rbind,fa),2,exceedsPropNonGap,prop_nonGap=min_prop_seqs_per_site)
    # print(is_effectively_empty_site)
    if(any(is_effectively_empty_site)){
      cat(sum(is_effectively_empty_site),"out of",fa_width,"SITES are effectively empty (i.e., have <",min_prop_seqs_per_site*100,"% sequences with data). Removing them.\n")
      fa<-lapply(fa,function(x)x[-which(is_effectively_empty_site)]) 
    } else{
      cat("No missing sites! Done trimming.\n")
      condition <- FALSE
    }
  }
  fa
}

#####################
### Do operations ###
#####################
fa_in<-read.fasta(seqfile)
fa_width<-getFastaWidth(fa_in)
if(length(fa_width)>1) stop("Sequences don't all have the same length. Are you sure this is an aligned fasta?")

out<-trimFasta(fa_in,min_n_sites_per_seq=MNPS,min_prop_seqs_per_site = MPPS)

write.fasta(lapply(out,toupper),file.out = outfile,names=names(out))
cat("Wrote ",length(out),"sequences to",outfile,"which now has",getFastaWidth(out),"sites.\n\n")


