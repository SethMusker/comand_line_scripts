args = commandArgs(trailingOnly=TRUE)

# test if there is at least one argument: if not, return an error
if (length(args)!=4) {
  stop("Four arguments must be supplied in this order: <input tree(s) file> <which branch support you want (1,2,3,...)> <support separator (e.g., "/")> <output file name>", call.=FALSE)
} 

require(ape)
print(args)
relabel_nodes<-function(tree,which,sep){
  nlabs<-tree$node.label
  nlabs_new<-sapply(strsplit(nlabs,sep),function(x)x[which])
  nlabs_new[is.na(nlabs_new)]<-""
  out<-tree
  out$node.label<-nlabs_new
  out
}

tree<-read.tree(args[1])
wh<-as.numeric(args[2])
sep<-args[3]

trees_out<-lapply(tree,relabel_nodes,which=wh,sep=sep)
class(trees_out)<-"multiPhylo"

trees_fname<-args[4]
write.tree(trees_out,
           trees_fname)
