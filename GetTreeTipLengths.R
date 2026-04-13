# get tip lengths (http://blog.phytools.org/2013/10/finding-edge-lengths-of-all-terminal.html)
getTipLengths<-function(tree){
  require(ape)
  setNames(tree$edge.length[sapply(1:length(tree$tip.label),function(x,y)which(y==x),y=tree$edge[,2])],tree$tip.label)
}