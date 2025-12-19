print.LSMfit=function(x,digits=3, ...){
    x->object
    ndim_z=ncol(object$z)
    nit=nrow(object$w)
    if(object$internal$nit==object$internal$nit0){
      summ=cbind(object$b,object$w)
      dimnames(summ)[[2]]<-c("b[i]",paste0("w_",1:ndim_z,"[i]"))
      dimnames(summ)[[1]]<-paste("item ",1:nit,sep="")
    }
    else{
      wtmp=c()
      for(s in 1:ndim_z) wtmp=cbind(wtmp,colSums(object$w[,s]*object$internal$J))
      summ=cbind(object$b,wtmp)
      dimnames(summ)[[2]]<-c("b[ic]",paste0("w_",1:ndim_z,"[i]"))
      it=paste("item ",1:object$internal$nit0,sep="")
      nms=c()
      for(i in 1:object$internal$nit0)
        nms=c(nms,paste0(it[i],paste0("_",1:(object$internal$nc[i]-1))))
      dimnames(summ)[[1]]<-nms
    }
    summ=round(summ,digits)
    cat("\nItem parameters LSM fit\n")
    cat("-------------------------\n")
    print(summ)
    cat("\n")
    cat("Log-likelihood:",object$logL,"\n")

    cat("-------------------------\n")
  }


