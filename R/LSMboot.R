LSMboot=function(object, X, nboot=100, tol=NULL, ...){
  N=nrow(X)
  nit=ncol(X)
  ndim_z=ncol(object$z)
  penalty = object$internal$penalty
  if(penalty==-1) penalty=NULL
  C = object$internal$C
  if(C==0) C=NULL
  if(is.null(tol)) tol = .1
  output=matrix(,nboot,ndim_z*(N+nit)+N+length(object$b))

  b_length= ncol(object$internal$J)

  for(i in 1:nboot){
    cat("bootstrap sample: ",i,"\r")
    starts=object$as_starts
    Xb = X[sample(1:N,N,replace=TRUE),]
    Xb=Xb-matrix((apply(Xb,2,min,na.rm=TRUE)),N,nit,TRUE)

    adjust=apply(X,2,max,na.rm=TRUE)!=apply(Xb,2,max,na.rm=TRUE)
    if(any(adjust)){
      tmp=object$internal$J[adjust,,drop=FALSE]
      collect=c()
      for(j in 1:nrow(tmp)) collect=c(collect,rev(which(tmp[j,]==1))[1])
      starts$b0=starts$b0[-collect]
    }

    result = LSMfit(Xb, ndim_z,penalty=penalty,C=C,starts=starts,silent=TRUE,tol=tol)
    if(any(adjust)){
      b_tmp=result$b
      b_tmp2=rep(NA,b_length)
      b_tmp2[-collect]=b_tmp
    } else b_tmp2=result$b

    output[i,]=c(result$w,result$z,b_tmp2,result$theta)
  }
  se_vec=apply(output,2,stats::sd)
  se_w=matrix(se_vec[1:(ndim_z*nit)],nit,ndim_z)
  se_b=matrix(se_vec[(ndim_z*nit+ndim_z*N+1):(ndim_z*nit+ndim_z*N+length(object$b))],length(object$b),1)



  return(list(se_w=se_w,se_b=se_b,output=output))
}
