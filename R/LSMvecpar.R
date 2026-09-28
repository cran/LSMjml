LSMvecpar=function(object){
  
  out=vec_par(object$internal$theta,
            object$internal$b,
            object$internal$z,
            object$internal$w,
            object$internal$ndim_z,
            object$internal$penalty,
            object$internal$C,
            object$internal$X,
            object$internal$U,
            object$internal$N,
            object$internal$nit)
  return(out)
}