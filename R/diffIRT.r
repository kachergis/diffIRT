 ########################################################################################
 #  diffIRT.R
 #
 #
 #  Created by Dylan Molenaar at the University of Amsterdam.
 #  Copyright 2013 Dylan Molenaar.
 #
 #  This file is part of the diffIRT package for R.
 #
 #  The diffIRT package is free software: you can redistribute it and/or modify
 #  it under the terms of the GNU General Public License as published by
 #  the Free Software Foundation, either version 2 of the License, or
 #  (at your option) any later version.
 #
 #  This program is distributed in the hope that it will be useful,
 #  but WITHOUT ANY WARRANTY; without even the implied warranty of
 #  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 #  GNU General Public License for more details.
 #
 #  You should have received a copy of the GNU General Public License
 #  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 #
 ########################################################################################
 
diffIRT=function(rt, x, model="D", constrain=NULL,start=NULL, se=FALSE, control=list()){
  x=as.matrix(x)
  rt=as.matrix(rt)
  if(sum((dim(rt)==dim(x))*1)!=2)
    stop("The matrix of response times should be of same size as the matrix of responses\n")
  if(any(!is.na(x) & x!=0 & x!=1))
    stop("Responses in 'x' should be coded 0 (incorrect) or 1 (correct), with NA for missing.\n")
  if(any(!is.na(rt) & rt<=0))
    stop("Response times in 'rt' should be positive (use NA for missing).\n")
  allmiss=which(rowSums(!is.na(rt) & !is.na(x))==0)
  if(length(allmiss)>0)
    stop("Subject(s) ",paste(allmiss,collapse=", ")," have no observed responses on any item; remove them before fitting.\n")
  noitem=which(colSums(!is.na(rt) & !is.na(x))==0)
  if(length(noitem)>0)
    stop("Item(s) ",paste(noitem,collapse=", ")," have no observed responses; remove them before fitting.\n")
  N=nrow(rt)
  nit=ncol(rt)
  if(toupper(model)!="D" & toupper(model)!="Q" )
      stop("The 'model' argument should be either 'D' for the D-diffusion IRT model or 'Q' for the Q-diffusion IRT model.")
   if(!is.null(start)){ 
     if(length(start)!=(3*nit+2))
      stop("If you provide starting values, this vector should be of length 3 x [number of items] + 2.\n")
     if(sum(1*na.omit(start[1:nit])>0)<length(na.omit(start[1:nit])))
      stop("Starting values for 'a[i]' should be strictly positive")
     if(sum(1*na.omit(start[(nit+1):(2*nit)])>0)<length(na.omit(start[(nit+1):(2*nit)])) & model=="Q")
      stop("Starting values for 'v[i]' should be strictly positive")
     if(sum(1*na.omit(start[(2*nit+1):(3*nit)])>0)<length(na.omit(start[(2*nit+1):(3*nit)])))
      stop("Starting values for 'Ter[i]' should be strictly positive")
     if(sum(1*na.omit(start[(3*nit+1):(3*nit+2)])>=0)<length(na.omit(start[(3*nit+1):(3*nit+2)])))
      stop("Starting values for 'omega[gamma]' and 'omega[theta]' should be positive")
  }
    if(!is.logical(se)) stop("the 'se' argument should be of type logical")
    
    if(is.character(constrain)){
      if(tolower(constrain)=="ai.equal") constrain=c(rep(1,nit),2:(nit+1),(nit+2):(2*nit+1),(2*nit+2),(2*nit+3))
      if(tolower(constrain[1])=="vi.equal") constrain=c(1:nit,rep(nit+1,nit),(nit+2):(2*nit+1),(2*nit+2),(2*nit+3))
      if(tolower(constrain[1])=="ter.equal") constrain=c(1:nit,(nit+1):(2*nit),rep(2*nit+1,nit),(2*nit+2),(2*nit+3))  
      if(tolower(constrain[1])=="scale.equal") constrain=c(1:nit,(nit+1):(2*nit),(2*nit+1):(3*nit),(3*nit+1),(3*nit+1))     
    }
  if(!is.null(constrain)){
    if(length(constrain)!=3*nit+2)
      stop("Your vector of constraints should be of length 3 x [number of items] + 2.\n")
    if(length(which(constrain==0))!=0){
      if(is.null(start))
        stop("When you provide fixed parameters in 'constrain', you should provide their values at the corresponding elements in 'start'")
      if(length(intersect(which(constrain==0), which(!is.na(start))))!=length(which(constrain==0)))
        stop("When you provide fixed parameters in 'constrain', you should provide their values at the corresponding elements in 'start'")
    }
    if(min(constrain[constrain!=0])!= 1)
       stop("Parameter numbering in 'constrain' should start with '1'")
    if(length(intersect(unique(constrain[constrain!=0]),1:max(constrain)))!= max(constrain))
        stop("Parameter numbering in 'constrain' is not valid. See 'help' for examples on parameter numbering")
    }
   if(toupper(model)=="Q") model=2  else model=1
   
   if(is.null(constrain)) constrain=1:(3*nit+2)
   s0=get.start(rt,x,constrain,start,model)
  if(!is.null(start)){
    start[c(1:nit,(2*nit+1):(3*nit+2))]=log(start[c(1:nit,(2*nit+1):(3*nit+2))])
    if(model==2) start[(nit+1):(2*nit)]=log(start[(nit+1):(2*nit)])
    s0[!is.na(start)]=start[!is.na(start)]
  }
  s0[c(3*nit+1,3*nit+2)]= start[c(3*nit+1,3*nit+2)]=s0[c(3*nit+1,3*nit+2)]*2
  if(!is.na(start[3*nit+1])) if(exp(start[3*nit+1])==0) start[3*nit+1]=-746
  if(!is.na(start[3*nit+2])) if(exp(start[3*nit+2])==0) start[3*nit+2]=-746
  
  npars=length(unique(constrain[constrain!=0]))
  # free parameter q is the one labelled q in 'constrain' (labels need not appear in order);
  # take its starting value from the first parameter that carries that label
  s0=s0[match(1:npars,constrain)]
  pars=s0
  
  con=list(nq=c(7),method="BFGS",eps=1e-6,delta=1e-7,grad="analytic",restart=5,adaptive=TRUE,adapttol=.01,maxadapt=10,diagnostic=FALSE,trace=0,fnscale=1,parscale=rep(1,npars),maxit=1999,reltol=sqrt(.Machine$double.eps),threads=NULL)
  con[names(control)]=control
  if(!is.null(con$threads)){ oldThreads=setThreads(con$threads); on.exit(setThreads(oldThreads),add=TRUE) }
  if(length(con$nq)==0)
    stop("Invalid number of quadrature points provided")
  # eps <= 0 makes the number of series terms infinite (the C code would loop without end)
  if(!is.numeric(con$eps) || length(con$eps)!=1 || !is.finite(con$eps) || con$eps<=0 || con$eps>=1)
    stop("control$eps should be a single number between 0 and 1 (default 1e-6).")
  
  rt[is.na(rt)]=-999
  rt[is.na(x)]=-999
  x[is.na(x)]=-999
  message("Fitting ", if(model==1) "the D-diffusion IRT model." else "the Q-diffusion IRT model.", " Please wait . . .")
  
  hist=matrix(,length(con$nq)+1,npars+4)
  hist[1,1:(npars)]=pars
  sel=match(1:npars,constrain)
  if(model==1){ nms=c(paste(paste("a*[",1:nit,sep=""),"]",sep=""),
    paste(paste("v[",1:nit,sep=""),"]",sep=""),
    paste(paste("ter*[",1:nit,sep=""),"]",sep=""),"omega2A*","omega2V*")
    nms=c(nms[sel],"LL","converg","func","gradient")
  }
  if(model==2){ nms=c(paste(paste("a*[",1:nit,sep=""),"]",sep=""),
    paste(paste("v*[",1:nit,sep=""),"]",sep=""),
    paste(paste("ter*[",1:nit,sep=""),"]",sep=""),"omega2A*","omega2V*")
    nms=c(nms[sel],"LL","converg","func","gradient")
  }
  colnames(hist)=nms
  rownames(hist)=c("start",paste("nq",con$nq,sep=""))
    
  aq=NULL
  for(i in 1:length(con$nq)){
    nq=con$nq[i]
    gauss.quad(nq,kind="hermite")->Quad
    Quad$weights/sqrt(pi)->W
    Quad$nodes*sqrt(2)->A
    hess=FALSE
    if(i==length(con$nq) & isTRUE(se)) hess=TRUE
    fit1=function(p) optim(p,fn=likelihood,gr=deriv,rt=rt,x=x,N=N,nit=nit,model=model,A=A,W=W,nq=nq,eps=con$eps,delta=con$delta,start=start,constrain=constrain,grad=con$grad,aq=aq,method=con$method,
        control=list(trace=con$trace,fnscale=con$fnscale,parscale=con$parscale,maxit=con$maxit,reltol=con$reltol))
    # BFGS can drift along a valley until a parameter is far out on the log scale (e.g. a
    # variance -> 0 or an item drift -> 0). There its gradient vanishes, so optim stops
    # early and reports convergence. Restart with such parameters reset to their starting
    # values, and keep the restart only if it fits better.
    rescue=function(res,f){
      for(r in 1:2){
        far=which(abs(res$par-hist[1,1:npars])>con$restart)
        if(length(far)==0 | res$convergence!=0) break
        p2=res$par; p2[far]=hist[1,far]
        aq0=aq
        res2=f(p2)
        res2$counts=res2$counts+res$counts
        if(res2$convergence!=0 | res2$value>=res$value-1e-6){ aq<<-aq0; break }
        message("Restarted the optimizer after parameter(s) ",paste(nms[far],collapse=", ")," drifted far from their starting values; -2LL improved by ",
            round(res$value-res2$value,3))
        res=res2
      }
      res
    }
    if(con$adaptive){
      # Adaptive Gauss-Hermite quadrature: each subject's grid is centred and scaled on
      # their posterior for log boundary and drift. The grid is held fixed while optim
      # runs, then re-centred at the new estimates; repeat until -2LL settles.
      moments=function(p) aqMoments(p,rt=rt,x=x,N=N,nit=nit,model=model,A=A,W=W,nq=nq,eps=con$eps,start=start,constrain=constrain,aq=aq)
      adapt=function(p){
        cnt=c(0,0); prev=NA
        for(cyc in 1:con$maxadapt){
          for(k in 1:2) aq<<-moments(p)   # moments on the previous grid are approximate: re-centre twice
          r=fit1(p); cnt=cnt+r$counts
          if(r$convergence!=0) break
          p=r$par
          if(!is.na(prev) && abs(r$value-prev)<con$adapttol) break
          prev=r$value
        }
        r$counts=cnt; r
      }
      # Start with a (cheap) non-adaptive fit, including its restart check, so the first
      # adaptive grids are centred near the answer. Grids centred on a collapsed variance
      # are capped at that variance and cannot recover from it, so a restart rebuilds them.
      fit=function(p){
        aq<<-NULL
        r=rescue(fit1(p),fit1)
        if(r$convergence!=0) return(r)
        r2=adapt(r$par); r2$counts=r2$counts+r$counts; r2
      }
      res=if(is.null(aq)) fit(pars) else adapt(pars)   # later nq stages reuse the grids
      res=rescue(res,fit)
    } else res=rescue(fit1(pars),fit1)
    if(res$convergence!=0) stop("Convergence problems. Optim error code: ",res$convergence,"\n")
    else pars=res$par
    if(hess) res$hessian=optimHess(pars,likelihood,deriv,rt=rt,x=x,N=N,nit=nit,model=model,A=A,W=W,nq=nq,eps=con$eps,delta=con$delta,
        start=start,constrain=constrain,grad=con$grad,aq=aq,control=list(fnscale=con$fnscale,parscale=con$parscale))
    hist[i+1,1:npars]=pars
    hist[i+1,npars+1]=res$value
    hist[i+1,npars+2]=res$convergence
    hist[i+1,npars+3]=res$counts[1]
    hist[i+1,npars+4]=res$counts[2]
  }

  subjlogLik=calcSubjLL(pars,rt=rt,x=x,N=N,nit=nit,model=model,A=A,W=W,nq=nq,eps=con$eps,delta=con$delta,start=start,constrain=constrain,aq=aq)
  if(con$diagnostic){ 
    derivs=deriv(pars,rt=rt,x=x,N=N,nit=nit,model=model,A=A,W=W,nq=nq,eps=con$eps,delta=con$delta,start=start,constrain=constrain,grad=con$grad,aq=aq)
    cat("\nvector of first-order derivatives at parameter estimates:\n")
    print(derivs)
  } else derivs=NULL
  # zero likelihood at every node; reported as 1e-300 in subjLL, as in earlier versions
  nr_fail=sum(!is.finite(subjlogLik))
  subjLL=ifelse(is.finite(subjlogLik),exp(subjlogLik),1e-300)
  if(nr_fail!=0) warning("For ",nr_fail," subjects, the likelihood is numerically intractable. This may have resulted in an unstable solution, ",
    "and likelihood ratio tests cannot be trusted. Consider different starting values, or check the data.",call.=FALSE)
  par=rep(999,3*nit+2)
  par[constrain!=0]=pars[constrain]
  par[constrain==0]=start[constrain==0]
  par.log=par
  par[c(1:nit,(2*nit+1):(3*nit+2))]=exp(par[c(1:nit,(2*nit+1):(3*nit+2))])
  if(model==2) par[(nit+1):(2*nit)]=exp(par.log[(nit+1):(2*nit)])
  par[c(3*nit+1,3*nit+2)]=sqrt(par[c(3*nit+1,3*nit+2)])
  if(se){
    # hessian is of -2LL, so the covariance of the free (internal-scale) parameters is solve(.5*H).
    var.log=diag(solve(.5*res$hessian))
    hessian=res$hessian
    # Delta method, d(reported)/d(internal) for each parameter: a, Ter (and v in the Q model)
    # are exp(internal); omega = exp(internal/2), with internal = log(omega^2).
    # var.log is indexed by free parameter, so look up one full-vector index per free parameter.
    jac=rep(1,3*nit+2)
    jac[c(1:nit,(2*nit+1):(3*nit))]=par[c(1:nit,(2*nit+1):(3*nit))]
    if(model==2) jac[(nit+1):(2*nit)]=par[(nit+1):(2*nit)]
    jac[c(3*nit+1,3*nit+2)]=par[c(3*nit+1,3*nit+2)]/2
    var=jac[match(1:npars,constrain)]^2*var.log
    std.err=rep(-999,3*nit+2)
    std.err[constrain!=0]=sqrt(var[constrain[constrain!=0]])
  } else { 
        std.err=NULL
        hessian=NULL
        }
  
  AIC=2*npars+res$value
  BIC=res$value+npars*log(N)
  sBIC=res$value+npars*log((N+2)/24)
  DIC=res$value+npars*log((N+2)/(2*pi))
  rt[rt==-999]=NA
  x[x==-999]=NA
  diffRES=list(model=model,N=N,nit=nit,rt=rt,score=x,start.val=s0,par=par,par.log=par.log,se=se,
  std.err=std.err,hessian=hessian,totLL=res$value, npars=npars,AIC=AIC,BIC=BIC,sBIC=sBIC,DIC=DIC,subjLL=subjLL,subjlogLik=subjlogLik,hist=hist,
  nq=nq,aq=aq,conv=res$convergence,nr_fail=nr_fail,gradient=derivs,constrain=constrain,control=con,W=W, A=A)
  class(diffRES)<-"diffIRT"
  return(diffRES)
}

