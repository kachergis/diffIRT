# CRAN policy allows examples, tests and vignettes to use at most two cores. R CMD check
# --as-cran sets _R_CHECK_LIMIT_CORES_; when it is set, start with at most 2 OpenMP threads
# (control$threads can still ask for more). Outside checks the OpenMP default is unchanged.
.onLoad=function(libname,pkgname){
  lim=Sys.getenv("_R_CHECK_LIMIT_CORES_","")
  if(nzchar(lim) && !identical(tolower(lim),"false")){
    n=setThreads(NULL)
    if(n>2) setThreads(2)
  }
  invisible()
}
