# Circular_data_set
Data sets treated in "Rank statistics for multivariate circular data" are available here

The R-code for evaluating the correlations proposed in this work is

#  This function evaluates estimates of the correlations \rho_+ and \rho_-,
#  of the angles \mu_+ and \mu_- and the test statistics (14) and (15) as well as
#  Mardia's independence test. Its output is list of 5 elements,
    # one, Mardia_t,  for Mardia independence test
    # two, testrhop and testrhom, for test (14) concerning rho_+ and rh0_-
    # one, testeq, for test (15)
    # and one, estim,  gives the estimates of the four parameters and of their s.e.
mardiacc<-function(x,y){
  #x is the angular variable
  x <- x%%(2*pi)
  n<-length(x)
  xr<-2*pi*rank(x)/(n+1);yr<-2*pi*rank(y)/(n+1)
  cosd<-cos(xr-yr); sind<-sin(xr-yr)
  coss<-cos(xr+yr); sins<-sin(xr+yr)
  Cnd<-mean(cosd); Snd<-mean(sind) ; Cns<-mean(coss); Sns<-mean(sins)
  marccd<-sqrt(Cnd^2+Snd^2);  marccs<-sqrt(Cns^2+Sns^2)
  termcd<-termsd<-termcs<-termss<-rep(0,n)
  for (i in (1:n)){
    termcd[i]<-(sum(sind[yr>yr[i]])-sum(sind[xr>xr[i]]))/n
    termsd[i]<-(sum(cosd[xr>xr[i]])-sum(cosd[yr>yr[i]]))/n
    termcs[i]<-(-sum(sins[yr>yr[i]])-sum(sins[xr>xr[i]]))/n
    termss[i]<-(sum(coss[xr>xr[i]])+sum(coss[yr>yr[i]]))/n
  }
  ki<-cbind(cosd+2*pi*termcd,sind+2*pi*termsd, coss+2*pi*termcs,sins+2*pi*termss)
  hatsig0<-var(ki)
  # test rho+=0
  hatsigm<-solve(hatsig0[c(1,2),c(1,2)])
  chid<-n*(Cnd^2*hatsigm[1,1]+2*Snd*Cnd*hatsigm[1,2]+Snd^2*hatsigm[2,2])
  testrhod<-matrix(c(marccd, chid, 1-pchisq(chid,df=2)),ncol=3)
  colnames(testrhod)<-c("rho+","chisq","pvalue")
  # test rho-=0
  hatsigm<-solve(hatsig0[c(3,4),c(3,4)])
  chis<-n*(Cns^2*hatsigm[1,1]+2*Sns*Cns*hatsigm[1,2]+Sns^2*hatsigm[2,2])
  testrhos<-matrix(c(marccs, chis, 1-pchisq(chis,df=2)),ncol=3)
  colnames(testrhos)<-c("rho-","chisq","pvalue")
  #test Mardi
  chim<-2*(n-1)*max(marccd^2,marccs^2)
  Mardia_t<-matrix(c(chim,1-(1-exp(-chim/2))^2),nrow=1)
  colnames(Mardia_t)<-c("stat","pvalue")
  #  cov conjointe de rho et mu
  mucs<-atan2(Sns,Cns); mucd<-atan2(Snd,Cnd)
  Delta<-matrix(0,nrow=4,ncol=4) 
  Delta[1,1]<-Cnd/marccd ; Delta[1,2]<-Snd/marccd; 
  Delta[2,1]<--Snd/marccd^2; Delta[2,2]<-Cnd/marccd^2;
  Delta[3,3]<-Cns/marccs ; Delta[3,4]<-Sns/marccs; 
  Delta[4,3]<--Sns/marccs^2; Delta[4,4]<-Cns/marccs^2;
  Varrho<-Delta%*%hatsig0%*%t(Delta)/n
  # test rho+=rho-
  testeq<-matrix(c(marccd-marccs, (marccd-marccs)/sqrt(Varrho[1,1]-2*Varrho[1,3]+Varrho[3,3])), nrow=1)
  colnames(testeq)<-c("diffrho","zobs")
  # The 4 estimators for rho and mu
  estim<-matrix(0,nrow=4,ncol=2)
  row.names(estim)<-c("rho+","mu+","rho-","mu-") ; colnames(estim)<-c("beta","s.e.")
  estim[,1]<-c(marccd,atan2(Snd,Cnd),marccs,atan2(Sns,Cns) )
  estim[,2]<-sqrt(diag(Varrho))
  resu<-list(Mardia_t=Mardia_t,testrhop= testrhod,testeq=testeq, testrhom=testrhos, estim=estim)
  resu
}
