# Run at repository root via Rscript replicate.R (R >= 4.1, survival >= 3).
library(survival)
options(digits=7)
if (!file.exists("data/colon.csv")) {
  dir.create("data",showWarnings=FALSE)
  download.file("https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv", "data/colon.csv", mode="wb")
}
raw <- read.csv("data/colon.csv")
stopifnot(nrow(raw)==1858,all(table(raw$id,raw$etype)==1))
d <- subset(raw,etype==2)
d$rx <- factor(d$rx,levels=c("Obs","Lev","Lev+5FU"))
d$L <- as.numeric(d$rx=="Lev")
d$F <- as.numeric(d$rx=="Lev+5FU")
stopifnot(nrow(d)==929, !anyDuplicated(d$id),sum(d$status)==452)
print(with(d,table(nodes,node4,useNA="ifany")))
print(with(d,table(rx,node4,status)))
tau <- 5*365.25
s <- survfit(Surv(time,status)~rx,data=d,conf.type="log-log")
print(summary(s,times=tau))
print(summary(survfit(Surv(time,status)~node4+rx,data=d,conf.type="log-log"),times=tau))
print(survdiff(Surv(time,status)~rx,data=d))
print(survdiff(Surv(time,status)~node4,data=d))
f <- coxph(Surv(time,status)~rx+node4+age+sex,data=d,x=TRUE)
g <- coxph(Surv(time,status)~rx*node4+age+sex,data=d,x=TRUE)
print(summary(f));print(summary(g))
print(anova(f,g,test="Chisq"))
print(cox.zph(f));print(cox.zph(g))
for (tr in c("rxLev","rxLev+5FU")) for (high in 0:1) {
  v <- 0*coef(g); v[tr] <- 1; v[paste0(tr,":node4")] <- high
  print(c(tr,high,exp(sum(v*coef(g))+c(0,-1,1)*qnorm(.975)*sqrt(drop(t(v)%*%vcov(g)%*%v)))))
}
a <- coxph(Surv(time,status)~L+F+age+sex+strata(node4),data=d)
b <- coxph(Surv(time,status)~L+F+age+sex+strata(node4)+L:node4+F:node4,data=d)
test <- function(a,b) pchisq(2*as.numeric(logLik(b)-logLik(a)),2,lower.tail=FALSE)
print(test(a,b))
complete <- subset(d,!is.na(nodes))
for (dat in list(complete,transform(complete,node4=as.integer(nodes>4)),subset(complete,node4==(nodes>4)))) {
  print(c(nrow(dat),test(update(f,data=dat),update(g,data=dat))))
}
abs_est <- function(dat) {
  km <- summary(survfit(Surv(time,status)~rx,data=dat),times=tau)
  c(diff=km$surv[3]-km$surv[1],var=sum(km$std.err[c(1,3)]^2))
}
lo <- abs_est(subset(d,node4==0)); hi <- abs_est(subset(d,node4==1))
est <- rbind(All=abs_est(d),Low=lo,High=hi,Difference=c(hi[1]-lo[1],hi[2]+lo[2]))
print(100*cbind(est[,1],est[,1]-qnorm(.975)*sqrt(est[,2]),est[,1]+qnorm(.975)*sqrt(est[,2])))
if(file.exists("results/cox.csv")) {
  py <- read.csv("results/cox.csv")
  stopifnot(max(abs(coef(f)-subset(py,scenario=="primary"&model=="main")$logHR))<1e-5,
            abs(test(f,g)-0.890972)<1e-5,abs(test(a,b)-.850085)<1e-5,
            max(abs(summary(s,times=tau)$surv-c(.5257,.5354,.6340)))<.0001)
  cat("Main Cox coefficients, both interaction tests and 5-year estimates agree.\n")
}
print(sessionInfo())
