## Goodness of fit of the lifetime distributions to the conductor data (writes GOF_Results.csv)
y <- c(6.545,9.289,7.543,6.956,6.492,5.459,8.120,4.706,8.687,2.997,8.591,6.129,11.038,5.381,6.958,4.288,6.522,4.137,7.459,7.495,
6.573,6.538,5.589,6.087,5.807,6.725,8.532,9.663,6.369,7.024,8.336,9.218,7.945,6.869,6.352,4.700,6.948,9.254,5.009,7.489,
7.398,6.033,10.092,7.496,4.531,7.974,8.799,7.683,7.224,7.365,6.923,5.640,5.434,7.937,6.515,6.476,6.071,10.491,5.923)
cat("n",length(y),"range",range(y),"mean",mean(y),"sd",sd(y),"dups",sum(duplicated(y)),"\n")
z<-sort(y);n<-length(y)
D<-list( # log pdf, cdf, start (from the paper)
IED=list(function(w,a,l)log(a/w^2)-a/w,function(w,a,l)exp(-a/w),6.58),
GED=list(function(w,a,l)log(a*l)-w*l+(a-1)*log1p(-exp(-w*l)),function(w,a,l)(1-exp(-l*w))^a,c(52,.64)),
ED=list(function(w,a,l)log(a)-a*w,function(w,a,l)1-exp(-a*w),.143),
WD=list(function(w,a,l)log(a*l)+(a-1)*log(w)-l*w^a,function(w,a,l)1-exp(-l*w^a),c(4.5475,.0001)),
IWD=list(function(w,a,l)log(a*l)-(l+1)*log(w)-a*w^-l,function(w,a,l)exp(-a*w^-l),c(531,3.51)),
RD=list(function(w,a,l)log(2*w*a)-a*w^2,function(w,a,l)1-exp(-a*w^2),.0195),
GRD=list(function(w,a,l)log(2*w*a*l)-l*w^2+(a-1)*log1p(-exp(-l*w^2)),function(w,a,l)(1-exp(-l*w^2))^a,c(6.4,.0486)),
GompD=list(function(w,a,l)log(l)+a*w-(l/a)*expm1(a*w),function(w,a,l)1-exp(-(l/a)*expm1(a*w)),c(.59,.006)),
LND=list(function(w,a,l)dlnorm(w,a,l,log=T),function(w,a,l)plnorm(w,a,l),c(1.915,.242)),
GamD=list(function(w,a,l)dgamma(w,a,scale=l,log=T),function(w,a,l)pgamma(w,a,scale=l),c(18.1,.386)),
IGD=list(function(w,a,l)log(a)-2*log(w)-(a/l)*expm1(l/w)+l/w,function(w,a,l)exp(-(a/l)*expm1(l/w)),c(1.2,15.2)),
IGam=list(function(w,a,l)-lgamma(a)-a*log(l)-(a+1)*log(w)-1/(w*l),function(w,a,l)pgamma(1/w,a,scale=l,lower=FALSE),c(16.3,.0093)),
NKD=list(function(w,a,l)log(2)-lgamma(a)+a*log(a/l)+(2*a-1)*log(w)-a*w^2/l,function(w,a,l)pgamma(a*w^2/l,a),c(4.83,51.3)))
res<-NULL
for(d in names(D)){o<-D[[d]];k<-length(o[[3]]);f<-function(t){p<-exp(t);v<--sum(o[[1]](y,p[1],p[2]));if(is.finite(v))v else 1e10}
 b<-list(value=1e99);for(s in list(o[[3]],o[[3]]*1.3,o[[3]]*c(.7,1.2)[1:k])){t<-log(s);for(i in 1:6){q<-if(k==1)optim(t,f,method="BFGS",control=list(reltol=1e-15)) else optim(t,f,control=list(reltol=1e-15,maxit=5000));t<-q$par};if(q$value<b$value)b<-q}
 p<-exp(b$par);l<--b$value;F<-pmin(pmax(o[[2]](z,p[1],p[2]),1e-300),1-1e-16);i<-1:n
 res<-rbind(res,data.frame(d,a=p[1],l=p[2],ll=l,AIC=-2*l+2*k,BIC=-2*l+k*log(n),AICc=-2*l+2*k+2*k*(k+1)/(n-k-1),HQI=-2*l+2*k*log(log(n)),AD=-n-mean((2*i-1)*(log(F)+log(1-rev(F)))),CVM=1/(12*n)+sum((F-(2*i-1)/(2*n))^2),KS=max(i/n-F,F-(i-1)/n)))}
options(width=160);print(res,digits=5);write.csv(res,"GOF_Results.csv",row.names=FALSE)

## ---- Contour plot of the Nakagami log-likelihood (writes Contour_plot.pdf) ---
## Contours: approximate joint confidence regions of (nu, xi), that is
## l(nu, xi) = l_max - qchisq(level, 2)/2.  The cross marks the MLE.
nu_hat <- res$a[res$d == "NKD"]; xi_hat <- res$l[res$d == "NKD"]
loglik <- function(nu, xi)
  n * (log(2) - lgamma(nu) + nu * log(nu / xi)) + (2 * nu - 1) * sum(log(y)) - nu * sum(y^2) / xi
nu_g  <- seq(1.8, 9.2, length.out = 300)
xi_g  <- seq(39, 69, length.out = 300)
z_g   <- outer(nu_g, xi_g, loglik) - loglik(nu_hat, xi_hat)
level <- c(0.50, 0.75, 0.90, 0.95, 0.99)
cols  <- c("#0b3d78", "#1a57a5", "#2a78d6", "#5f9be3", "#93bcee")   # dark = close to the MLE
pdf("Contour_plot.pdf", 5.5, 5)
par(mar = c(4, 4.2, 1, 1), mgp = c(2.6, 0.7, 0), las = 1, bty = "l", col.axis = "#333333", fg = "#777777")
contour(nu_g, xi_g, z_g, levels = -qchisq(level, 2) / 2, labels = paste0(100 * level, "%"),
        col = cols, lwd = 2, labcex = 0.8, xlab = expression(nu), ylab = expression(xi))
points(nu_hat, xi_hat, pch = 3, cex = 1.4, lwd = 2, col = "#333333")
text(nu_hat, xi_hat, "MLE", pos = 4, cex = 0.9, col = "#333333")
invisible(dev.off())

## ---- Empirical and fitted Nakagami CDFs (writes CDF_plot.pdf) ----------------
pdf("CDF_plot.pdf", 5, 5)
par(mar = c(4, 4.2, 1, 1), mgp = c(2.7, 0.7, 0), las = 1, bty = "l", col.axis = "#333333", fg = "#777777")
w <- seq(0, 13, length.out = 500)
plot(c(0, z, 13), c(0, (1:n) / n, 1), type = "s", lwd = 2, col = "#2a78d6", xlim = c(2, 12), ylim = c(0, 1),
     xlab = "Failure time (hours)", ylab = "Cumulative probability")
lines(w, pgamma(nu_hat * w^2 / xi_hat, nu_hat), lwd = 2, lty = 2, col = "#eb6834")
legend("topleft", c("Empirical CDF", "Fitted Nakagami CDF"), col = c("#2a78d6", "#eb6834"),
       lty = 1:2, lwd = 2, bty = "n", text.col = "#333333")
invisible(dev.off())
