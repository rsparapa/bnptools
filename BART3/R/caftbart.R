
## BART: Bayesian Additive Regression Trees
## Copyright (C) 2026 Robert McCulloch and Rodney Sparapani
## caftbart.R

## This program is free software; you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation; either version 2 of the License, or
## (at your option) any later version.

## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.

## You should have received a copy of the GNU General Public License
## along with this program; if not, a copy is available at
## https://www.R-project.org/Licenses/GPL-2

caftbart=function(
         times, delta, D.train, E.train = D.train,
         D.test=matrix(0,0,0), E.test = D.test,
         sparse=FALSE, theta=0, omega=1, 
         a=0.5, b=1, augment=FALSE, D.rho=0, E.rho=D.rho, 
         D.grp=NULL, E.grp = D.grp,
         D.xinfo=matrix(0,0,0), E.xinfo = D.xinfo,
         usequants=FALSE, rm.const=TRUE,
         ## tree branching penalty
         power=2, base=0.95,
         ## regression function and error variance
         k=2, fmu=c(NA, NA), tau=c(NA, NA), 
         nu=3, lambda=c(NA, NA), dist='lognormal',
         ## sigest=NA, sigdf=3, sigquant=0.90,
         ## impute.mult=NULL, impute.prob=NULL, impute.miss=NULL,
         ntree=50L, numcut=100L, 
         ##ntree=c(50L, 50L), numcut=c(100L, 100L),
         ndpost=1000L, nskip=100L, keepevery=1L,
         printevery=100L, transposed=FALSE,
         probs=c(0.025, 0.975),
         mc.cores = 1L, ## mc.gbart only
         nice = 19L,    ## mc.gbart only
         seed = 99L,    ## mc.gbart only
         ## meta = FALSE,  ## mc.gbart only
         TSVS=FALSE,    ## gbart only
         verbose = 1L
         ## shards = 1L, weight=rep(NA, shards)
         )
{

    if(ncol(times) != 2) stop('times must have two columns')
    if(ncol(delta) != 2) stop('delta must have two columns')

    n = nrow(times)
    if(n != nrow(delta))
        stop('times and delta must have the some number of rows')
    delta <- matrix(as.integer(delta), n, 2)

## times: assuming column 1 is D and column 2 is E
    if(any(times[ , 1]<times[ , 2])) {
        stop("There exist impossible event times: D(col.1)<E(col.2)")
    }

    if(!transposed) {
        temp = bartModelMatrix(D.train, numcut, usequants=usequants,
                               xinfo=D.xinfo, rm.const=rm.const)
        x.train = t(temp$X)
        D.numcut = temp$numcut
        D.xinfo = temp$xinfo
        Drm.const <- temp$rm.const
        if(length(D.grp)==0) D.grp <- temp$grp
        rm(temp)
        if(matrix.equals(D.train, E.train)) {
            E.train <- x.train
            E.numcut = D.numcut
            E.xinfo = D.xinfo
            Erm.const <- Drm.const
            E.grp <- D.grp
        } else {
            temp = bartModelMatrix(E.train, numcut, usequants=usequants,
                                   xinfo=E.xinfo, rm.const=rm.const)
            E.train = t(temp$X)
            E.numcut = temp$numcut
            E.xinfo = temp$xinfo
            Erm.const <- temp$rm.const
            if(length(E.grp)==0) E.grp <- temp$grp
            rm(temp)
        }
        D.train <- x.train
        if(length(D.test)>0) {
            x.test = t(bartModelMatrix(D.test))
            np <- ncol(x.test)
            if(class(rm.const)[1]=='logical' && rm.const)
                x.test = rbind(x.test[Drm.const, ])
            if(matrix.equals(D.test, E.test)) {
                E.test <- x.test
            } else {
                E.test = t(bartModelMatrix(E.test))
                if(np != ncol(E.test))
                   stop('D.test and E.test must have the same number of rows')
                if(class(rm.const)[1]=='logical' && rm.const)
                    E.test = rbind(E.test[Erm.const, ])
            }
            D.test <- x.test
        }
    } else {
        Drm.const <- NULL
        Erm.const <- NULL
    }

    if(n!=ncol(D.train))
        stop('The number of rows in times and D.train must be identical')
    if(n!=ncol(E.train))
        stop('The number of rows in times and E.train must be identical')

    Dp = nrow(D.train)
    D.train <- matrix(as.double(D.train), Dp, n)
    Ep = nrow(E.train)
    E.train <- matrix(as.double(E.train), Ep, n)
    np = ncol(D.test)

    if(np>0) {
        if(Dp!=nrow(D.test))
        stop('The number of columns in D.train and D.test must be identical')
        if(Ep!=nrow(E.test))
        stop('The number of columns in E.train and E.test must be identical')
        D.test <- matrix(as.double(D.test), Dp, np)
        E.test <- matrix(as.double(E.test), Ep, np)
    }

    if(length(D.grp)==0) D.grp=rep(1, Dp)
    if(D.rho==0) D.rho=sum(1/D.grp)
    if(length(E.grp)==0) E.grp=rep(1, Ep)
    if(E.rho==0) E.rho=sum(1/E.grp)
    if(length(Drm.const)==0) Drm.const <- 1:Dp
    if(length(Erm.const)==0) Erm.const <- 1:Ep

    if(sparse) {
        D.varprob <- (1/D.grp)/sum(1/D.grp)
        E.varprob <- (1/E.grp)/sum(1/E.grp)
    } else {
        D.varprob <- rep(1, Dp)/Dp
        E.varprob <- rep(1, Ep)/Ep
    }

    ## check = length(impute.mult)
    ## if(check==1)
    ##     stop("The number of multinomial columns must be greater than 1\nConvert a binary into two columns")
    ## if(check>1) {
    ##     impute.flag=TRUE
    ##     if(length(impute.miss)==0) {
    ##         impute.miss=integer(n)
    ##         for(j in 1:check) {
    ##             i=impute.mult[j]
    ##             impute.miss = pmax(impute.miss, is.na(x.train[i, ]))
    ##         }
    ##     }
    ##     if(length(impute.prob)==0) {
    ##         impute.prob=double(check)
    ##         for(j in 1:check) {
    ##             i=impute.mult[j]
    ##             impute.prob[j]=sum(x.train[i, ]==1, na.rm = TRUE)
    ##         }
    ##         impute.prob=impute.prob/sum(impute.prob)
    ##         impute.prob=matrix(impute.prob,
    ##                            nrow=n, ncol=check, byrow=TRUE)
    ##     }
    ##     impute.mult=as.integer(impute.mult-1) ## convert from R index to C/C++
    ## } else {
    ##     impute.flag=FALSE
    ##     impute.mult=integer(0) ## integer vector of column indicators for missing covariates
    ##     impute.miss=integer(0) ## integer vector of row indicators for missing values
    ##     impute.prob=matrix(nrow=0, ncol=0)
    ## }

aft <- list()
for(i in 1:2) {
    df = data.frame(times = times[ , i], delta = delta[ , i])
    aft[[i]] = survreg(Surv(time=times, event=delta)~1,
                  data=df, dist=dist)
    ## deal with left-censoring later
                  ##data=subset(df, delta<2), dist=dist)

    if(is.na(fmu[i])) fmu[i]=unname(coef(aft[[i]])[1])
    
    times[ , i]=log(times[ , i])-fmu[i]

    if(is.na(lambda[i])) lambda[i] = aft[[i]]$scale^2

    if(is.na(tau[i])) tau[i]=(6*aft[[i]]$scale)/(2*k*sqrt(ntree))
        ## tau=(max(y)-min(y))/(2*k*sqrt(ntree[1]))

    aft[[i]]$defaults <- list(fmu = fmu[i], lambda = lambda[i], tau = tau[i])
}

##return(aft)

    ## k can now be re-used

    ## hot deck missing imputation
    ## must be conducted here since it would
    ## cause trouble with multi-threading on the C++ side
    ## ignore columns for multinomial imputation in training

    ## check=(np>0 && np==n)

    ## if(check)
    ##     for(i in 1:n) {
    ##         for(j in 1:p) {
    ##             check=((is.na(x.train[j, i]) &&
    ##                     is.na(x.test[j, i])) ||
    ##                    (!is.na(x.train[j, i]) &&
    ##                     !is.na(x.test[j, i]) &&
    ##                     x.train[j, i]==x.test[j, i]))
    ##             if(!check) break
    ##         }
    ##         if(!check) break
    ##     }

    ## for(i in 1:n)
    ##     for(j in 1:p)
    ##         if(impute.flag && !(j %in% impute.mult)) {
    ##             k = is.na(x.train[ , i])
    ##             if(impute.flag) k[impute.mult]=FALSE
    ##             while(is.na(x.train[j, i])) {
    ##                 h=sample.int(n, 1)
    ##                 x.train[which(k), i]=x.train[which(k), h]
    ##             }
    ##         }

    ## if(check && !impute.flag) { x.test=x.train
    ## } else if(np>0) {
    ##     for(i in 1:np)
    ##         for(j in 1:p) {
    ##             k = is.na(x.test[ , i])
    ##             while(is.na(x.test[j, i])) {
    ##                 h=sample.int(np, 1)
    ##                 x.test[which(k), i]=x.test[which(k), h]
    ##             }
    ##         }
    ## }

    ptm <- proc.time()

    ## for debugging
    ## return(list(
    ##             times = times,  # n X 2 training times (D, E)
    ##             delta = delta,  # n X 2 training event indicator 
    ##             D.train = D.train, # training covariates for D: n X Dp
    ##             E.train = E.train, # training covariates for E: n X Ep
    ##             D.test = D.test,   # testing covariates for D: np X Dp
    ##             E.test = E.test,   # testing covariates for E: np X Ep
    ##             D.numcut = as.integer(D.numcut),
    ##             E.numcut = as.integer(E.numcut),
    ##             D.xinfo = D.xinfo,
    ##             E.xinfo = E.xinfo,
    ##             D.varprob=as.double(D.varprob), 
    ##             E.varprob=as.double(E.varprob),
    ##             D.grp = as.integer(D.grp), 
    ##             E.grp = as.integer(E.grp),
    ##             rho = as.double(c(D.rho, E.rho)),
    ##             sparse = as.integer(sparse),
    ##             theta = as.double(theta),
    ##             omega = as.double(omega),
    ##             a = as.double(a),
    ##             b = as.double(b),
    ##             augment = as.integer(augment),
    ##             ntree = as.integer(ntree),
    ##             nd = as.integer(ndpost*keepevery),
    ##             nskip = as.integer(nskip),
    ##             keepevery = as.integer(keepevery),
    ##             printevery = as.integer(printevery),
    ##             verbose = as.integer(verbose),
    ##             power = as.double(power),
    ##             base = as.double(base),
    ##             ## fmu = fmu,
    ##             tau = as.double(tau),
    ##             lambda = as.double(lambda),
    ##             nu = as.double(nu)
    ##             ##impute.mult,
    ##             ##impute.miss,
    ##             ##impute.prob
    ##             ))

    res = .Call("caftbart", ## 32 args
                times,   # n X 2 times: (log D, log E)
                delta,   # n X 2 integer event indicators 
                D.train, # training covariates for D: Dp X n 
                E.train, # training covariates for E: Ep X n
                D.test,  # testing covariates for D: Dp X np
                E.test,  # testing covariates for E: Ep X np
                as.integer(D.numcut),
                as.integer(E.numcut),
                D.xinfo,  
                E.xinfo,
                as.double(D.varprob), 
                as.double(E.varprob),
                as.integer(D.grp), 
                as.integer(E.grp),
                as.double(c(D.rho, E.rho)),
                as.integer(sparse),
                as.double(theta),
                as.double(omega),
                as.double(a),
                as.double(b),
                as.integer(augment),
                as.integer(ntree),
                as.integer(ndpost*keepevery),
                as.integer(nskip),
                as.integer(keepevery),
                as.integer(printevery),
                as.integer(verbose),
                as.double(power),
                as.double(base),
                ## fmu, ## just add it on later
                as.double(tau),
                as.double(lambda),
                as.double(nu)
                ##impute.mult,
                ##impute.miss,
                ##impute.prob
                )
return(list(D = aft[[1]]$defaults, E = aft[[2]]$defaults, result = res))

    res$proc.time <- proc.time()-ptm
    dimnames(res$varcount)[[2]] = as.list(dimnames(x.train)[[1]])
    res$varcount.mean <- apply(res$varcount, 2, mean)
    dimnames(res$varprob)[[2]] = as.list(dimnames(x.train)[[1]])
    res$varprob.mean <- apply(res$varprob, 2, mean)
if(TSVS) return(res)
##    res$hostname <- hostname

    type1.sigest=(type=='wbart' && nskip>0)
    if(type1.sigest && !is.na(sigest) && !is.na(lambda) && lambda==0)
        type1.sigest=FALSE

    Y=t(matrix(y.train, nrow=n, ncol=ndpost))

    if(type=='wbart') {
        res$yhat.train.mean <- apply(res$yhat.train, 2, mean)
        res$yhat.train.lower <- apply(res$yhat.train, 2, quantile,
                                      probs=min(probs))
        res$yhat.train.upper <- apply(res$yhat.train, 2, quantile,
                                      probs=max(probs))
        res$sigest <- sigest
        if(type1.sigest) {
            res$sigma.=res$sigma[-(1:nskip)]
            SD=matrix(res$sigma., nrow=ndpost, ncol=n)
            ##CPO=1/apply(1/dnorm(Y, res$yhat.train, SD), 2, mean)
            log.pdf=dnorm(Y, res$yhat.train, SD, TRUE)
            res$sigma.mean=mean(SD[ , 1])
        } else {
            res$sigma.mean = sigest
        }
    }
    else {
        if(type=='pbart') res$prob.train = pnorm(res$yhat.train)
        else if(type=='lbart') res$prob.train = plogis(res$yhat.train)

        ##CPO=1/apply(1/dbinom(Y, 1, res$prob.train), 2, mean)
        log.pdf=dbinom(Y, 1, res$prob.train, TRUE)

        res$prob.train.mean <- apply(res$prob.train, 2, mean)
    }

    if(type1.sigest | type!='wbart') {
        min.log.pdf=t(matrix(apply(log.pdf, 2, min), nrow=n, ncol=ndpost))
        log.CPO=log(ndpost)+min.log.pdf[1, ]-
            log(apply(exp(min.log.pdf-log.pdf), 2, sum))
        res$LPML=sum(log.CPO)
        ##res$CPO=exp(log.CPO)
        ##res$LPML=sum(log(CPO))
    }

    res$offset = offset
    names(res$treedraws$cutpoints) = dimnames(x.train)[[1]]
    res$x.train = t(x.train)

    keeptestfits <- (np>0)
    ##if(length(keeptestfits)==0) keeptestfits <- (np>0)

    if(keeptestfits) {
        res$x.test = t(x.test)
        if(type=='wbart') {
            res$yhat.test.mean <- apply(res$yhat.test, 2, mean)
            res$yhat.test.lower <- apply(res$yhat.test, 2, quantile,
                                         probs=min(probs))
            res$yhat.test.upper <- apply(res$yhat.test, 2, quantile,
                                         probs=max(probs))
        }
        else {
            if(type=='pbart') res$prob.test = pnorm(res$yhat.test)
            else if(type=='lbart') res$prob.test = plogis(res$yhat.test)

            res$prob.test.mean <- apply(res$prob.test, 2, mean)
            res$prob.test.lower <- apply(res$prob.test, 2, quantile,
                                         probs=min(probs))
            res$prob.test.upper <- apply(res$prob.test, 2, quantile,
                                         probs=max(probs))
        }
    }

    ## dimnames(res$varcount)[[2]] = as.list(dimnames(x.train)[[1]])
    ## res$varcount.mean <- apply(res$varcount, 2, mean)
    ## dimnames(res$varprob)[[2]] = as.list(dimnames(x.train)[[1]])
    ## res$varprob.mean <- apply(res$varprob, 2, mean)
    if(impute.flag) res$impute.miss = impute.miss
    res$rm.const <- rm.const
    res$ndpost = ndpost
##    res$trees = trees
    res$grp = grp
    res$rho = rho
    res$chains = mc.cores
    ##if(treeinit) res$trees = trees
    attr(res, 'class') <- type

    return(res)
}
