/*
 *  BART: Bayesian Additive Regression Trees
 *  Copyright (C) 2026 Robert McCulloch and Rodney Sparapani
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, a copy is available at
 *  https://www.R-project.org/Licenses/GPL-2
 */

RcppExport SEXP caftbart(
	SEXP _times, //col-major n X 2 times: (log D, log E)
	SEXP _delta, //col-major n X 2 integer event indicators 
	SEXP _Dtrain,//row-major training covariates for D: n X Dp
	SEXP _Etrain,//row-major training covariates for E: n X Ep
	SEXP _Dtest, //row-major testing covariates for D: np X Dp
	SEXP _Etest, //row-major testing covariates for E: np X Ep
	SEXP _Dnc,   //integer
	SEXP _Enc,   //integer
	SEXP _Dxinfo,//col-major: Dp X max(Dnc)  
	SEXP _Exinfo,//col-major: Ep X max(Enc)  
	SEXP _Dgrp,  //integer
	SEXP _Egrp,  //integer
	SEXP _rho,
	SEXP _sparse,//integer
	SEXP _theta,
	SEXP _omega,
	SEXP _a,
	SEXP _b,
	SEXP _augment,   //integer
	SEXP _ntree,     //integer
	SEXP _nd,        //integer
	SEXP _nskip,     //integer
	SEXP _keepevery, //integer
	SEXP _printevery,//integer
	SEXP _verbose,   //integer
	SEXP _power,
	SEXP _base,
	SEXP _tau,
	SEXP _lambda,
	SEXP _nu
			 )
{
  //process args
  Rcpp::IntegerMatrix delta=Rcpp::as<IntegerMatrix>(_delta);
  Rcpp::NumericMatrix 
    times=Rcpp::as<NumericMatrix>(_times),
    Dtrain=Rcpp::as<NumericMatrix>(_Dtrain),
    Etrain=Rcpp::as<NumericMatrix>(_Etrain),
    Dtest=Rcpp::as<NumericMatrix>(_Dtest),
    Etest=Rcpp::as<NumericMatrix>(_Etest),
    Dxinfo=Rcpp::as<NumericMatrix>(_Dxinfo),
    Exinfo=Rcpp::as<NumericMatrix>(_Exinfo);
  Rcpp::IntegerVector 
    Dnc=Rcpp::as<IntegerVector>(_Dnc),
    Enc=Rcpp::as<IntegerVector>(_Enc);
  Rcpp::NumericVector rho=Rcpp::as<NumericVector>(_rho);
  const int verbose=Rcpp::as<int>(_verbose), sparse=Rcpp::as<int>(_sparse), 
    augment=Rcpp::as<int>(_augment);
  const size_t n = times.ncol(), Dp=Dtrain.ncol(), Ep=Etrain.ncol(),
    np = Dtest.nrow(), nd=Rcpp::as<size_t>(_nd);
   
  const double //*Dxtrain = &Dtrain(0, 0), *Extrain = &Etrain(0, 0), 
    *Dxtest = nullptr, *Extest = nullptr;
  if(np>0) {
    *iDtest = &Dtest(0, 0);
    *iEtest = &Etest(0, 0);
  }

  /*
    size_t K;
    Rcpp::List impute(_impute);
    Rcpp::IntegerVector impute_mult, impute_miss;
    if(impute.size()==0) K=0;
    else {
    K=impute_mult.size();
    impute_mult=impute["mult"];
    impute_miss=impute["miss"];
    }
    Rcpp::IntegerVector impute_mult(_impute_mult); // integer vector of column indicators for missing covariates
    size_t K = impute_mult.size(); // number of columns to impute
    Rcpp::IntegerVector impute_miss(_impute_miss); // length n: integer vector of row indicators for missing values
    Rcpp::NumericMatrix impute_prior(_impute_prior); // n X K: matrix of prior missing imputation probability
    Rcpp::NumericVector impute_post(K); // length K: double vector of posterior missing imputation probability
    Rcpp::NumericVector impute_fhat(K); 
    double *impute_fhat_ptr = 0, *impute_Xrow_ptr = 0;
    if(K>0) impute_fhat_ptr = &impute_fhat[0];
  */
   
  const size_t m = Rcpp::as<int>(_ntree), thin = Rcpp::as<int>(_keepevery);
  const int *Dnumcut = &Dnc[0], *Enumcut = &Enc[0], 
    burn = Rcpp::as<int>(_nskip);
  const double *logD = &times(0, 0), *logE = &times(0, 1), 
    mybeta = Rcpp::as<double>(_power), alpha = Rcpp::as<double>(_base),
    tau = Rcpp::as<double>(_tau), nu = Rcpp::as<double>(_inu),
    a = Rcpp::as<double>(_a), b = Rcpp::as<double>(_b), 
    theta = Rcpp::as<double>(_theta), omega = Rcpp::as<double>(_omega), 
    Drho = rho[0], Erho=rho[1];
  Rcpp::NumericVector Dz(n), Ez(n), Dsd(n), Esd(n), Dw(n), Ew(n), 
    Dvarprob(Dp), Evarprob(Ep), lambda(_lambda);
  const bool dart=(sparse==1), aug=(augment==1);
  Rcpp::IntegerVector Dgrp(_Dgrp), Egrp(_Egrp);

  const size_t nkeep = nd/thin, printevery = Rcpp::as<int>(_printevery);
  Rcpp::IntegerMatrix Ddartcnt(nkeep, Dp), Edartcnt(nkeep, Ep);
  Rcpp::NumericMatrix Ddartprb(nkeep, Dp), Edartprb(nkeep, Ep),
    Dmutrain(nkeep, n), Dmutest(nkeep, np), 
    Emutrain(nkeep, n), Emutest(nkeep, np);
  Rcpp::NumericVector Dsdkeep(burn+nkeep), Daccept(nd+burn),
    Esdkeep(burn+nkeep), Eaccept(nd+burn);
  //Rcpp::NumericMatrix impute_draw1(nkeeptrain, n);
  //Rcpp::NumericMatrix impute_draw2(nkeeptrain, n);
  //Rcpp::NumericVector impute_draw(Rcpp::Dimension(nkeeptrain, n, K));

  //random number generator
  arn gen;

  heterbart Dmu(m);
  xinfo Dxi;
  if(Dxinfo.size()>0) {
    Dxi.resize(Dp);
    for(size_t i=0;i<Dp;i++) {
      Dxi[i].resize(Dnumcut[i]);
      for(int j=0;j<Dnumcut[i];j++) Dxi[i][j]=Dxinfo(i, j);
    }
    Dmu.setxinfo(Dxi);
  } 
  std::stringstream Dstring;  //string stream to write trees to
  Dstring.precision(10);
  Dstring << nkeep << " " << m << " " << Dp << endl;

  heterbart Emu(m);
  if(Exinfo.size()>0) {
    xinfo Exi;
    Exi.resize(Ep);
    for(size_t i=0;i<Ep;i++) {
      Exi[i].resize(Enumcut[i]);
      for(int j=0;j<Enumcut[i];j++) Exi[i][j]=Exinfo(i, j);
    }
    Emu.setxinfo(Exi);
  }
  std::stringstream Estring;  //string stream to write trees to
  Estring.precision(10);
  Estring << nkeep << " " << m << " " << Ep << endl;

  //print args

  if(verbose==1) {
    printf("Calling caftbart:\n");
    printf("n, np: %zu, %zu\n", n, np);
    printf("Dp, Ep: %zu, %zu\n", Dp, Ep);
    printf("log D1, log Dn: %lf, %lf\n", logD[0], logD[n-1]);
    printf("log E1, log En: %lf, %lf\n", logE[0], logE[n-1]);
printf("Dtrain[1, 1], Dtrain[n, Dp]: %lf, %lf\n",Dtrain(0, 0), Dtrain(Dp, n));
printf("Etrain[1, 1], Etrain[n, Ep]: %lf, %lf\n",Etrain(0, 0), Etrain(Ep, n));
    if(np) {
 printf("Dtest[1, 1], Dtest[np, Dp]: %lf, %lf\n", Dtest(0, 0), Dtest(Dp, np));
 printf("Etest[1, 1], Etest[np, Ep]: %lf, %lf\n", Etest(0, 0), Etest(Ep, np));
    }
    printf("Number of Trees: %zu\n", m);
    printf("D Cut-points: %d, ... %d\n", Dnumcut[0], Dnumcut[p-1]);
    printf("E Cut-points: %d, ... %d\n", Enumcut[0], Enumcut[p-1]);
    printf("burn, nd, thin: %d, %zu, %zu\n", burn, nd, thin);
    cout << "Prior:beta, alpha, Dtau, Etau, Dlambda, Elambda, nu:\n" 
	 << mybeta << ',' << alpha << ',' << tau[0] << ',' << tau[1] << ',' 
	 << lambda[0] << ',' << lambda[1] << ',' << nu << endl;
    /*
      if(K>0) {
      cout << "*****Missing imputation row indices:\n index 0=" << impute_miss[0] << ','
      << "index n-1=" << impute_miss[n-1] << endl;
      cout << "*****Missing imputation column indices:\n index 0=" << impute_mult[0] << ','
      << "index K-1=" << impute_mult[K-1] << endl;
    */

    cout << "DART:sparse, theta, omega, a, b, aug, Drho, Erho, Dgrp[0], Dgrp[Dp-1], Egrp[0], Egrp[Ep-1]:\n" 
	 << dart << ',' << theta << ',' << omega << ',' << a << ',' 
	 << b << ',' << aug << ',' << Drho << ',' << Erho << ',' 
	 << Dgrp[0] << ',' << Dgrp[Dp-1] << ',' << Egrp[0] << ',' << Egrp[Ep-1] 
	 << endl;
  }
  //--------------------------------------------------
  //create temporaries
  double df=n+nu, Dsigma=sqrt(lambda[0]), Esigma=sqrt(lambda[0]);
  //Rcpp::IntegerVector prevXV(p);

  for(size_t i=0; i<n; ++i) {
    Dw[i]=1.;
    Ew[i]=1.;
    Dsd[i] = Dw[i]*Dsigma; 
    Esd[i] = Ew[i]*Esigma; 
    Dz[i] = logD[i];
    Ez[i] = logE[i];
  }
  /*
    if(K>0) {
    if(impute_miss[i]==1) {
    //if(impute_miss[i]>0) {
    for(size_t j=0; j<K; j++) {
    XV(impute_mult[j], i)=0;
    prevXV[impute_mult[j]]=0;
    }
    size_t k;
    Rcpp::NumericVector impute_prob(impute_prior.row(i));
    k=gen.rcat(impute_prob); // use prior prob only
    XV(impute_mult[k], i)=1;
    prevXV[impute_mult[k]]=1;
    }
    else if(impute_miss[i]==2) 
    for(size_t j=0; j<K; j++) 
    XV(impute_mult[j], i)=prevXV[impute_mult[j]];
    }
    }
  */
  // finish setting up Dmu
  Dmu.setprior(alpha, mybeta, tau[0]);
  Dmu.setdata(Dp, n, &Dtrain(0, 0), &Dz[0], Dnumcut);
  Dmu.setdart(a, b, &Dgrp[0], aug, dart, Drho, theta, omega);
  Dmu.setpv(&Dvarprob[0]);
  if(Dxinfo.size()==0) Dxi=Dmu.getxinfo(); 
  // finish setting up Emu
  Emu.setprior(alpha, mybeta, tau[1]);
  Emu.setdata(Ep, n, &Etrain(0, 0), &Ez[0], Enumcut);
  Emu.setdart(a, b, &Egrp[0], aug, dart, Erho, theta, omega);
  Emu.setpv(&Evarprob[0]);
  if(Exinfo.size()==0) Exi=Emu.getxinfo(); 

  // dart iterations
  std::vector<double> Dvarprb(Dp, 0.), Evarprb(Ep, 0.);
  std::vector<size_t> Dvarcnt(Dp, 0),  Evarcnt(Ep, 0);
  Dvarprb=Dmu.getpv();
  Evarprb=Emu.getpv();

  if(verbose==1) {
    cout << "*****Variable selection probability Dpv[0], Dpv[Dp-1]:\n"
	 << Dvarprb[0] << ',' << Dvarprb[Dp-1] << endl;
    cout << "*****Variable selection probability Epv[0], Epv[Ep-1]:\n"
	 << Evarprb[0] << ',' << Evarprb[Ep-1] << endl;
    printf("\nMCMC\n");
  }

  //temporary storage for out of sample fit
  double* Dhattest=nullptr, Ehattest=nullptr; 
  if(np) { 
    Dhattest = new double[np]; 
    Ehattest = new double[np]; 
  }

  //--------------------------------------------------
  //mcmc
  //size_t index;
  size_t trainkept=0; //count kept train draws
  size_t testkept=0; //count kept test draws
  bool keeptest, keeptreedraw;

  time_t tp;
  const int time1 = time(&tp), total=nd+burn;

  for(int i=0; i<total; ++i) {
    if(verbose==1 && i%printevery==0) 
      printf("done %d (out of %d)\n",i,total);
    if(i==(burn/2)&&dart) {
      Dmu.startdart();
      Emu.startdart();
    }
    //draw mean function
    Dmu.draw(&Dsd[0], gen);
    Emu.draw(&Esd[0], gen);
    Daccept[i]=Dmu.getaccept();
    Eaccept[i]=Emu.getaccept();

    //draw sigma
    double Drss=0., Erss=0.;
    for(size_t k=0;k<n;k++) {
      Drss += pow((Dz[k]-Dmu.f(k))/(Dw[k]), 2.); 
      Erss += pow((Ez[k]-Emu.f(k))/(Ew[k]), 2.); 
    }
    Dsigma = sqrt((nu*lambda[0] + Drss)/gen.chi_square(df));
    Esigma = sqrt((nu*lambda[1] + Erss)/gen.chi_square(df));
    if(i<burn) {
      Dsdkeep[i]=Dsigma;
      Esdkeep[i]=Esigma;
    }

    for(size_t k=0; k<n; k++) {
      Dsd[k]=Dw[k]*Esigma;
      Esd[k]=Ew[k]*Esigma;
    }
    /*
      if(K>0) {
      for(size_t k=0; k<n; ++k) {
      if(impute_miss[k]==1) {
      //if(impute_miss[k]>0) {
      impute_Xrow_ptr=&XV(0, k);
      impute_post=impute_prior.row(k);
      for(size_t j=0; j<K; ++j) {
      for(size_t h=0; h<K; ++h) XV(impute_mult[h], k)=0;
      XV(impute_mult[j], k)=1;
      bm.predict(p, 1, impute_Xrow_ptr, &impute_fhat_ptr[j]);
      impute_post[j] *= R::dnorm(z[k], impute_fhat_ptr[j], svec[k], 0); 
      }
      for(size_t j=0; j<K; j++) { 
      XV(impute_mult[j], k)=0;
      prevXV[impute_mult[j]]=0;
      }
      size_t h;
      h=gen.rcat(impute_post); 
      XV(impute_mult[h], k)=1;
      prevXV[impute_mult[h]]=1;
      }
      else if(impute_miss[k]==2) 
      for(size_t j=0; j<K; j++) 
      XV(impute_mult[j], k)=prevXV[impute_mult[j]];
      }
      }
    */

    if(i>=burn) {
      if(nkeep && (((i-burn+1) % thin) ==0)) {
	Dsdkeep[trainkept+burn]=Dsigma;
	Esdkeep[trainkept+burn]=Esigma;
	for(size_t k=0;k<n;k++) {
	  Dmutrain(trainkept, k)=Dmu.f(k);
	  Emutrain(trainkept, k)=Emu.f(k);
	  /*
	    if(K>0) {
	    if(impute_miss[k]==1) {
	    IMPUTE_DRAW1(trcnt,k)=XV(impute_mult[0], k);
	    IMPUTE_DRAW2(trcnt,k)=XV(impute_mult[1], k);
	    } else {
	    IMPUTE_DRAW1(trcnt,k)=2;
	    IMPUTE_DRAW2(trcnt,k)=2;
	    }
	    }
	  */
	  /*
	    for(size_t j=0; j<K; ++j) {
	    impute_draw[idcnt]=XV(impute_mult[j], k);
	    idcnt+=1;
	    //impute_draw(trcnt, k, j)=XV(impute_mult[j], k);
	    }
	  */
	}
	trainkept+=1;
      }
      keeptest = nkeep && (((i-burn+1) % thin) ==0) && np;
      if(keeptest) {
	Dmu.predict(Dp, np, &Dtest(0, 0), Dhattest);
	Emu.predict(Ep, np, &Etest(0, 0), Ehattest);
	for(size_t k=0;k<np;k++) {
	  Dmutest(testkept, k)=Dhattest[k];
	  Emutest(testkept, k)=Ehattest[k];
	}
	testkept+=1;
      }
      keeptreedraw = nkeep && (((i-burn+1) % thin) ==0);
      if(keeptreedraw) {
	size_t k=(i-burn)/thin;
	for(size_t j=0;j<m;j++) {
	  Dstring << Dmu.gettree(j);
	  Estring << Emu.gettree(j);

	  Dvarcnt=Dmu.getnv();
	  Evarcnt=Emu.getnv();
	  Dvarprb=Dmu.getpv();
	  Evarprb=Emu.getpv();
	  for(size_t h=0;h<Dp;h++){
	    Ddartcnt(k,h)=Dvarcnt[h];
	    Ddartprb(k,h)=Dvarprb[h];
	  }
	  for(size_t h=0;h<Ep;h++){
	    Edartcnt(k,h)=Evarcnt[h];
	    Edartprb(k,h)=Evarprb[h];
	  }
	}
      }
    }
  }
  if(verbose==1) {
    int time2 = time(&tp);
    printf("time: %ds\n",time2-time1);
    printf("trainkept, testkept: %zu, %zu\n", trainkept, testkept);
  }
  if(Dhattest) delete[] Dhattest;
  if(Ehattest) delete[] Ehattest;

  //return list
  Rcpp::List ret;
  ret["Dsd"]=Dsdkeep;
  ret["Esd"]=Esdkeep;
  ret["Dmu.train"]=Dmutrain;
  ret["Emu.train"]=Emutrain;
  ret["Dmu.test"]=Dmutest;
  ret["Emu.test"]=Emutest;
  ret["Dcount"]=Ddartcnt;
  ret["Ecount"]=Edartcnt;
  ret["Dprob"]=Ddartprb;
  ret["Eprob"]=Edartprb;
  ret["Daccept"]=Daccept;
  ret["Eaccept"]=Eaccept;

  Rcpp::List Dcutpts(Dp), Dtrees;
  for(size_t i=0;i<Dp;++i) {
    Rcpp::NumericVector tmp(Dnumcut[i]);
    for(size_t j=0;j<Dnumcut[i];++j) tmp[j]=Dxi[i][j];
    Dcutpts[i] = tmp;
  }
  Dtrees["cutpts"] = Dcutpts;
  Dtrees["string"]=Rcpp::CharacterVector(Dstring.str());
  ret["Dtrees"] = Dtrees;

  Rcpp::List Ecutpts(Ep), Etrees;
  for(size_t i=0;i<Ep;++i) {
    size_t Enc=Exi[i].size();
    Rcpp::NumericVector tmp(Enumcut[i]);
    for(size_t j=0;j<Enumcut[i];++j) tmp[j]=Exi[i][j];
    Ecutpts[i] = tmp;
  }
  Etrees["cutpts"] = Ecutpts;
  Etrees["string"]=Rcpp::CharacterVector(Estring.str());
  ret["Etrees"] = Etrees;

  /*
    if(K>0) {
    ret["impute.draw1"]=impute_draw1;
    ret["impute.draw2"]=impute_draw2;
    }
    //if(K>0) ret["impute.mult"]=impute_draw;
    */
   
  return ret;
}
