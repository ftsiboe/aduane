*! quaidstools : QUAIDS/AIDS demand-system estimation toolkit
*! Author: Francis Tsiboe. Assimilated from data-raw/scripts/final_quaidstools_ft.do
*! Reuses vendored quaids backend (lquaids.mlib: _quaids__delta) and
*! Poi's postestimation hooks (quaids_estat, quaids_p) via e(cmd)="quaids".
capture program drop quaidstools
program quaidstools, eclass
	version 15.1
	syntax varlist(min=2 max=100) [if] [in] [aw fw pw iw], ///
							LNP(varlist min=2 max=100) ///
							LNEXP(varlist min=1 max=1) ///
							[ALPHA_0(real 0) THRALPHA_0(real 0.90) ///
							QUA(real 1) DEMO(varlist) STARTV(string) ///
							EXPENDO(varlist) ///
							TAUALPHA_0(real 0.80) TAUDEMO(varlist) DRAWS(real 100) SEED(real 1523) WEIGHT(varlist) ///
							RESDIR(string) DONELIST(string) UID(varlist) BOOT(real 0) STDER(string) ///
							ITERate(passthru) ///
							EPS(passthru) ///
							IFGNLSIterate(passthru) ///
							IFGNLSEPS(passthru) ///
							DELTA(passthru)  ///
							CLuster(passthru) ///
							NLS FGNLS IFGNLS COEFLegend Robust NOEQTAB NOCOEFTAB SMall NOLOg LOg]
	/*
	
	 loc varlist `Shares', 
	 loc lnp(`Price') 
	 loc lnexp(lnx) 
	 loc demo(`demo') 
	 loc taudemo(`taudemo') expendo(`expendo') /* 
			*/ qua(1) ifgnls ifgnlsiterate(250) iterate(20) eps(1e-6) ifgnlseps(1e-10) /*
			*/  resdir("$jackDr/`NAME'") draws(1000) seed(1523) weight(Weight) boot(`=`jk'-0') `INITIAL0' /*
			*/ thralpha_0(0.90) taualpha_0(0.80) uid(UID Survey District Region EaId HhId) stder(cluster ClusterVar)
	*/
	
	* Setting alpha_0 based on (Hovhannisyan and Gould, 2011; Lakkakula et al., 2016)
	qui sum `lnexp' [aw = `weight']
	if `alpha_0' == 0 loc alpha_0 = `=r(min)*`thralpha_0''

	* resdir is required in practice (est save targets it); default to a temp
	* directory when omitted and make sure it exists.
	if `"`resdir'"' == "" local resdir `"`c(tmpdir)'"'
	capture mkdir `"`resdir'"'

	loc k : word count `lnp'
	loc nexpendo : word count `expendo'
    loc ntaudemo : word count `taudemo'
	loc ndemo : word count `demo'
	loc nstartv : word count `startv'
	loc paramlist
	
	if `nstartv' > 0 mat Strtv = 1
	
	forvalue i=1/`=`k'-1'{
		if `nstartv' > 0 mat Strtv = Strtv,`startv'[1,"alpha_`i':"]
		loc paramlist `paramlist' alpha_`i'
	}
	
	forvalue i=1/`=`k'-1'{
		if `nstartv' > 0 mat Strtv = Strtv,`startv'[1,"beta_`i':"]
		loc paramlist `paramlist' beta_`i'	
	}
		
	forvalue i=1/`=`k'-1'{
			forvalue j=1/`=`k'-1'{
				if `i'<= `j' {
					if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"gamma_`i'_`j':"]
					loc paramlist `paramlist' gamma_`i'_`j'
				}
			}
	}	

	if `qua' == 1 {
		forvalue i=1/`=`k'-1'{
		if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"lambda_`i':"]
		loc paramlist `paramlist' lambda_`i'
		}    
	}

	if `ndemo' > 0{
		forvalue r=1/`=`ndemo''{
		loc z`r' : word `r' of `demo'
			forvalue i=1/`=`k'-1'{
				if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"eta_`z`r''_`i':"]
				loc paramlist `paramlist' eta_`z`r''_`i'
			}
		}
		forvalue r=1/`=`ndemo''{
			loc z`r' : word `r' of `demo'
			if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"rho_`z`r'':"]
			loc paramlist `paramlist' rho_`z`r''
		}
	}

	if `nexpendo' > 0{
	    tempvar error_x
		loc macname "error_x.ster"
		loc DONE : list macname in donelist
		if `=`DONE'' == 0{
			reg `lnexp' `expendo' `lnp' `demo' [pw = `weight']
			qui est save "`resdir'/error_x",replace
		}
		if `=`DONE'' == 1{
			qui est use "`resdir'/error_x"
		}
		capture drop error_x
		qui predict error_x, residuals

		gen `error_x' = error_x
		forvalue i=1/`=`k'-1'{
			if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"endo_x_`i':"]
			loc paramlist `paramlist' endo_x_`i'
		}
	}

	if `ntaudemo'>0{
		
		loc macname "Tauch_vars.dta"
		loc DONE : list macname in donelist
		if `=`DONE'' == 0{
			quaidstools_tauch `varlist',lnp(`lnp') lnexp(`lnexp') taudemo(`taudemo') /*
			*/ draws(`draws') seed(`seed') weight(`weight') resdir(`resdir') uid(`uid') taualpha_0(`taualpha_0') boot(`boot') 
		}
		if `=`DONE'' == 1{
			merge 1:1 PanelID Survey District Region EaId HhId Month using "`resdir'/Tauch_vars"
			keep if _merge==3
			foreach v of varlist Tauch_* {
				drop if `v'==.
			}
			*sum
			drop _merge
		}
		qui tabstat Tauch_*,save 
		loc taudemo: coln r(StatTotal) 
		loc ntaudemo : word count `taudemo'
		forvalue r=1/`=`ntaudemo''{
		loc z`r' : word `r' of `taudemo'
			forvalue i=1/`=`k'-1'{
				if `nstartv' > 0  mat Strtv = Strtv,`startv'[1,"tauch_`z`r''_`i':"]
				loc paramlist `paramlist' tauch_`z`r''_`i'
			}
		}
	}
		
	if `nstartv' > 0  mat Strtv = Strtv[1,2....]
	if `nstartv' > 0  loc INITIAL initial(Strtv)
	
	if `boot' == 0 loc STDER vce(`stder')
    if `boot' != 0 loc STDER 

	di as error "Estimate final demand systems"

	loc macname "Demand_System_nlsur.ster"
	loc DONE : list macname in donelist
	if `=`DONE'' == 0{
		nlsur quaidstools @ `varlist' [pw = `weight'], lnp(`lnp') lnexp(`lnexp') demo(`demo') expendo(`error_x') taudemo(`taudemo')  /*
		*/ nequations(`=`k'-1') param(`paramlist') paramlist(`paramlist')  alpha_0(`alpha_0') qua(`qua') resdir(`resdir') /* 
		*/  weight(`weight') `ifgnls' `ifgnlsiterate' `nolog' `iterate' `eps' `ifgnlseps' taualpha_0(`taualpha_0') `INITIAL' `STDER'
		qui est save "`resdir'/Demand_System_nlsur",replace
	}
	if `=`DONE'' == 1{
		qui est use "`resdir'/Demand_System_nlsur"
	}
	*loc resdir "$jackDr/0000"
	est replay 
	mat V_nlsur  = e(V)
	mat b_nlsur  = e(b)
	mat Sigma = e(Sigma)
	mat init  = e(init)
					
	*loc k : word count `Shares'
	*loc ndemo : word count `demo'
	*qui sum lnx
	*loc alpha_0 = `=r(min)'*0.90
		
	* scalars:
	loc nn :coleq b_nlsur
	loc newcoef ""
	qui foreach element of local nn {
	  if strpos("`element'", "tauch_") == 0 {
		loc newcoef "`newcoef' `element'"
	  }
	}
	loc nn `newcoef'
	loc newcoef ""
	qui foreach element of local nn {
	  if strpos("`element'", "endo_x") == 0 {
		loc newcoef "`newcoef' `element'"
	  }
	}
	loc nn `newcoef'
	loc nn : word count `nn'

	*sca nn = `=(`k'-1)*2 + `k'*3 + (`k'-1) + `ndemo'*(`k'-1) + `ndemo''
	mat best  = b_nlsur[1....,1..`=`nn'']
	mat Vest  = V_nlsur[1..`=`nn'',1..`=`nn'']	
			 
	mat alpha  = J(1,`k',1)
	mat beta   = J(1,`k',0)
	mat lambda = J(1,`k',0)
	mat gamma  = J(`k',`k',0)	 
	mat rho    = J(1,`ndemo',0)
	mat eta    = J(`ndemo',`k',0)		 
			
	forvalue ii=1/`=`k'-1'{	
		mat gamma[`ii',`=`k'']  = 0

		mat alpha[1,`ii']  = best[1,"alpha_`ii':"]
		mat alpha[1,`=`k'']  = `=alpha[1,`=`k''] - alpha[1,`ii']'
		
		mat beta[1,`ii']   = best[1,"beta_`ii':"]
		mat beta[1,`=`k'']   = `=beta[1,`=`k'']  - beta[1,`ii']'
		
		if `qua' == 1{
			mat lambda[1,`ii'] = best[1,"lambda_`ii':"]
			mat lambda[1,`=`k''] = `=lambda[1,`=`k''] - lambda[1,`ii']'	
		}  
		
		forvalue jj=1/`=`k'-1'{
			if `ii'<= `jj'{
				mat gamma[`ii',`jj']  = best[1,"gamma_`ii'_`jj':"]
				mat gamma[`ii',`=`k'']  = `=gamma[`ii',`=`k''] - gamma[`ii',`jj']'
			} 
			if `ii' > `jj'{
				mat gamma[`ii',`jj']  = gamma[`jj',`ii']
			} 
		}
		mat gamma[`=`k'',`ii']  = gamma[`ii',`=`k'']
		mat gamma[`=`k'',`=`k'']  = `=gamma[`=`k'',`=`k''] - gamma[`=`k'',`ii']'
	}
										
	forvalue ii=1/`=`ndemo''{
		mat eta[`ii',`=`k''] = 0
		loc z : word `ii' of `demo'
		mat rho[1,`ii']  = best[1,"rho_`z':"]
		forvalue jj=1/`=`k'-1'{
			mat eta[`ii',`jj']  = best[1,"eta_`z'_`jj':"]	
			mat eta[`ii',`=`k'']  = `=eta[`ii',`=`k''] - eta[`ii',`jj']'
		}				
	}
	
	mat bfull = 0
	forvalue ii=1/`=`k''{
		mat AA = alpha[1,`ii']
		mat colnames AA = "alpha:alpha_`ii'"
		mat bfull = bfull,AA
		mat drop AA
	}
	mat bfull = bfull[1,2....]

	forvalue ii=1/`=`k''{
		mat AA = beta[1,`ii']
		mat colnames AA = "beta:beta_`ii'"
		mat bfull = bfull,AA
		mat drop AA
	}
							
	forvalue ii=1/`=`k''{			
		forvalue jj=1/`=`k''{
		if `ii' <= `jj'{
				mat AA = gamma[`ii',`jj']
				mat colnames AA = "gamma:gamma_`ii'_`jj'"
				mat bfull = bfull,AA
				mat drop AA
			}
		}
	}
		
	if `qua' == 1 {
		forvalue ii=1/`=`k''{
			mat AA = lambda[1,`ii']
			mat colnames AA = "lambda:lambda_`ii'"
			mat bfull = bfull,AA
			mat drop AA
		}
	}
					
	forvalue ii=1/`=`ndemo''{
		loc z : word `ii' of `demo'
		forvalue jj=1/`=`k''{
			mat AA = eta[`ii',`jj']
			mat colnames AA = "eta:eta_`z'_`jj'"
			mat bfull = bfull,AA
			mat drop AA
		}				
	}
				
	forvalue ii=1/`=`ndemo''{
		loc z : word `ii' of `demo'
		mat AA = rho[1,`ii']
		mat colnames AA = "rho:rho_`z'"
		mat bfull = bfull,AA
		mat drop AA			
	}
				
	*loc ng = ngoods
	*loc ndemo = ndemos

	tempname Delta
	if `qua' == 0 loc quadratic "noquadratic"
	if `qua' == 1 loc quadratic ""
	if `qua' == 0 mat drop lambda
	#mat dir
    mata:_quaids__delta(`=`k'',"`quadratic'", `=`ndemo'', "`Delta'")	
	*di as error "********************************************************"
	mat dir
	mat Vfull = `Delta'*Vest*`Delta''	
	loc VNames :colnames bfull
	mat rownames Vfull = `VNames'
	mat colnames Vfull = `VNames'
				
	local VNames :coleq bfull
	mat coleq Vfull = `VNames'
	mat roweq Vfull = `VNames'

	*mat li bfull
	*mat li Vfull
	sca ngoods  =  `=`k''
	sca ndemos  =  `=`ndemo''
	sca N       =  e(N)
	sca N_clust =  e(N_clust)
	sca anot    =  `=`alpha_0''
	sca ll      =  e(ll)

	ereturn clear

	*matrices:
	*mat b = bfull
	*mat V = Vfull
	ereturn post bfull Vfull
	*ereturn post V     
	ereturn matrix Vest   = Vest
	ereturn matrix best   = best
	ereturn matrix V_nlsur  = V_nlsur
	ereturn matrix b_nlsur  = b_nlsur
	ereturn matrix rho    = rho
	ereturn matrix eta    = eta
	
	ereturn matrix gamma  = gamma
	ereturn matrix beta   = beta
	ereturn matrix alpha  = alpha

	if `qua' == 1 {
		ereturn matrix lambda = lambda
	}
	if `qua' == 0 {
		eret local quadratic "noquadratic"
	}
	
	*scalars:

	ereturn scalar ngoods = ngoods
	ereturn scalar anot   =  anot
	ereturn scalar ll     =  ll
	ereturn scalar N      =  N
	ereturn scalar ndemos =  ndemos

	* macros:
	loc cmd "quaids"
	loc estat_cmd "quaids_estat"
	loc predict  "quaids_p"
	loc vcer "`STDER'"
	loc clustvar "ClusterVar"
	loc vcetype "Robust"
	loc demographics "`demo'"
	loc lhs "`varlist'"
	loc lnexpenditure "`lnexp'"
	loc lnprices "`lnp'"
	loc properties "b V"
	ereturn loc cmd `cmd'
	ereturn loc estat_cmd `estat_cmd'
	ereturn loc predict  `predict'
	ereturn loc vcer `vcer'
	ereturn loc clustvar `clustvar'
	ereturn loc vcetype `vcetype'
	ereturn loc demographics `demographics'
	ereturn loc lhs `lhs'
	ereturn loc lnexpenditure `lnexpenditure'
	ereturn loc lnprices `lnprices'
	ereturn loc properties `properties'
	
	qui est save "`resdir'/Demand_System_quaids",replace
	*mat drop Strtv
end
