*! version 0.7.1 28dec2026
*! Zehra Yalniz; Prof. Dr. Figen Buyukakin; Sinan Bedir
*! Release candidate: generic, episode-based structural marginal choice estimator.
program define xtatlas, eclass sortpreserve
    version 16.0
    if replay() {
        if "`e(cmd)'"!="xtatlas" error 301
        syntax [, Level(cilevel)]
        ereturn display, level(`level')
        exit
    }
    syntax varname(numeric) [if] [in], PANEL(varname numeric) EPISODE(varname numeric) ///
        TIME(varname numeric) PAIR(varname numeric) OPPONENT(varname numeric) ///
        REGIME(varname numeric) PAYOFFS(varlist numeric min=2 max=2) ///
        OPPORTUNITY(varname numeric) CLUSTER(varname numeric) ///
        [ GENerate(name) BELief(name) Level(cilevel) ]
    local y `varlist'
    local dc : word 1 of `payoffs'
    local dd : word 2 of `payoffs'
    if "`generate'"!="" confirm new variable `generate'
    if "`belief'"!="" confirm new variable `belief'
    if "`generate'"!="" & "`generate'"=="`belief'" {
        di as error "generate() and belief() must name different new variables"
        exit 198
    }
    marksample touse, novarlist
    quietly count if `touse'
    local N=r(N)
    if `N'==0 error 2000
    quietly count if `touse' & missing(`y',`panel',`episode',`time',`pair',`opponent',`regime',`dc',`dd',`opportunity',`cluster')
    if r(N)>0 {
        di as error "Selected sample contains missing required variables"
        exit 459
    }
    quietly count if `touse' & (!inlist(`y',0,1) | !inlist(`opponent',0,1) | !inlist(`regime',0,1))
    if r(N)>0 {
        di as error "Outcome, opponent and regime must be coded 0/1"
        exit 459
    }
    quietly count if `touse' & `time'<1
    if r(N)>0 {
        di as error "time() must start at 1 in each episode"
        exit 459
    }
    tempvar emin emax ctag gtag
    quietly bysort `episode': egen byte `emin'=min(`touse')
    quietly by `episode': egen byte `emax'=max(`touse')
    quietly count if `touse' & `emin'!=`emax'
    if r(N)>0 {
        di as error "if/in may select complete episodes only"
        exit 459
    }
    capture quietly bysort `touse' `episode' (`time'): assert `time'==_n & ///
        `panel'==`panel'[1] & `pair'==`pair'[1] & `cluster'==`cluster'[1] if `touse'
    if _rc {
        di as error "Each globally unique episode must have consecutive rounds 1,...,T and fixed player, pair and cluster"
        exit 459
    }
    capture quietly bysort `touse' `pair' `time' (`panel'): assert _N==2 & ///
        `panel'[1]!=`panel'[2] & `opponent'==`y'[3-_n] & ///
        `regime'==`regime'[1] & `cluster'==`cluster'[1] if `touse'
    if _rc {
        di as error "Each pair-round must contain two distinct players, reciprocal opponent actions and the same regime and cluster"
        exit 459
    }
    capture quietly bysort `touse' `pair' `panel' (`time'): assert `episode'==`episode'[1] if `touse'
    if _rc {
        di as error "pair() must identify a unique dyad episode, not a reused pairing label"
        exit 459
    }
    capture quietly bysort `touse' `panel' (`cluster'): assert `cluster'==`cluster'[1] if `touse'
    if _rc {
        di as error "Repeated observations on a player must be nested in one independent cluster"
        exit 459
    }
    quietly egen byte `ctag'=tag(`cluster') if `touse'
    quietly count if `ctag'==1
    local G=r(N)
    if `G'<6 {
        di as error "At least six independent clusters required; substantially more are recommended"
        exit 2001
    }
    foreach r in 0 1 {
        quietly count if `touse' & `regime'==`r' & `time'>1
        if r(N)==0 {
            di as error "Both regimes require post-initial rounds to identify learning"
            exit 459
        }
        foreach yy in 0 1 {
            quietly count if `touse' & `regime'==`r' & `y'==`yy'
            if r(N)==0 {
                di as error "Each regime requires both outcome values"
                exit 459
            }
        }
    }
    tempvar phat bhat
    quietly gen double `phat'=.
    quietly gen double `bhat'=.
    tempname grad starts ll score eig cond b V nat Vnat dif eq joint ng ll0 r2
    quietly sort `touse' `episode' `time'
    ereturn clear
    capture noisily mata: xtatlas071_run(st_data(.,("`cluster'","`time'","`regime'","`y'","`opponent'","`dc'","`dd'","`opportunity'"),"`touse'"),"`touse'","`phat'","`bhat'",tokens("`grad' `starts' `ll' `score' `eig' `cond' `b' `V' `nat' `Vnat' `dif' `eq' `joint' `ng' `ll0' `r2'"))
    local fitrc=_rc
    if `fitrc' {
        di as error "Structural fit or inference failed; check scaling, support, identification and cluster count"
        exit `fitrc'
    }
    local df=`G'-1
    matrix colnames `b'=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
    matrix colnames `V'=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
    matrix rownames `V'=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
    matrix colnames `nat'=kappa0 kappa1 lambda0 lambda1 omega
    matrix rownames `Vnat'=kappa0 kappa1 lambda0 lambda1 omega
    matrix colnames `Vnat'=kappa0 kappa1 lambda0 lambda1 omega
    matrix rownames `dif'=kappa1_minus_0 lambda1_minus_0
    matrix colnames `dif'=Difference Cluster_SE t_delta
    matrix rownames `eq'=kappa_equality lambda_equality
    matrix colnames `eq'=Transformed_difference Cluster_SE t
    matrix colnames `starts'=Converged LogCriterion MaxMeanScore
    tempvar sq ae correct
    quietly gen double `sq'=(`y'-`phat')^2 if `touse'
    quietly gen double `ae'=abs(`y'-`phat') if `touse'
    quietly gen byte `correct'=(`phat'>=.5)==`y' if `touse'
    quietly summarize `sq' if `touse', meanonly
    local brier=r(mean)
    quietly summarize `ae' if `touse', meanonly
    local mae=r(mean)
    quietly summarize `correct' if `touse', meanonly
    local acc=r(mean)
    quietly summarize `y' if `touse', meanonly
    local mu=r(mean)
    ereturn post `b' `V', esample(`touse') obs(`N') dof(`df') depname(`y')
    ereturn scalar N_clust=`G'
    ereturn scalar ll=scalar(`ll')
    ereturn scalar ll0=scalar(`ll0')
    ereturn scalar r2_p=scalar(`r2')
    ereturn scalar r2_sse=1-`brier'/(`mu'*(1-`mu'))
    ereturn scalar brier=`brier'
    ereturn scalar rmse=sqrt(`brier')
    ereturn scalar mae=`mae'
    ereturn scalar accuracy=`acc'
    ereturn scalar majority=max(`mu',1-`mu')
    ereturn scalar gradient_check=scalar(`grad')
    ereturn scalar max_mean_score=scalar(`score')
    ereturn scalar min_eigenvalue=scalar(`eig')
    ereturn scalar condition=scalar(`cond')
    ereturn scalar regime_F=scalar(`joint')
    ereturn scalar regime_p=Ftail(2,`df',scalar(`joint'))
    ereturn scalar kappa_p=2*ttail(`df',abs(`eq'[1,3]))
    ereturn scalar lambda_p=2*ttail(`df',abs(`eq'[2,3]))
    ereturn scalar converged=1
    ereturn matrix b_natural=`nat'
    ereturn matrix V_natural=`Vnat'
    ereturn matrix contrasts=`dif'
    ereturn matrix equality=`eq'
    ereturn matrix starts=`starts'
    ereturn local cmd "xtatlas"
    ereturn local cmdline `"xtatlas `0'"'
    ereturn local vce "cluster"
    ereturn local vcetype "Cluster"
    ereturn local clustvar "`cluster'"
    if "`generate'"!="" quietly gen double `generate'=`phat' if `touse'
    if "`belief'"!="" quietly gen double `belief'=`bhat' if `touse'
    di as text "XTATLAS structural marginal choice estimator"
    ereturn display, level(`level')
    di as text "Joint regime equality F(2," `df' ") = " as result %9.4f e(regime_F) ///
        as text "   p = " as result %9.5f e(regime_p)
    di as text "McFadden pseudo-R2 = " as result %9.5f e(r2_p) ///
        as text "   Brier = " as result %9.5f e(brier)
    di as text "Natural parameters:"
    tempname displaynat
    matrix `displaynat'=e(b_natural)
    matlist `displaynat', format(%10.5f)
    if `G'<30 di as text "Caution: few independent clusters; t/F references are approximate."
end

capture mata: mata drop xtatlas071_prob()
capture mata: mata drop xtatlas071_nat()
capture mata: mata drop xtatlas071_calc()
capture mata: mata drop xtatlas071_eval()
capture mata: mata drop xtatlas071_run()
mata:
real colvector xtatlas071_prob(real colvector z)
{
    real colvector e
    e=exp(-abs(z))
    return(((z:>=0):+(z:<0):*e):/(1:+e))
}
real rowvector xtatlas071_nat(real rowvector p)
{
    return((exp(p[1]),exp(p[2]),1/(1+exp(-p[3])),1/(1+exp(-p[4])),exp(p[5])))
}
// X columns: session, within-episode round, regime, own choice, rival choice, dc, dd, dw
// Sorted by episode and round; every episode starts at zero-history b=.5.
void xtatlas071_calc(real rowvector p, real matrix X, real scalar val, real rowvector g,
               real matrix S,real colvector pr,real colvector b)
{
    real scalar n,t,l0,l1,w
    real rowvector nat
    real colvector rr,r,y,rv,dc,dd,dw,k,l,ix,prev,z,e,sc,le
    real matrix db,Jx
    n=rows(X)
    rr=X[,2];r=X[,3];y=X[,4];rv=X[,5];dc=X[,6];dd=X[,7];dw=X[,8]
    nat=xtatlas071_nat(p); l0=nat[3];l1=nat[4];w=nat[5]
    k=nat[1]*(1:-r):+nat[2]*r
    l=l0*(1:-r):+l1*r
    b=J(n,1,.5); db=J(n,2,0)
    for(t=2;t<=max(rr);t++) {
        ix=selectindex(rr:==t)
        if(rows(ix)==0) continue
        prev=ix:-1
        le=rv[prev]:-b[prev]
        b[ix]=b[prev]:+l[prev]:*le
        db[ix,1]=(1:-l[prev]):*db[prev,1]:+l0*(1-l0)*(1:-r[prev]):*le
        db[ix,2]=(1:-l[prev]):*db[prev,2]:+l1*(1-l1)*r[prev]:*le
    }
    z=k:*(dd:+b:*(dc:-dd):+w*dw)
    e=exp(-abs(z))
    pr=xtatlas071_prob(z)
    val=sum(y:*z:-(z:>0):*z:-ln(1:+e))/n
    Jx=(z:*(1:-r),z:*r,k:*(dc:-dd):*db[,1],k:*(dc:-dd):*db[,2],k:*w:*dw)
    sc=y:-pr
    S=Jx:*(sc*J(1,5,1))
    g=colsum(S)/n
}
void xtatlas071_eval(real scalar todo,real rowvector p,real matrix X,real scalar val,
               real rowvector g,real matrix H)
{
    real matrix S
    real colvector pr,b
    if(max(abs(p))>20) {
        val=-1e10
        g=J(1,5,0)
        return
    }
    xtatlas071_calc(p,X,val,g,S,pr,b)
}
void xtatlas071_run(real matrix X, string scalar usevar, string scalar pvar, string scalar bvar, string rowvector out)
{
    transmorphic opt
    real rowvector p,g,gp,gm,qp,qm,best,nat,ev,jac,se,est,lo,hi
    real matrix H,S,SS,Z,V,Vn,C,Q,tab,ct,A,starts
    real colvector pr,b,pr2,b2,groups,ix,diff,dse,qs,diffq
    real scalar j,i,h,val,vp,vm,bestval,ok,ng,n,err,mu,ll0,crit,W,condition,rc
    n=rows(X)
    starts=(0,0,-1,-1,0\1,1,-2,-2,1\2,2,1,1,-1\1,1,0,0,0)
    p=starts[1,]
    xtatlas071_eval(1,p,X,val,g,H)
    err=0
    for(j=1;j<=5;j++) {
        qp=p;qm=p;h=1e-5;qp[j]=qp[j]+h;qm[j]=qm[j]-h
        xtatlas071_eval(0,qp,X,vp,gp,H);xtatlas071_eval(0,qm,X,vm,gm,H)
        err=max((err,abs((vp-vm)/(2*h)-g[j])))
    }
    st_numscalar(out[1],err)
    if(err>1e-6 | err>=.) _error(3498)
    bestval=-1e20
    A=J(rows(starts),3,.)
    for(i=1;i<=rows(starts);i++) {
        opt=optimize_init()
        optimize_init_which(opt,"max")
        optimize_init_evaluator(opt,&xtatlas071_eval())
        optimize_init_evaluatortype(opt,"d1")
        optimize_init_argument(opt,1,X)
        optimize_init_technique(opt,"bfgs")
        optimize_init_params(opt,starts[i,])
        optimize_init_conv_maxiter(opt,500)
        optimize_init_tracelevel(opt,"none")
        rc=_optimize(opt)
        if(rc!=0) {
            A[i,1]=0
            continue
        }
        p=optimize_result_params(opt)
        xtatlas071_eval(1,p,X,val,g,H)
        ok=(optimize_result_converged(opt)==1 & max(abs(g))<.0001 & max(abs(p))<19.9 & val<. & val>-1e9)
        A[i,]=(ok,val*n,max(abs(g)))
        if(ok & val>bestval) {
            bestval=val
            best=p
        }
    }
    st_matrix(out[2],A)
    if(bestval<=-1e19) _error(3498)
    p=best
    xtatlas071_calc(p,X,val,g,S,pr,b)
    st_store(.,pvar,usevar,pr); st_store(.,bvar,usevar,b)
    st_numscalar(out[3],val*n)
    st_numscalar(out[4],max(abs(g)))
    H=J(5,5,.)
    for(j=1;j<=5;j++) {
        h=.0001*(1+abs(p[j]));qp=p;qm=p;qp[j]=qp[j]+h;qm[j]=qm[j]-h
        xtatlas071_eval(1,qp,X,vp,gp,Z);xtatlas071_eval(1,qm,X,vm,gm,Z)
        H[,j]=-(gp-gm)'*n/(2*h)
    }
    H=(H+H')/2
    ev=symeigenvalues(H)
    st_numscalar(out[5],min(ev))
    if(min(ev)<=1e-8 | min(ev)/max(ev)<1e-10 | min(ev)>=.) _error(3498)
    st_numscalar(out[6],max(ev)/min(ev))
    groups=uniqrows(sort(X[,1],1));ng=rows(groups)
    if(ng<6) _error(3498)
    SS=J(ng,5,0)
    for(i=1;i<=ng;i++) {
        ix=selectindex(X[,1]:==groups[i])
        SS[i,]=colsum(S[ix,])
    }
    Z=invsym(H)
    V=(ng/(ng-1))*Z*(SS'*SS)*Z
    V=(V+V')/2
    if(min(symeigenvalues(V))<=0) _error(3498)
    nat=xtatlas071_nat(p)
    jac=(nat[1],nat[2],nat[3]*(1-nat[3]),nat[4]*(1-nat[4]),nat[5])
    Vn=diag(jac)*V*diag(jac)
    qs=sqrt(diagonal(V));se=sqrt(diagonal(Vn))'
    C=(-1,1,0,0,0\0,0,-1,1,0)
    diff=C*nat';dse=sqrt(diagonal(C*Vn*C'))
    diffq=C*p';Q=C*V*C'
    W=(diffq'*invsym(Q)*diffq)/2
    st_matrix(out[7],p);st_matrix(out[8],V);st_matrix(out[9],nat)
    st_matrix(out[10],Vn);st_matrix(out[11],(diff,dse,diff:/dse))
    st_matrix(out[12],(diffq,sqrt(diagonal(Q)),diffq:/sqrt(diagonal(Q))))
    st_numscalar(out[13],W)
    st_numscalar(out[14],ng)
    mu=mean(X[,4]);ll0=sum(X[,4]:*ln(mu):+(1:-X[,4]):*ln(1-mu))
    st_numscalar(out[15],ll0)
    st_numscalar(out[16],1-val*n/ll0)
}
end
