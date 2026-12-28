*! XTATLAS v0.7.0 empirical prototype: BOS (2011)
*! Standalone, Stata 16+. Clears memory. No synthetic data.
*! do XTATLAS_v0_7_0_EMPIRICAL.do [dataset] [all|article]
*! Data: DOI 10.3886/E114383V1, reconstructed from original z-Tree logs.
*! Not a full dynamic Nash estimator. Experimental treatment contrasts, not macro causal effects.
version 16
clear all
set more off
args datapath sample
if "`datapath'"=="" local datapath "XTATLAS_BOS_PANEL.dta"
if "`sample'"=="" local sample all
if !inlist("`sample'","all","article") {
    di as error "Sample must be all or article"
    exit 198
}
use "`datapath'", clear
isid id time
isid episode round
assert inlist(choice,0,1) & inlist(rival,0,1)
assert delta>0 & delta<1
assert temptation>reward & reward>punishment & punishment>sucker
bysort pair round (id): assert _N==2
by pair round: assert choice==rival[3-_n] & opponent_id==id[3-_n]
bysort episode (round): assert round==_n & _N==game_length
if "`sample'"=="article" keep if analysis_sample==1
* All inputs known before the current choice. Common ECU scaling fixed at 100.
gen double atlas_dc=dcoop/100
gen double atlas_dd=dcomp/100
gen double atlas_riskgap=cont_gain-(temptation-reward+punishment-sucker)
assert abs(atlas_riskgap)>1e-10
gen byte atlas_regime=atlas_riskgap>0
label define atr 0 "Weak cooperation incentives" 1 "Strong cooperation incentives"
label values atlas_regime atr
* Scenario-based continuation utility difference: persistent mutual C vs mutual D.
* This is a transparent proxy, not directly observed utility or a full equilibrium value.
gen double atlas_dw=ln(1+delta/(1-delta)*reward/100)-ln(1+delta/(1-delta)*punishment/100)
assert !missing(atlas_dc,atlas_dd,atlas_dw,atlas_regime)
tab atlas_regime
tab session_id atlas_regime
tab game_type atlas_regime
tabstat choice atlas_dc atlas_dd atlas_dw, by(atlas_regime) statistics(n mean sd)
sort episode round
gen double atlas_phat=.
gen double atlas_belief=.
mata:
real colvector xat7_prob(real colvector z)
{
    real colvector e
    e=exp(-abs(z))
    return(((z:>=0):+(z:<0):*e):/(1:+e))
}
real rowvector xat7_nat(real rowvector p)
{
    return((exp(p[1]),exp(p[2]),1/(1+exp(-p[3])),1/(1+exp(-p[4])),exp(p[5])))
}
// X columns: session, within-episode round, regime, own choice, rival choice, dc, dd, dw
// Sorted by episode and round; every episode starts at zero-history b=.5.
void xat7_calc(real rowvector p, real matrix X, real scalar val, real rowvector g,
               real matrix S,real colvector pr,real colvector b)
{
    real scalar n,t,l0,l1,w
    real rowvector nat
    real colvector rr,r,y,rv,dc,dd,dw,k,l,ix,prev,z,e,sc,le
    real matrix db,Jx
    n=rows(X)
    rr=X[,2];r=X[,3];y=X[,4];rv=X[,5];dc=X[,6];dd=X[,7];dw=X[,8]
    nat=xat7_nat(p); l0=nat[3];l1=nat[4];w=nat[5]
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
    pr=xat7_prob(z)
    val=sum(y:*z:-(z:>0):*z:-ln(1:+e))/n
    Jx=(z:*(1:-r),z:*r,k:*(dc:-dd):*db[,1],k:*(dc:-dd):*db[,2],k:*w:*dw)
    sc=y:-pr
    S=Jx:*(sc*J(1,5,1))
    g=colsum(S)/n
}
void xat7_eval(real scalar todo,real rowvector p,real matrix X,real scalar val,
               real rowvector g,real matrix H)
{
    real matrix S
    real colvector pr,b
    if(max(abs(p))>20) {
        val=-1e10
        g=J(1,5,0)
        return
    }
    xat7_calc(p,X,val,g,S,pr,b)
}
void xat7_run(real matrix X)
{
    transmorphic opt
    real rowvector p,g,gp,gm,qp,qm,best,nat,ev,jac,se,est,lo,hi
    real matrix H,S,SS,Z,V,Vn,C,Q,tab,ct,A,starts
    real colvector pr,b,pr2,b2,groups,ix,diff,dse,qs,diffq
    real scalar j,i,h,val,vp,vm,bestval,ok,ng,n,err,mu,ll0,crit,W,condition
    n=rows(X)
    starts=(0,0,-1,-1,0\1,1,-2,-2,1\2,2,1,1,-1\1,1,0,0,0)
    p=starts[1,]
    xat7_eval(1,p,X,val,g,H)
    err=0
    for(j=1;j<=5;j++) {
        qp=p;qm=p;h=1e-5;qp[j]=qp[j]+h;qm[j]=qm[j]-h
        xat7_eval(0,qp,X,vp,gp,H);xat7_eval(0,qm,X,vm,gm,H)
        err=max((err,abs((vp-vm)/(2*h)-g[j])))
    }
    st_numscalar("X7_gradcheck",err)
    if(err>1e-6 | err>=.) _error(3498)
    bestval=-1e20
    A=J(rows(starts),3,.)
    for(i=1;i<=rows(starts);i++) {
        opt=optimize_init()
        optimize_init_which(opt,"max")
        optimize_init_evaluator(opt,&xat7_eval())
        optimize_init_evaluatortype(opt,"d1")
        optimize_init_argument(opt,1,X)
        optimize_init_technique(opt,"bfgs")
        optimize_init_params(opt,starts[i,])
        optimize_init_conv_maxiter(opt,500)
        optimize_init_tracelevel(opt,"none")
        p=optimize(opt)
        xat7_eval(1,p,X,val,g,H)
        ok=(optimize_result_converged(opt)==1 & max(abs(g))<.0001 & max(abs(p))<19.9)
        A[i,]=(ok,val*n,max(abs(g)))
        if(ok & val>bestval) {
            bestval=val
            best=p
        }
    }
    st_matrix("X7_starts",A)
    if(bestval<=-1e19) _error(3498)
    p=best
    xat7_calc(p,X,val,g,S,pr,b)
    st_store(.,"atlas_phat",pr); st_store(.,"atlas_belief",b)
    st_numscalar("X7_ll",val*n)
    st_numscalar("X7_score",max(abs(g)))
    H=J(5,5,.)
    for(j=1;j<=5;j++) {
        h=.0001*(1+abs(p[j]));qp=p;qm=p;qp[j]=qp[j]+h;qm[j]=qm[j]-h
        xat7_eval(1,qp,X,vp,gp,Z);xat7_eval(1,qm,X,vm,gm,Z)
        H[,j]=-(gp-gm)'*n/(2*h)
    }
    H=(H+H')/2
    ev=symeigenvalues(H)
    st_numscalar("X7_mineig",min(ev))
    if(min(ev)<=1e-8 | min(ev)/max(ev)<1e-10 | min(ev)>=.) _error(3498)
    st_numscalar("X7_cond",max(ev)/min(ev))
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
    nat=xat7_nat(p)
    jac=(nat[1],nat[2],nat[3]*(1-nat[3]),nat[4]*(1-nat[4]),nat[5])
    Vn=diag(jac)*V*diag(jac)
    qs=sqrt(diagonal(V));se=sqrt(diagonal(Vn))'
    C=(-1,1,0,0,0\0,0,-1,1,0)
    diff=C*nat';dse=sqrt(diagonal(C*Vn*C'))
    diffq=C*p';Q=C*V*C'
    W=(diffq'*invsym(Q)*diffq)/2
    st_matrix("X7_b",p);st_matrix("X7_V",V);st_matrix("X7_nat",nat)
    st_matrix("X7_Vnat",Vn);st_matrix("X7_diff",(diff,dse,diff:/dse))
    st_matrix("X7_eq",(diffq,sqrt(diagonal(Q)),diffq:/sqrt(diagonal(Q))))
    st_numscalar("X7_F",W)
    st_numscalar("X7_G",ng)
    mu=mean(X[,4]);ll0=sum(X[,4]:*ln(mu):+(1:-X[,4]):*ln(1-mu))
    st_numscalar("X7_ll0",ll0)
    st_numscalar("X7_r2p",1-val*n/ll0)
}
X7_X=st_data(.,("session_id","round","atlas_regime","choice","rival","atlas_dc","atlas_dd","atlas_dw"))
xat7_run(X7_X)
end
di as text "XTATLAS v0.7.0 — empirical structural choice estimation"
di as text "Gradient check: " as result %12.9f X7_gradcheck
di as text "Information condition number: " as result %12.3f X7_cond
matrix colnames X7_starts=Converged LogCriterion MaxMeanScore
matlist X7_starts, format(%12.6f)
matrix colnames X7_b=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
matrix colnames X7_V=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
matrix rownames X7_V=ln_kappa0 ln_kappa1 logit_lambda0 logit_lambda1 ln_omega
* Explicit small-cluster t reference, approximate with only 10 sessions.
capture program drop xtatlas_bos_post
program define xtatlas_bos_post, eclass
    local N=_N
    local G=scalar(X7_G)
    local df=`G'-1
    tempname b V
    matrix `b'=X7_b
    matrix `V'=X7_V
    ereturn post `b' `V', obs(`N') dof(`df') depname(choice)
    ereturn scalar N_clust=`G'
    ereturn scalar ll=X7_ll
    ereturn scalar ll0=X7_ll0
    ereturn scalar r2_p=X7_r2p
    ereturn local vce "cluster"
    ereturn local vcetype "Cluster"
    ereturn local clustvar "session_id"
    ereturn local cmd "xtatlas_bos_post"
    ereturn display
end
xtatlas_bos_post
local df=scalar(X7_G)-1
scalar X7_crit=invttail(`df',.025)
matrix X7_table=J(5,7,.)
forvalues i=1/5 {
    scalar qe=X7_b[1,`i']
    scalar qse=sqrt(X7_V[`i',`i'])
    scalar qlo=qe-X7_crit*qse
    scalar qhi=qe+X7_crit*qse
    matrix X7_table[`i',1]=X7_nat[1,`i']
    matrix X7_table[`i',2]=sqrt(X7_Vnat[`i',`i'])
    if inlist(`i',3,4) {
        matrix X7_table[`i',3]=invlogit(qlo)
        matrix X7_table[`i',4]=invlogit(qhi)
        matrix X7_table[`i',5]=.5
    }
    else {
        matrix X7_table[`i',3]=exp(qlo)
        matrix X7_table[`i',4]=exp(qhi)
        matrix X7_table[`i',5]=1
    }
    matrix X7_table[`i',6]=qe/qse
    matrix X7_table[`i',7]=2*ttail(`df',abs(qe/qse))
}
matrix rownames X7_table=kappa0 kappa1 lambda0 lambda1 omega
matrix colnames X7_table=Estimate Cluster_SE L95 U95 H0_ref t P_value
di as text "Natural parameters; t reference with " `df' " df, transformed CI"
matlist X7_table, format(%10.5f)
matrix X7_compare=J(2,5,.)
forvalues i=1/2 {
    matrix X7_compare[`i',1]=X7_diff[`i',1]
    matrix X7_compare[`i',2]=X7_diff[`i',2]
    matrix X7_compare[`i',3]=X7_diff[`i',1]-X7_crit*X7_diff[`i',2]
    matrix X7_compare[`i',4]=X7_diff[`i',1]+X7_crit*X7_diff[`i',2]
    matrix X7_compare[`i',5]=2*ttail(`df',abs(X7_diff[`i',3]))
}
matrix rownames X7_compare=kappa1_minus_0 lambda1_minus_0
matrix colnames X7_compare=Difference Cluster_SE L95 U95 P_delta
matlist X7_compare, format(%10.5f)
di as text "Equality tests on transformed parameters (approximate session-cluster inference)"
di as text "kappa equality p = " as result %9.5f 2*ttail(`df',abs(X7_eq[1,3]))
di as text "lambda equality p = " as result %9.5f 2*ttail(`df',abs(X7_eq[2,3]))
di as text "Joint F(2," `df' ") = " as result %9.5f X7_F as text " p = " as result %9.5f Ftail(2,`df',X7_F)
* Model fit: in-sample only. Classification accuracy also compared with majority rule.
gen double atlas_err=choice-atlas_phat
gen double atlas_sqerr=atlas_err^2
gen double atlas_abserr=abs(atlas_err)
gen byte atlas_correct=(atlas_phat>=.5)==choice
quietly summarize atlas_sqerr, meanonly
scalar X7_brier=r(mean)
scalar X7_rmse=sqrt(r(mean))
quietly summarize atlas_abserr, meanonly
scalar X7_mae=r(mean)
quietly summarize atlas_correct, meanonly
scalar X7_acc=r(mean)
quietly summarize choice, meanonly
scalar X7_mu=r(mean)
scalar X7_r2s=1-X7_brier/(X7_mu*(1-X7_mu))
di as text "Log criterion = " as result %12.4f X7_ll
di as text "McFadden pseudo-R2 = " as result %9.5f X7_r2p
di as text "SSE-based probability R2 = " as result %9.5f X7_r2s
di as text "Brier = " as result %9.5f X7_brier as text " RMSE = " as result %9.5f X7_rmse as text " MAE = " as result %9.5f X7_mae
di as text "Accuracy = " as result %9.5f X7_acc as text " Majority benchmark = " as result %9.5f max(X7_mu,1-X7_mu)
roctab choice atlas_phat
* Stage-game Nash benchmark under observed payoff matrix: D,D is strict dominant.
* Augmented symmetric one-stage Nash benchmark: add fitted opportunity difference.
scalar X7_w=X7_nat[1,5]
gen double atlas_A=atlas_dc+X7_w*atlas_dw
gen double atlas_B=atlas_dd+X7_w*atlas_dw
bysort pair round (id): gen double pother=atlas_phat[3-_n]
by pair round: gen byte stag_tag=_n==1
gen double ndd=(atlas_phat+pother)/2 if atlas_B< -1e-10
gen double ncc=(2-atlas_phat-pother)/2 if atlas_A>1e-10
gen double ncd=(1-atlas_phat+pother)/2 if atlas_A< -1e-10 & atlas_B>1e-10
gen double ndc=(atlas_phat+1-pother)/2 if atlas_A< -1e-10 & atlas_B>1e-10
gen double pmix=-atlas_B/(atlas_A-atlas_B) if atlas_A*atlas_B<0
gen double nmix=(abs(atlas_phat-pmix)+abs(pother-pmix))/2 if !missing(pmix)
egen double atlas_nashdist=rowmin(ndd ncc ncd ndc nmix)
replace atlas_nashdist=. if abs(atlas_A)<=1e-10 | abs(atlas_B)<=1e-10
quietly summarize atlas_nashdist if stag_tag, meanonly
di as text "Augmented stage Nash distance (descriptive) = " as result %9.5f r(mean)
di as text "Non-tied stages = " as result r(N)
di as text "Actual payoff DD distance = mean fitted C probability"
summarize atlas_phat atlas_belief
di as text "Caution: only 10 independent sessions, only two cross incentive classes in full sample."
di as text "No full equilibrium, no causal macro regime claim; no generalization beyond this sample."
di as result "XTATLAS v0.7.0 EMPIRICAL ESTIMATION COMPLETE"
