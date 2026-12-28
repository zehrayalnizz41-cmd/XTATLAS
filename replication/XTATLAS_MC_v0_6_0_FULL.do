*! XTATLAS v0.6.0 - Monte Carlo validation of v0.5.3
*! Zehra Yalniz research project. Stata 16+; standalone.
*! WARNING: clears active data. Results saved in current working directory.
*! Syntax: do XTATLAS_MC_v0_6_0_FULL.do [reps] [pairs] [rounds] [all|0|1]
*! Scenario 0: null (no parameter regime difference); scenario 1: alternative.
*! Default 100 replications EACH, 100 dyads, 40 rounds; 200 fits total.
version 16
clear all
set more off
args reps pairs rounds which
if "`reps'"=="" local reps 100
if "`pairs'"=="" local pairs 100
if "`rounds'"=="" local rounds 40
if "`which'"=="" local which all
confirm integer number `reps'
confirm integer number `pairs'
confirm integer number `rounds'
if `reps'<1 | `pairs'<20 | `rounds'<20 | mod(`rounds',20)!=0 {
    di as error "Use reps>=1, pairs>=20, rounds>=20 and rounds a multiple of 20."
    exit 198
}
if !inlist("`which'","all","0","1") {
    di as error "Scenario must be all, 0 (null), or 1 (alternative)."
    exit 198
}
local states "0 1"
if "`which'"!="all" local states "`which'"
local stamp=subinstr("`c(current_date)'"," ","",.)
local stamp2=subinstr("`c(current_time)'",":","",.)
local fname "XTATLAS_MC_`stamp'_`stamp2'_s`which'.dta"

* Version 0.5.3 Mata engine is embedded verbatim; MC DGP added below.
mata:
real colvector xat4_prob(real colvector z)
{
    real colvector e
    e=exp(-abs(z))
    return(((z:>=0):+(z:<0):*e):/(1:+e))
}

// X: time-major rows; within each round, first np players then their partners.
real matrix xat4_sim(real scalar np,real scalar nt)
{
    real scalar n,t,j,lo,hi
    real matrix X
    real colvector phase,r,b,O,dc,dd,g1,g0,dw,a,rival,k,l,ix
    n=2*np
    X=J(n*nt,6,.)
    phase=(runiform(np,1):<.5)
    phase=phase\phase
    ix=((np+1)::n)\(1::np)
    b=J(n,1,.5)
    O=J(n,1,0)
    for(t=1;t<=nt;t++) {
        r=phase
        if(mod(floor((t-1)/10),2)==1) r=1:-phase
        k=1.4:+.8*r
        l=.25:+.4*r
        dc=.45:-.65*r:+1.5*(runiform(n,1):-.5)
        dd=-.45:+.05*r:+1.5*(runiform(n,1):-.5)
        g1=J(n,1,1)
        g0=J(n,1,1)
        for(j=1;j<=4;j++) {
            g1=g1:*(.15:+.85*runiform(n,1))
            g0=g0:*(.10:+.70*runiform(n,1))
        }
        g1=g1:^.25
        g0=g0:^.25
        dw=ln(1:+.85*O:+g1):-ln(1:+.85*O:+g0)
        a=(runiform(n,1):<xat4_prob(k:*(b:*dc:+(1:-b):*dd:+2*dw)))
        rival=a[ix]
        lo=(t-1)*n+1
        hi=t*n
        X[|lo,1\hi,6|]=(r,a,rival,dc,dd,dw)
        b=b:+l:*(rival:-b)
        O=.85*O:+a:*g1:+(1:-a):*g0
    }
    return(X)
}

// Transformed parameter vector: log(k0), log(k1), logit(l0),
// logit(l1), log(omega). Mean loglikelihood to improve scaling.
void xat4_eval(real scalar todo,real rowvector p,real matrix X,real scalar n,
              real scalar val,real rowvector g,real matrix H)
{
    real scalar t,lo,hi,k0,k1,l0,l1,omega
    real colvector b,db0,db1,r,y,rv,dc,dd,dw,k,l,z,e,score,lagerr
    real matrix Y
    if(max(abs(p))>20) {
        val=-1e10
        g=J(1,5,0)
        return
    }
    k0=exp(p[1])
    k1=exp(p[2])
    l0=xat4_prob(p[3])
    l1=xat4_prob(p[4])
    omega=exp(p[5])
    b=J(n,1,.5)
    db0=J(n,1,0)
    db1=J(n,1,0)
    val=0
    g=J(1,5,0)
    for(t=1;t<=rows(X)/n;t++) {
        lo=(t-1)*n+1
        hi=t*n
        Y=X[|lo,1\hi,6|]
        r=Y[,1]; y=Y[,2]; rv=Y[,3]
        dc=Y[,4]; dd=Y[,5]; dw=Y[,6]
        k=k0*(1:-r):+k1*r
        l=l0*(1:-r):+l1*r
        z=k:*(dd:+b:*(dc:-dd):+omega*dw)
        e=exp(-abs(z))
        val=val+sum(y:*z:-(z:>0):*z:-ln(1:+e))
        score=y:-xat4_prob(z)
        g[1]=g[1]+sum(score:*z:*(1:-r))
        g[2]=g[2]+sum(score:*z:*r)
        g[3]=g[3]+sum(score:*k:*(dc:-dd):*db0)
        g[4]=g[4]+sum(score:*k:*(dc:-dd):*db1)
        g[5]=g[5]+sum(score:*k:*(omega*dw))
        // Update after current choice. Belief derivatives propagate recursively.
        lagerr=rv:-b
        db0=(1:-l):*db0:+(l0*(1-l0))*(1:-r):*lagerr
        db1=(1:-l):*db1:+(l1*(1-l1))*r:*lagerr
        b=b:+l:*lagerr
    }
    val=val/rows(X)
    g=g/rows(X)
}

// Finite difference check of analytical gradient before Monte Carlo.
void xat4_check()
{
    real matrix X,H
    real rowvector p,g,gn,tmp,qp,qm
    real scalar j,v,vp,vm,err,h
    X=xat4_sim(8,20)
    p=(.1,-.2,-.5,.8,.4)
    h=1e-5
    xat4_eval(1,p,X,16,v,g,H)
    gn=J(1,5,.)
    for(j=1;j<=5;j++) {
        qp=p; qm=p
        qp[j]=qp[j]+h; qm[j]=qm[j]-h
        xat4_eval(0,qp,X,16,vp,tmp,H)
        xat4_eval(0,qm,X,16,vm,tmp,H)
        gn[j]=(vp-vm)/(2*h)
    }
    err=max(abs(g-gn))
    st_numscalar("XAT4_gradient_error",err)
    if(err>1e-6 | err>=.) _error(3498)
}

// Estimate same conditional likelihood with two optional algorithms.
void xat4_fit(real matrix X,real scalar n,string scalar method,real rowvector p0)
{
    transmorphic opt
    real matrix H
    real rowvector p,g
    real scalar val,ok,sg
    opt=optimize_init()
    optimize_init_which(opt,"max")
    optimize_init_evaluator(opt,&xat4_eval())
    optimize_init_evaluatortype(opt,"d1")
    optimize_init_argument(opt,1,X)
    optimize_init_argument(opt,2,n)
    optimize_init_technique(opt,method)
    optimize_init_params(opt,p0)
    optimize_init_conv_maxiter(opt,500)
    optimize_init_tracelevel(opt,"none")
    p=optimize(opt)
    xat4_eval(1,p,X,n,val,g,H)
    sg=max(abs(g))
    ok=(optimize_result_converged(opt)==1 & max(abs(p))<19.9 & sg<.0001 & val> -1e9)
    st_matrix("XAT4_par",p)
    st_numscalar("XAT4_ok",ok)
    st_numscalar("XAT4_score",sg)
    st_numscalar("XAT4_ll",val*rows(X))
}

// Analytic score contributions: aggregate over both players and all
// rounds before the sandwich. This is NOT clustering by individual.
real matrix xat4_scores(real matrix X,real scalar n,real rowvector p,
                        real scalar brier)
{
    real scalar k0,k1,l0,l1,omega,np,t,lo,hi
    real colvector b,db0,db1,r,y,rv,dc,dd,dw,k,l,z,sc,lagerr,prob
    real matrix S,G,Y
    np=n/2
    k0=exp(p[1]); k1=exp(p[2])
    l0=xat4_prob(p[3]); l1=xat4_prob(p[4]); omega=exp(p[5])
    b=J(n,1,.5); db0=J(n,1,0); db1=J(n,1,0)
    S=J(np,5,0)
    brier=0
    for(t=1;t<=rows(X)/n;t++) {
        lo=(t-1)*n+1; hi=t*n
        Y=X[|lo,1\hi,6|]
        r=Y[,1]; y=Y[,2]; rv=Y[,3]
        dc=Y[,4]; dd=Y[,5]; dw=Y[,6]
        k=k0*(1:-r):+k1*r
        l=l0*(1:-r):+l1*r
        z=k:*(dd:+b:*(dc:-dd):+omega*dw)
        prob=xat4_prob(z)
        sc=y:-prob
        brier=brier+sum(sc:^2)
        G=(sc:*z:*(1:-r),sc:*z:*r,
           sc:*k:*(dc:-dd):*db0,sc:*k:*(dc:-dd):*db1,
           sc:*k:*(omega*dw))
        S=S+G[|1,1\np,5|]+G[|np+1,1\n,5|]
        lagerr=rv:-b
        db0=(1:-l):*db0:+(l0*(1-l0))*(1:-r):*lagerr
        db1=(1:-l):*db1:+(l1*(1-l1))*r:*lagerr
        b=b:+l:*lagerr
    }
    brier=brier/rows(X)
    return(S)
}

real rowvector xat4_natural(real rowvector p)
{
    return((exp(p[1]),exp(p[2]),xat4_prob(p[3]),xat4_prob(p[4]),exp(p[5])))
}

// Numerical derivative of analytic SCORE => observed information.
// Pair-cluster sandwich, finite-cluster factor G/(G-1).
void xat4_infer(real matrix X,real scalar n)
{
    real matrix H,Htmp,B,S,Vq,V,Jac,D,Vd,tab,ct
    real rowvector p,g,gp,gm,qp,qm,ev,est,jac,se,qse,low,high,z,pv,ref
    real colvector diff,dse,dz,dp
    real scalar j,h,val,vp,vm,np,scorecheck,brier,crit,W,peff,cll
    np=n/2
    p=st_matrix("XAT4_par")
    xat4_eval(1,p,X,n,val,g,Htmp)
    S=xat4_scores(X,n,p,brier)
    scorecheck=max(abs(colsum(S)/rows(X)-g))
    if(scorecheck>1e-8 | scorecheck>=.) {
        errprintf("Pair-score check failed.\n")
        _error(3498)
    }
    H=J(5,5,.)
    for(j=1;j<=5;j++) {
        h=.0001*(1+abs(p[j]))
        qp=p; qm=p
        qp[j]=qp[j]+h; qm[j]=qm[j]-h
        xat4_eval(1,qp,X,n,vp,gp,Htmp)
        xat4_eval(1,qm,X,n,vm,gm,Htmp)
        H[,j]=-(gp-gm)'*rows(X)/(2*h)
    }
    H=(H+H')/2
    ev=symeigenvalues(H)
    st_numscalar("XAT4_min_eig",min(ev))
    if(min(ev)<=1e-8 | min(ev)/max(ev)<1e-10 | min(ev)>=.) {
        errprintf("Information matrix not sufficiently positive definite.\n")
        _error(3498)
    }
    B=invsym(H)
    st_matrix("XAT5_Hinv",B)
    // Composite information criteria: H and J on the total-criterion scale.
    // J uses uncorrected independent-dyad score outer products.
    peff=trace(B*(S'*S))
    cll=val*rows(X)
    st_numscalar("XAT6_p_eff",peff)
    st_numscalar("XAT6_claic",-2*cll+2*peff)
    st_numscalar("XAT6_clbic",-2*cll+ln(np)*peff)
    Vq=(np/(np-1))*B*(S'*S)*B
    Vq=(Vq+Vq')/2
    if(min(diagonal(Vq))<=0 | min(diagonal(Vq))>=.) _error(3498)
    est=xat4_natural(p)
    jac=(est[1],est[2],est[3]*(1-est[3]),est[4]*(1-est[4]),est[5])
    Jac=diag(jac)
    V=Jac*Vq*Jac'
    se=sqrt(diagonal(V))'
    qse=sqrt(diagonal(Vq))'
    crit=invnormal(.975)
    low=xat4_natural(p-crit*qse)
    high=xat4_natural(p+crit*qse)
    // Interior reference hypotheses: q=0 => k=1, lambda=.5, omega=1.
    // Do not test boundary omega=0 by unconstrained Wald.
    ref=(1,1,.5,.5,1)
    z=p:/qse
    pv=2*normal(-abs(z))
    tab=(est',se',low',high',ref',z',pv')
    D=(-1,1,0,0,0\0,0,-1,1,0)
    diff=D*est'
    Vd=D*V*D'
    Vd=(Vd+Vd')/2
    if(min(symeigenvalues(Vd))<=0) _error(3498)
    dse=sqrt(diagonal(Vd))
    dz=diff:/dse
    dp=2*normal(-abs(dz))
    ct=(diff,dse,diff:-crit*dse,diff:+crit*dse,dz,dp)
    W=diff'*invsym(Vd)*diff
    st_matrix("XAT4_table",tab)
    st_matrix("XAT4_contrasts",ct)
    st_matrix("XAT4_V",V)
    st_matrix("XAT4_Vq",Vq)
    st_numscalar("XAT4_joint",W)
    st_numscalar("XAT4_joint_p",chi2tail(2,W))
    st_numscalar("XAT4_scorecheck",scorecheck)
    st_numscalar("XAT4_condition",max(ev)/min(ev))
    st_numscalar("XAT4_brier",brier)
    st_numscalar("XAT4_N",rows(X))
    st_numscalar("XAT4_pairs",np)
}

// Fitted probabilities/beliefs and generic-stage Nash distance.
void xat4_diagnostics(real matrix X, real scalar n, string scalar usevar,
                      string scalar pvar, string scalar bvar)
{
    real scalar np,t,lo,hi,i,j,k0,k1,l0,l1,omega,B1,B2,A1,A2,p1,p2,dist,ex,ng,nd,mu,ll0
    real colvector b,r,y,rv,dc,dd,dw,k,l,z,pr,allp,allb,A,B,ds
    real matrix Y
    real rowvector p,est
    np=n/2
    p=st_matrix("XAT4_par")
    est=xat4_natural(p)
    k0=est[1]; k1=est[2]; l0=est[3]; l1=est[4]; omega=est[5]
    b=J(n,1,.5)
    allp=J(rows(X),1,.); allb=allp
    ex=0; ng=0; nd=0
    for(t=1;t<=rows(X)/n;t++) {
        lo=(t-1)*n+1; hi=t*n
        Y=X[|lo,1\hi,6|]
        r=Y[,1]; y=Y[,2]; rv=Y[,3]; dc=Y[,4]; dd=Y[,5]; dw=Y[,6]
        k=k0*(1:-r):+k1*r
        l=l0*(1:-r):+l1*r
        z=k:*(dd:+b:*(dc:-dd):+omega*dw)
        pr=xat4_prob(z)
        allp[|lo\hi|]=pr
        allb[|lo\hi|]=b
        B=dd:+omega*dw
        A=dc:+omega*dw
        for(i=1;i<=np;i++) {
            j=i+np
            B1=B[i]; B2=B[j]; A1=A[i]; A2=A[j]
            if(min(abs((B1,B2,A1,A2)))<=1e-10) {
                ex++
                continue
            }
            ds=J(0,1,.)
            if(B1<0 & B2<0) ds=ds\((pr[i]+pr[j])/2)
            if(A1<0 & B2>0) ds=ds\((pr[i]+1-pr[j])/2)
            if(B1>0 & A2<0) ds=ds\((1-pr[i]+pr[j])/2)
            if(A1>0 & A2>0) ds=ds\((2-pr[i]-pr[j])/2)
            if(B1*A1<0 & B2*A2<0) {
                p1=-B2/(A2-B2)
                p2=-B1/(A1-B1)
                ds=ds\((abs(pr[i]-p1)+abs(pr[j]-p2))/2)
            }
            if(rows(ds)==0) _error(3498)
            dist=min(ds)
            nd=nd+dist
            ng++
        }
        b=b:+l:*(rv:-b)
    }
    if(pvar!="") st_store(.,pvar,usevar,allp)
    if(bvar!="") st_store(.,bvar,usevar,allb)
    y=X[,2]
    mu=mean(y)
    ll0=.
    if(mu>0 & mu<1) ll0=sum(y:*ln(mu):+(1:-y):*ln(1-mu))
    st_numscalar("XAT4_ll0",ll0)
    st_numscalar("XAT4_r2p",1-st_numscalar("XAT4_ll")/ll0)
    st_numscalar("XAT4_accuracy",mean((allp:>=.5):==y))
    if(ng>0) st_numscalar("XAT4_ndi",nd/ng)
    else st_numscalar("XAT4_ndi",.)
    st_numscalar("XAT4_ndi_games",ng)
    st_numscalar("XAT4_ndi_excluded",ex)
}
// Pre-estimation sufficient-support checks, not formal p-value tests.
void xat5_pre(real matrix X, real scalar n)
{
    real matrix out,Y,Z,Q
    real colvector idx,idx1,s,cv
    real rowvector ev
    real scalar r,ng,rr,nn,rank2,cond,learn,sw,sd,sy
    out=J(2,8,.)
    for(r=0;r<=1;r++) {
        idx=selectindex(X[,1]:==r)
        nn=rows(idx)
        sy=.
        sw=.
        sd=.
        if(nn>0) {
            Y=X[idx,.]
            sy=mean(Y[,2])
            if(nn>1) {
                sw=sqrt(sum((Y[,6]:-mean(Y[,6])):^2)/(nn-1))
                s=Y[,4]-Y[,5]
                sd=sqrt(sum((s:-mean(s)):^2)/(nn-1))
            }
        }
        idx1=selectindex(X[|1,1\n,1|]:==r)
        ng=rows(idx1)
        rank2=0
        cond=.
        learn=0
        if(ng>0) {
            Y=X[idx1,.]
            Z=((Y[,4]+Y[,5])/2,Y[,6])
            cv=sqrt(colsum(Z:^2))'
            if(min(cv)>0 & min(cv)<.) {
                Z=Z:/cv'
                Q=quadcross(Z,Z)
                ev=symeigenvalues(Q)
                rank2=sum(ev:>max(ev)*1e-10)
                if(rank2==2) cond=max(ev)/min(ev)
            }
            if(rows(X)>=2*n) {
                s=(Y[,3]:-.5):*(X[idx1:+n,4]-X[idx1:+n,5])
                learn=sum(abs(s):>1e-10)
            }
        }
        out[r+1,.]=(nn,sy,sw,sd,ng,rank2,cond,learn)
    }
    st_matrix("XAT5_pre",out)
    st_numscalar("XAT5_support_ok",min(out[,6])==2 & min(out[,8])>0)
}

// Conditional marginal residual moments, computed by independent dyad.
// The previous residual and observed choice are known before today's choice.
real matrix xat5_moments(real matrix X, real scalar n, real rowvector q,
                         real colvector PP, real matrix residual)
{
    real scalar t,T,np,lo,hi,k0,k1,l0,l1,w
    real colvector b,r,y,rv,dc,dd,dw,k,l,p,u,lagu,lagy,lagrv
    real matrix Y,M,F
    np=n/2
    T=rows(X)/n
    k0=exp(q[1])
    k1=exp(q[2])
    l0=xat4_prob(q[3])
    l1=xat4_prob(q[4])
    w=exp(q[5])
    PP=J(rows(X),1,.)
    residual=J(T,np,.)
    b=J(n,1,.5)
    lagu=J(n,1,0)
    lagy=lagu
    lagrv=lagu
    M=J(np,6,0)
    for(t=1;t<=T;t++) {
        lo=(t-1)*n+1
        hi=t*n
        Y=X[|lo,1\hi,6|]
        r=Y[,1]
        y=Y[,2]
        rv=Y[,3]
        dc=Y[,4]
        dd=Y[,5]
        dw=Y[,6]
        k=k0*(1:-r):+k1*r
        l=l0*(1:-r):+l1*r
        p=xat4_prob(k:*(dd:+b:*(dc:-dd):+w*dw))
        u=y-p
        PP[|lo\hi|]=p
        residual[t,.]=(u[|1\np|]+u[|np+1\n|])'/2
        F=(u,u:*p,u:*lagu,u:*r,u:*lagy,u:*lagrv)
        M=M+F[|1,1\np,6|]+F[|np+1,1\n,6|]
        lagu=u
        lagy=y
        lagrv=rv
        b=b:+l:*(rv:-b)
    }
    return(M)
}

// Wald test on fitted residual moments; estimated-parameter adjustment.
// U_c = M_c + S_c H^{-1} D', D = derivative of TOTAL moment vector.
real rowvector xat5_mwald(real matrix M, real matrix C, real rowvector ix)
{
    real matrix V
    real rowvector s,ev
    real scalar W,df
    df=cols(ix)
    V=C[ix,ix]
    V=(V+V')/2
    ev=symeigenvalues(V)
    if(min(ev)<=0 | min(ev)>=. | min(ev)/max(ev)<1e-10) return((df,.,.))
    s=colsum(M[,ix])
    W=s*invsym(V)*s'
    return((df,W,chi2tail(df,W)))
}

void xat5_post(real matrix X, real scalar n)
{
    real rowvector q,qp,qm,ix,fit
    real matrix M,Mp,Mm,D,S,U,C,tests,R,Rtmp,Z,cal,Score,Hinv
    real colvector pp,ptmp,y,id,v,sp,dy,ind
    real scalar G,j,h,brier,auc,nn1,nn0,i,a,b,rk,logloss,sens,spec,nb,avgcorr,nz,mae,tjur,bss,mu,adjr2
    G=n/2
    q=st_matrix("XAT4_par")
    Hinv=st_matrix("XAT5_Hinv")
    M=xat5_moments(X,n,q,pp,R)
    D=J(6,5,.)
    for(j=1;j<=5;j++) {
        h=.0001*(1+abs(q[j]))
        qp=q
        qm=q
        qp[j]=qp[j]+h
        qm[j]=qm[j]-h
        Mp=xat5_moments(X,n,qp,ptmp,Rtmp)
        Mm=xat5_moments(X,n,qm,ptmp,Rtmp)
        D[,j]=(colsum(Mp)-colsum(Mm))'/(2*h)
    }
    S=xat4_scores(X,n,q,brier)
    U=M+S*Hinv*D'
    U=U:-mean(U)
    C=(G/(G-1))*quadcross(U,U)
    tests=xat5_mwald(M,C,(1,2))\xat5_mwald(M,C,(3))\xat5_mwald(M,C,(4,5,6))\xat5_mwald(M,C,(1,2,3,4,5,6))
    st_matrix("XAT5_mtests",tests)
    // Observation-level descriptive prediction metrics.
    y=X[,2]
    nn1=sum(y)
    nn0=rows(y)-nn1
    id=order(pp,1)
    sp=pp[id]
    dy=y[id]
    rk=0
    i=1
    while(i<=rows(sp)) {
        j=i
        while(j<rows(sp)) {
            if(sp[j+1]!=sp[i]) break
            j++
        }
        rk=rk+((i+j)/2)*sum(dy[|i\j|])
        i=j+1
    }
    auc=.
    sens=.
    spec=.
    if(nn1>0 & nn0>0) auc=(rk-nn1*(nn1+1)/2)/(nn1*nn0)
    if(nn1>0) sens=sum((pp:>=.5):*y)/nn1
    if(nn0>0) spec=sum((pp:<.5):*(1:-y))/nn0
    logloss=-st_numscalar("XAT4_ll")/rows(X)
    fit=(auc,logloss,brier,mean((pp:>=.5):==y),sens,spec,mean(pp),mean(y))
    st_matrix("XAT5_fit",fit)
    mae=mean(abs(y-pp))
    tjur=.
    bss=.
    mu=mean(y)
    if(nn1>0 & nn0>0) {
        tjur=sum(pp:*y)/nn1-sum(pp:*(1:-y))/nn0
        bss=1-brier/(mu*(1-mu))
    }
    st_matrix("XAT5_errors",(brier,sqrt(brier),mae,logloss,st_numscalar("XAT4_r2p"),tjur,bss))
    adjr2=.
    if(bss<. & rows(X)>cols(q)) adjr2=1-(1-bss)*(rows(X)-1)/(rows(X)-cols(q))
    st_matrix("XAT6_r2",(bss,adjr2,st_numscalar("XAT4_r2p"),tjur,bss))
    cal=J(10,3,.)
    for(i=1;i<=10;i++) {
        a=(i-1)/10
        b=i/10
        ind=selectindex((pp:>=a):*((pp:<b):+(i==10):*(pp:==b)))
        nb=rows(ind)
        cal[i,1]=nb
        if(nb>0) {
            cal[i,2]=mean(pp[ind])
            cal[i,3]=mean(y[ind])
        }
    }
    st_matrix("XAT5_cal",cal)
    // Pairwise residual correlation, descriptive only (no CD p-value).
    Z=R:-mean(R)
    v=sqrt(colsum(Z:^2))'
    ind=selectindex(v:>1e-12)
    nz=rows(ind)
    avgcorr=.
    if(nz>1) {
        Z=Z[,ind]:/v[ind]'
        avgcorr=(sum(rowsum(Z):^2)-nz)/(nz*(nz-1))
    }
    st_numscalar("XAT5_mean_crosscorr",avgcorr)
    st_numscalar("XAT5_cross_dyads",nz)
}

// MC-specific DGP; scenario is 0 or 1.
real matrix xat6_sim(real scalar np,real scalar nt,real scalar scenario)
{
    real scalar n,t,j,lo,hi
    real matrix X
    real colvector phase,r,b,O,dc,dd,g1,g0,dw,a,rival,k,l,ix
    n=2*np
    X=J(n*nt,6,.)
    phase=(runiform(np,1):<.5)
    phase=phase\phase
    ix=((np+1)::n)\(1::np)
    b=J(n,1,.5)
    O=J(n,1,0)
    for(t=1;t<=nt;t++) {
        r=phase
        if(mod(floor((t-1)/10),2)==1) r=1:-phase
        k=1.4:+(.8*scenario)*r
        l=.25:+(.4*scenario)*r
        dc=.45:-.65*r:+1.5*(runiform(n,1):-.5)
        dd=-.45:+.05*r:+1.5*(runiform(n,1):-.5)
        g1=J(n,1,1)
        g0=J(n,1,1)
        for(j=1;j<=4;j++) {
            g1=g1:*(.15:+.85*runiform(n,1))
            g0=g0:*(.10:+.70*runiform(n,1))
        }
        g1=g1:^.25
        g0=g0:^.25
        dw=ln(1:+.85*O:+g1):-ln(1:+.85*O:+g0)
        a=(runiform(n,1):<xat4_prob(k:*(b:*dc:+(1:-b):*dd:+2*dw)))
        rival=a[ix]
        lo=(t-1)*n+1
        hi=t*n
        X[|lo,1\hi,6|]=(r,a,rival,dc,dd,dw)
        b=b:+l:*(rival:-b)
        O=.85*O:+a:*g1:+(1:-a):*g0
    }
    return(X)
}


// Collect core estimates without Stata dataset creation or regressions.
void xat6_collect_core()
{
    real matrix T,C
    T=st_matrix("XAT4_table")
    C=st_matrix("XAT4_contrasts")
    st_matrix("MC_core",(T[,1]',T[,2]',T[,3]',T[,4]',C[1,6],C[2,6],st_numscalar("XAT4_joint_p"),st_numscalar("XAT4_brier")))
}

void xat6_collect_diag()
{
    real matrix M,F,E
    M=st_matrix("XAT5_mtests")
    F=st_matrix("XAT5_fit")
    E=st_matrix("XAT5_errors")
    st_matrix("MC_diag",(M[,3]',F[1,1],E[1,2],E[1,3],E[1,7],st_numscalar("XAT4_ndi")))
}
end

* Analytic score check before Monte Carlo.
set seed 28122026
mata: xat4_check()
di as text "Analytic gradient check = " as result %12.9f XAT4_gradient_error
local n=2*`pairs'
tempname handle
postfile `handle' int scenario rep pairs rounds byte fit_ok infer_ok diag_ok int fail_rc ///
    double k0 k1 l0 l1 w se_k0 se_k1 se_l0 se_l1 se_w ///
    lo_k0 lo_k1 lo_l0 lo_l1 lo_w hi_k0 hi_k1 hi_l0 hi_l1 hi_w p_k p_l p_joint brier ///
    p_cal p_serial p_spec p_all auc rmse_prob mae_prob r2_sse ndi ///
    using "`fname'", every(1)

di as text _n "XTATLAS Monte Carlo | independent balanced dyads"
di as text "Replications per scenario = " as result `reps' as text "  dyads = " as result `pairs' as text "  rounds = " as result `rounds'
di as text "Checkpoint file: `fname'"
foreach sc of local states {
    di as text _n "Scenario `sc': 0 = equal regime parameters; 1 = unequal regime parameters"
    forvalues j=1/`reps' {
        local fitok 0
        local infok 0
        local diagok 0
        local frc 0
        matrix MC_core=J(1,24,.)
        matrix MC_diag=J(1,9,.)
        * Independent deterministic seeds: repeatable with separate scenario runs.
        local seed=28122026+100000*`sc'+`j'
        quietly set seed `seed'
        capture mata: XMC_X=xat6_sim(`pairs',`rounds',`sc')
        local rc=_rc
        if `rc'==1 {
            postclose `handle'
            exit 1
        }
        if `rc'!=0 local frc=`rc'
        if `frc'==0 {
            scalar XAT4_ok=0
            capture mata: xat4_fit(XMC_X,`n',"bfgs",J(1,5,0))
            local rc=_rc
            if `rc'==1 {
                postclose `handle'
                exit 1
            }
            if `rc'!=0 | XAT4_ok!=1 {
                scalar XAT4_ok=0
                capture mata: xat4_fit(XMC_X,`n',"nr",(.2,.2,0,0,0))
                local rc=_rc
                if `rc'==1 {
                    postclose `handle'
                    exit 1
                }
            }
            if `rc'==0 & XAT4_ok==1 {
                local fitok 1
            }
            else {
                local frc=`rc'
                if `frc'==0 local frc 430
            }
        }
        if `fitok'==1 {
            capture mata: xat4_infer(XMC_X,`n')
            local rc=_rc
            if `rc'==1 {
                postclose `handle'
                exit 1
            }
            if `rc'==0 {
                capture mata: xat6_collect_core()
                local rc=_rc
                if `rc'==1 {
                    postclose `handle'
                    exit 1
                }
                if `rc'==0 local infok 1
            }
            if `rc'!=0 local frc=`rc'
        }
        if `infok'==1 {
            capture mata: xat4_diagnostics(XMC_X,`n',"","","")
            local rc=_rc
            if `rc'==0 {
                capture mata: xat5_post(XMC_X,`n')
                local rc=_rc
            }
            if `rc'==0 {
                capture mata: xat6_collect_diag()
                local rc=_rc
            }
            if `rc'==1 {
                postclose `handle'
                exit 1
            }
            if `rc'==0 {
                local diagok 1
            }
            else {
                local frc=`rc'
            }
        }
        * Post EVERY replication, including numerical failures.
        post `handle' (`sc') (`j') (`pairs') (`rounds') (`fitok') (`infok') (`diagok') (`frc') ///
            (MC_core[1,1]) (MC_core[1,2]) (MC_core[1,3]) (MC_core[1,4]) (MC_core[1,5]) ///
            (MC_core[1,6]) (MC_core[1,7]) (MC_core[1,8]) (MC_core[1,9]) (MC_core[1,10]) ///
            (MC_core[1,11]) (MC_core[1,12]) (MC_core[1,13]) (MC_core[1,14]) (MC_core[1,15]) ///
            (MC_core[1,16]) (MC_core[1,17]) (MC_core[1,18]) (MC_core[1,19]) (MC_core[1,20]) ///
            (MC_core[1,21]) (MC_core[1,22]) (MC_core[1,23]) (MC_core[1,24]) ///
            (MC_diag[1,1]) (MC_diag[1,2]) (MC_diag[1,3]) (MC_diag[1,4]) (MC_diag[1,5]) ///
            (MC_diag[1,6]) (MC_diag[1,7]) (MC_diag[1,8]) (MC_diag[1,9])

        if mod(`j',10)==0 | `j'==1 | `j'==`reps' | `frc'!=0 {
            di as text "Scenario `sc'  rep `j'/`reps' | fit=" as result `fitok' as text " inference=" as result `infok' as text " diagnostics=" as result `diagok' as text " rc=" as result `frc'
        }
    }
}
postclose `handle'
use "`fname'", clear
label var scenario "0: null; 1: alternative"
label var fit_ok "Optimization accepted"
label var infer_ok "Core inference succeeded"
label var diag_ok "Diagnostics succeeded"
label var fail_rc "Failure return code; 0 = no failure"
gen double true_k0=1.4
gen double true_k1=1.4+.8*scenario
gen double true_l0=.25
gen double true_l1=.25+.4*scenario
gen double true_w=2
foreach x in k0 k1 l0 l1 w {
    gen double bias_`x'=`x'-true_`x' if infer_ok==1
    gen double sq_`x'=bias_`x'^2 if infer_ok==1
    gen byte cover_`x'=inrange(true_`x',lo_`x',hi_`x') if infer_ok==1 & !missing(lo_`x',hi_`x')
}
save "`fname'", replace
di as text _n "MONTE CARLO SUMMARY"
tabstat fit_ok infer_ok diag_ok, by(scenario) statistics(n mean) columns(statistics)
foreach sc of local states {
    quietly count if scenario==`sc'
    local attempted=r(N)
    quietly count if scenario==`sc' & infer_ok==1
    local successful=r(N)
    di as text _n "Scenario `sc' | attempted = " as result `attempted' as text "  valid core inference = " as result `successful'
    if `sc'==0 di as text "Wald rejection rates = empirical size under H0."
    if `sc'==1 di as text "Wald rejection rates = empirical power under unequal regime parameters."
    if `successful'>0 {
        matrix MC_parameter=J(5,8,.)
        local i=0
        foreach x in k0 k1 l0 l1 w {
            local ++i
            quietly summarize true_`x' if scenario==`sc', meanonly
            matrix MC_parameter[`i',1]=r(mean)
            quietly summarize `x' if scenario==`sc' & infer_ok==1
            matrix MC_parameter[`i',2]=r(mean)
            matrix MC_parameter[`i',5]=r(sd)
            matrix MC_parameter[`i',8]=r(N)
            quietly summarize bias_`x' if scenario==`sc' & infer_ok==1, meanonly
            matrix MC_parameter[`i',3]=r(mean)
            quietly summarize sq_`x' if scenario==`sc' & infer_ok==1, meanonly
            matrix MC_parameter[`i',4]=sqrt(r(mean))
            quietly summarize se_`x' if scenario==`sc' & infer_ok==1, meanonly
            matrix MC_parameter[`i',6]=r(mean)
            quietly summarize cover_`x' if scenario==`sc' & infer_ok==1, meanonly
            matrix MC_parameter[`i',7]=r(mean)
        }
        matrix rownames MC_parameter=kappa0 kappa1 lambda0 lambda1 omega
        matrix colnames MC_parameter=Truth Mean Bias RMSE EmpSD MeanSE Coverage N_valid
        di as text "PARAMETER RECOVERY | nominal coverage = .95"
        matlist MC_parameter, format(%10.5f)
    }
    matrix MC_tests=J(7,5,.)
    local i=0
    foreach v in p_k p_l p_joint p_cal p_serial p_spec p_all {
        local ++i
        quietly count if scenario==`sc' & `v'<.
        local nv=r(N)
        matrix MC_tests[`i',1]=`nv'
        if `nv'>0 {
            quietly count if scenario==`sc' & `v'<.05
            local phat=r(N)/`nv'
            local z=invnormal(.975)
            local den=1+(`z'^2)/`nv'
            local center=(`phat'+(`z'^2)/(2*`nv'))/`den'
            local half=`z'*sqrt(`phat'*(1-`phat')/`nv'+(`z'^2)/(4*`nv'^2))/`den'
            matrix MC_tests[`i',2]=`phat'
            matrix MC_tests[`i',3]=sqrt(`phat'*(1-`phat')/`nv')
            matrix MC_tests[`i',4]=max(0,`center'-`half')
            matrix MC_tests[`i',5]=min(1,`center'+`half')
        }
    }
    matrix rownames MC_tests=kappa_diff lambda_diff joint_regime calibration serial specification all_moments
    matrix colnames MC_tests=N_valid RejectRate MCSE Wilson_L95 Wilson_U95
    di as text "TEST REJECTION RATES | nominal alpha = .05 (both DGPs correctly specified for residual moments)"
    matlist MC_tests, format(%10.5f)
}
di as text _n "IN-SAMPLE PREDICTION | averages across valid replications"
tabstat brier rmse_prob mae_prob auc r2_sse ndi, by(scenario) statistics(n mean sd) columns(statistics)
di as text "Results: `fname'"
di as text "The 100-rep pilot is preliminary. Conditional rates exclude failed/missing tests; failure rates are reported above."
di as text "No artificial adjustment of p-values or exclusion of inconvenient valid results."
di as result "XTATLAS MONTE CARLO v0.6.0 COMPLETE"
