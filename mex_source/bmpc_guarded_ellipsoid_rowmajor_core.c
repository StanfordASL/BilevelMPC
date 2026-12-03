#include "bmpc_guarded_ellipsoid_rowmajor_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <stdint.h>

static double dotn(const double *a, const double *b, size_t n)
{
    size_t i; double v=0;
    for (i=0;i<n;i++) v+=a[i]*b[i];
    return v;
}

static void matvec(const double *A, const double *x, double *y,
                   size_t m, size_t n)
{
    size_t i,j;
    for (i=0;i<m;i++) y[i]=0.0;
    for (j=0;j<n;j++){
        const double *col=A+m*j;
        const double v=x[j];
        for (i=0;i<m;i++) y[i]+=col[i]*v;
    }
}

/* Row-major representative normals: each row accumulates j=0,...,n-1
   in precisely the same order as the column-major reference. */
static void matvec_paired_row(const double *rowA,const double *pairIndex,
    const size_t *representatives,size_t nrep,const double *x,
    double *y,size_t m,size_t n)
{
    size_t k,j,i;
    for(i=0;i<m;i++)y[i]=0.0;
    for(k=0;k<nrep;k++){
        double s=0.0;
        const double *row=rowA+k*n;
        for(j=0;j<n;j++)s+=row[j]*x[j];
        y[representatives[k]]=s;
    }
    for(i=0;i<m;i++)if(pairIndex[i]!=0.0)
        y[i]=-y[(size_t)pairIndex[i]-1];
}
static int region_contains(const bmpc_piece *p,const double *y,
                           size_t ny,double tol)
{
    size_t i,j;
    for (i=0;i<p->nr;i++){
        double s=-p->bregion[i];
        for (j=0;j<ny;j++) s+=p->Aregion[i+p->nr*j]*y[j];
        if (s>tol) return 0;
    }
    return 1;
}

int bmpc_solve_ellipsoid_rowmajor(const bmpc_problem *p, double *center,
                         double *history, bmpc_result *out)
{
    size_t n,m,ny,it,j,i,k,idx,lastPiece,nrep;
    size_t *representatives;
    double *buf,*Q,*Qnew,*upper,*y,*grad,*a,*v,*rowA;
    double maxRaw,maxNormalized,cur,loss,val,den,fac,fac2,delta,shift,shrink,rankone,sumDepth;
    int cutType,found;
    const bmpc_piece *piece;
    if (!p||!center||!out || !p->A||!p->pairIndex||!p->rhs||!p->rowNorm||!p->F||
        !p->y0||!p->P0||!p->pieces||!p->xi0||!p->Q0||
        p->n==0||p->m==0||p->ny==0||p->maxIter==0) return BMPC_INVALID_INPUT;
    n=p->n;m=p->m;ny=p->ny;
    memset(out,0,sizeof(*out));
    out->code=BMPC_MAX_ITER;
    out->value=NAN;
    if(n>SIZE_MAX/n/2 || m>SIZE_MAX-2*ny-3*n) return BMPC_INVALID_INPUT;
    buf=(double*)calloc(2*n*n+m+2*ny+3*n,sizeof(double));
    if(!buf) return BMPC_INVALID_INPUT;
    Q=buf; Qnew=Q+n*n; upper=Qnew+n*n; y=upper+m;
    grad=y+ny; a=grad+ny; v=a+n;
    representatives=(size_t*)malloc(m*sizeof(size_t));
    if(!representatives){free(buf);return BMPC_INVALID_INPUT;}
    nrep=0;
    for(i=0;i<m;i++) if(p->pairIndex[i]==0.0) representatives[nrep++]=i;
    rowA=(double*)malloc(nrep*n*sizeof(double));
    if(!rowA){free(representatives);free(buf);return BMPC_INVALID_INPUT;}
    for(k=0;k<nrep;k++)for(j=0;j<n;j++)rowA[k*n+j]=p->A[representatives[k]+m*j];
    memcpy(Q,p->Q0,n*n*sizeof(double));
    for(i=0;i<n;i++) center[i]=p->xi0[i];
    sumDepth=0.0;
    fac=(n>1 ? ((double)n*(double)n)/((double)n*(double)n-1.0) : 1.0);
    fac2=2.0/((double)n+1.0);
    lastPiece=0;
    for(it=0;it<p->maxIter;it++){
        out->iterations=it+1;
        /* Evaluate every original residual in the original row order.
           For an exact opposite row, reuse the previously accumulated
           matvec result with negated sign. Both rows still participate in
           the maximum normalized violation criterion. */
        matvec_paired_row(rowA,p->pairIndex,representatives,nrep,center,upper,m,n);
        maxRaw=-INFINITY;maxNormalized=-INFINITY;idx=0;
        for(i=0;i<m;i++){
            const double er=upper[i]-p->rhs[i];
            const double erN=er/p->rowNorm[i];
            upper[i]=er;
            if(er>maxRaw)maxRaw=er;
            if(erN>maxNormalized){maxNormalized=erN;idx=i;}
        }
        found=0;cutType=0;loss=0;val=NAN;
        if(maxRaw>p->linTol){
            for(j=0;j<n;j++) a[j]=p->A[idx+m*j];
            loss=upper[idx];
            cutType=1;out->upperCuts++;
        }else{
            matvec(p->F,center,y,ny,n);
            for(i=0;i<ny;i++) y[i]+=p->y0[i];
            out->oracleCalls++;
            /* Prefer previously selected critical region, then scan the list. */
            if(lastPiece>0 && lastPiece<=p->np){
                piece=&p->pieces[lastPiece-1];
                if(region_contains(piece,y,ny,p->mapTol)){
                    found=1;idx=lastPiece-1;
                }
            }
            if(!found){
                for(k=0;k<p->np;k++){
                    if(k+1==lastPiece)continue;
                    if(region_contains(&p->pieces[k],y,ny,p->mapTol)){
                        found=1;idx=k;break;
                    }
                }
            }
            if(found){
                piece=&p->pieces[idx];lastPiece=idx+1;
                val=piece->cvalue+dotn(piece->pvalue,y,ny);
                for(i=0;i<ny;i++){
                    double g=piece->pvalue[i];
                    double qy=0;
                    for(j=0;j<ny;j++){
                        qy+=piece->Qvalue[i+ny*j]*y[j];
                        g+=0.5*(piece->Qvalue[i+ny*j]+piece->Qvalue[j+ny*i])*y[j];
                    }
                    val+=0.5*y[i]*qy;
                    grad[i]=g;
                }
                if(val<=p->cap+p->capTol){
                    out->code=BMPC_CERTIFICATE_CANDIDATE;
                    out->piece=idx+1;
                    out->value=val;
                    if(history){
                        history[it]=it+1;
                        history[it+p->maxIter]=0;
                        history[it+2*p->maxIter]=maxNormalized;
                        history[it+3*p->maxIter]=val-p->cap;
                        history[it+4*p->maxIter]=idx+1;
                        cur=0;for(j=0;j<n;j++)cur+=(center[j]-p->xi0[j])*(center[j]-p->xi0[j]);
                        history[it+5*p->maxIter]=sqrt(cur);
                    }
                    break;
                }
                loss=val-(p->cap+p->capTol);
                cutType=2;out->valueCuts++;
            }else{
                out->uncoveredQueries++;
                val=0.0;
                for(i=0;i<ny;i++){
                    double v0=0.0;
                    for(j=0;j<ny;j++)v0+=p->P0[i+ny*j]*y[j];
                    grad[i]=v0;
                    val+=0.5*y[i]*v0;
                }
                if(val>p->cap+p->capTol){
                    loss=val-(p->cap+p->capTol);
                    cutType=3;out->baseCuts++;
                }else{
                    out->code=BMPC_UNCOVERED;
                    if(history){
                        history[it]=it+1;
                        history[it+p->maxIter]=4;
                        history[it+2*p->maxIter]=maxNormalized;
                        history[it+3*p->maxIter]=val-p->cap;
                        cur=0;for(j=0;j<n;j++)cur+=(center[j]-p->xi0[j])*(center[j]-p->xi0[j]);
                        history[it+5*p->maxIter]=sqrt(cur);
                    }
                    break;
                }
            }
            for(j=0;j<n;j++){
                a[j]=0;
                for(i=0;i<ny;i++)a[j]+=p->F[i+ny*j]*grad[i];
            }
        }
        cur=dotn(a,a,n);
        if(!isfinite(cur) || cur<=DBL_MIN || !isfinite(loss) || loss<=0){
            out->code=BMPC_DEGENERATE;break;
        }
        matvec(Q,a,v,n,n);
        den=sqrt(fmax(0.0,dotn(a,v,n)));
        if(!isfinite(den) || den<=1e-250){out->code=BMPC_DEGENERATE;break;}
        for(j=0;j<n;j++)v[j]/=den;
        /* The supporting linear inequality is a'*(z-center)<=-loss.
           A positive loss gives a valid deep cut, not just a central cut. */
        delta=(p->deepCut ? loss/den : 0.0);
        if(!isfinite(delta)||delta>=1.0){out->code=BMPC_EMPTY_CUT;break;}
        if(delta<0.0){out->code=BMPC_DEGENERATE;break;}
        if(p->deepCut){
            shift=(1.0+(double)n*delta)/((double)n+1.0);
            shrink=fac*(1.0-delta*delta);
            rankone=2.0*(1.0+(double)n*delta)/(((double)n+1.0)*(1.0+delta));
            out->deepCuts++;
            if(delta>out->maxDepth)out->maxDepth=delta;
            sumDepth+=delta;
        }else{
            shift=1.0/((double)n+1.0);
            shrink=fac;
            rankone=fac2;
        }
        for(j=0;j<n;j++)center[j]-=shift*v[j];
        if(n==1){
            /* In one dimension the ellipsoid is an interval. Intersecting
               with the same supporting cut leaves radius (1-delta)/2.
               The n>1 volume formula is singular at n=1. */
            Qnew[0]=0.25*(1.0-delta)*(1.0-delta)*Q[0];
        }else{
            for(j=0;j<n;j++){
                for(i=0;i<n;i++){
                    Qnew[i+n*j]=shrink*(Q[i+n*j]-rankone*v[i]*v[j]);
                }
            }
        }
        /* exactly matches the MATLAB post-update explicit symmetrization */
        for(j=0;j<n;j++)for(i=0;i<n;i++) Q[i+n*j]=0.5*(Qnew[i+n*j]+Qnew[j+n*i]);
        if(history){
            history[it]=it+1;
            history[it+p->maxIter]=cutType;
            history[it+2*p->maxIter]=maxNormalized;
            history[it+3*p->maxIter]=loss;
            history[it+4*p->maxIter]=lastPiece;
            cur=0;for(j=0;j<n;j++)cur+=(center[j]-p->xi0[j])*(center[j]-p->xi0[j]);
            history[it+5*p->maxIter]=sqrt(cur);
        }
    }
    if(out->deepCuts)out->meanDepth=sumDepth/(double)out->deepCuts;
    free(rowA);
    free(representatives);
    free(buf);
    return out->code;
}
