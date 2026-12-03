/* First-hit lookup for preparation-verified explicit value maps ONLY.
 * [idx,W]=bmpc_explicit_first_hit_mex(A,b,start,count,Wgain,Woffset,y,tol,first)
 *
 * Regions are visited in their prepared order with membership
 * tolerance A_row*y-b_row <= tol+1e-12*max(1,abs(b_row)).
 * The first region with a FINITE reconstructed witness wins. If every hit
 * has a nonfinite witness, continue searching. The caller can restart from
 * idx+1 if its separate physical rollout/value computation is nonfinite.
 * A miss returns idx as MATLAB [] (0-by-0) and W as q-by-0.
 * Both the values AND output shapes match the MATLAB reference.
 * This kernel intentionally does NOT establish online KKT/dual correctness.
 */
#include "mex.h"
#include <math.h>

static const double *realdata(const mxArray *a){
    if(!mxIsDouble(a)||mxIsComplex(a)||mxIsSparse(a))
        mexErrMsgIdAndTxt("BMPC:FirstHitInput","Input must be full real double");
    return mxGetDoubles(a);
}

void mexFunction(int nlhs,mxArray **plhs,int nrhs,const mxArray **prhs){
    const double *A,*b,*starts,*counts,*G,*c,*y,*tolp,*firstp;
    mwSize n,q,K,L,k,i,j,r,first;
    const mwSize *gdims;
    if(nrhs!=9 || nlhs!=2)
        mexErrMsgIdAndTxt("BMPC:FirstHitInput","Nine inputs and two outputs expected");
    A=realdata(prhs[0]);b=realdata(prhs[1]);starts=realdata(prhs[2]);
    counts=realdata(prhs[3]);G=realdata(prhs[4]);c=realdata(prhs[5]);
    y=realdata(prhs[6]);tolp=realdata(prhs[7]);firstp=realdata(prhs[8]);
    L=mxGetM(prhs[0]);n=mxGetN(prhs[0]);q=mxGetM(prhs[5]);K=mxGetN(prhs[5]);
    gdims=mxGetDimensions(prhs[4]);
    if(mxGetNumberOfDimensions(prhs[4])>3 || gdims[0]!=q || gdims[1]!=n ||
       mxGetNumberOfElements(prhs[4])!=q*n*K ||
       mxGetNumberOfElements(prhs[1])!=L ||
       mxGetNumberOfElements(prhs[2])!=K || mxGetNumberOfElements(prhs[3])!=K ||
       mxGetNumberOfElements(prhs[6])!=n || mxGetNumberOfElements(prhs[7])!=1 ||
       mxGetNumberOfElements(prhs[8])!=1)
        mexErrMsgIdAndTxt("BMPC:FirstHitDimensions","Packed map dimensions are inconsistent");
    if(!mxIsFinite(*firstp) || *firstp<1 || floor(*firstp)!=*firstp ||
       *firstp>(double)K+1)
        mexErrMsgIdAndTxt("BMPC:FirstHitDimensions","Invalid first-region index");
    first=(mwSize)*firstp-1;
    for(k=first;k<K;++k){
        mwSize rowStart,rowCount;
        int inside=1,finite=1;
        mxArray *wArray;
        double *W;
        /* Validate only rows actually visited: even range validation can
         * negate a first-hit speedup if it scans all K on every sample. */
        if(!mxIsFinite(starts[k]) || !mxIsFinite(counts[k]) ||
           starts[k]<1 || floor(starts[k])!=starts[k] || counts[k]<0 ||
           floor(counts[k])!=counts[k] || starts[k]+counts[k]-1>L)
            mexErrMsgIdAndTxt("BMPC:FirstHitDimensions","Invalid region row range");
        rowStart=(mwSize)starts[k]-1;
        rowCount=(mwSize)counts[k];
        for(r=rowStart;r<rowStart+rowCount;++r){
            double v=-b[r];
            for(j=0;j<n;++j)v+=A[r+L*j]*y[j];
            /* Membership uses the prescribed tolerance; NaN is rejected. */
            if(!(v<=*tolp+1e-12*fmax(1.0,fabs(b[r])))){
                inside=0;break;
            }
        }
        if(!inside)continue;
        wArray=mxCreateDoubleMatrix(q,1,mxREAL);
        W=mxGetDoubles(wArray);
        for(i=0;i<q;++i){
            double v=c[i+q*k];
            for(j=0;j<n;++j)v+=G[i+q*j+q*n*k]*y[j];
            if(!mxIsFinite(v)){finite=0;break;}
            W[i]=v;
        }
        if(finite){
            plhs[0]=mxCreateDoubleScalar((double)(k+1));
            plhs[1]=wArray;
            return;
        }
        mxDestroyArray(wArray);
    }
    /* MATLAB k=[] is 0-by-0, NOT a 0-by-1 empty column vector.
     * Exact shape parity matters for isequaln in backend contracts. */
    plhs[0]=mxCreateDoubleMatrix(0,0,mxREAL);
    plhs[1]=mxCreateDoubleMatrix(q,0,mxREAL);
}
