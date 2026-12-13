#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
static int n;
static signed char A[MAXN][MAXN];
static long double B[MAXN][MAXN];
static long double curdet;
static signed char bestA[MAXN][MAXN];
static long long bestdet;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

/* exact determinant via Bareiss with __int128 */
static long long exact_det(void){
    static __int128 M[MAXN][MAXN];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) M[i][j]=(__int128)A[i][j];
    __int128 prev=1, sign=1;
    for(int k=0;k<n-1;k++){
        if(M[k][k]==0){
            int piv=-1;
            for(int i=k+1;i<n;i++) if(M[i][k]!=0){piv=i;break;}
            if(piv<0) return 0;
            for(int j=0;j<n;j++){ __int128 t=M[k][j]; M[k][j]=M[piv][j]; M[piv][j]=t; }
            sign=-sign;
        }
        for(int i=k+1;i<n;i++)
            for(int j=k+1;j<n;j++)
                M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])/prev;
        prev=M[k][k];
    }
    __int128 v=sign*M[n-1][n-1];
    if(v<0) v=-v;
    return (long long)v;
}

static long double invert_A(void){
    static long double M[MAXN][2*MAXN];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){ M[i][j]=(long double)A[i][j]; M[i][n+j]=(i==j)?1.0L:0.0L; }
    long double d=1.0L;
    for(int k=0;k<n;k++){
        int piv=-1; long double bv=0;
        for(int i=k;i<n;i++){ long double v=fabsl(M[i][k]); if(v>bv){bv=v;piv=i;} }
        if(piv<0||bv==0.0L) return 0.0L;
        if(piv!=k){ for(int j=0;j<2*n;j++){ long double t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} d=-d; }
        d*=M[k][k];
        long double inv=1.0L/M[k][k];
        for(int j=0;j<2*n;j++) M[k][j]*=inv;
        for(int i=0;i<n;i++){
            if(i==k) continue;
            long double f=M[i][k];
            if(f!=0.0L) for(int j=0;j<2*n;j++) M[i][j]-=f*M[k][j];
        }
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) B[i][j]=M[i][n+j];
    return fabsl(d);
}

static inline int apply_flip(int i,int j){
    long double delta=-2.0L*(long double)A[i][j];
    long double fac=1.0L+delta*B[j][i];
    if(fabsl(fac)<1e-9L) return 0;
    long double coef=delta/fac;
    static long double ci[MAXN], rj[MAXN];
    for(int k=0;k<n;k++){ ci[k]=B[k][i]; rj[k]=B[j][k]; }
    for(int k=0;k<n;k++)for(int l=0;l<n;l++) B[k][l]-=coef*ci[k]*rj[l];
    A[i][j]=(signed char)(-A[i][j]);
    curdet*=fabsl(fac);
    return 1;
}

static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) fprintf(f,"%d ",(int)bestA[i][j]); fprintf(f,"\n"); }
    fclose(f);
}

static void randomize(void){
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) A[i][j]=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(i!=j) A[i][j]=(i==0||j==0)?1:((rnd()&1)?1:-1);
    curdet=invert_A();
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    rs=(unsigned long long)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    if(!rs) rs=88172645463325252ULL;
    long long steps=atoll(argv[3]);
    const char*out=argv[4];
    int kickmin=atoi(argv[5]), kickmax=atoi(argv[6]);
    bestdet=0;
    randomize();
    if(curdet<=0){ fprintf(stderr,"bad start\n"); return 1; }
    long long desc=0; int sincerefresh=0;
    while(desc<steps){
        double bg=-1; int bi=-1,bj=-1;
        for(int i=1;i<n;i++)for(int j=1;j<n;j++){
            if(i==j) continue;
            long double fac=1.0L-2.0L*(long double)A[i][j]*B[j][i];
            double g=fabsl(fac);
            if(g>bg){ bg=g; bi=i; bj=j; }
        }
        if(bg>1.0+1e-13){
            apply_flip(bi,bj); desc++; sincerefresh++;
            if(curdet>=(long double)bestdet*1.0000001L){
                long long e=exact_det();
                if(e>bestdet){ bestdet=e; memcpy(bestA,A,sizeof(A)); if(out&&out[0]) save(out); }
                else { curdet=(long double)e; }
            }
            if(sincerefresh>=32){
                long double d2=invert_A();
                if(d2<=0){ memcpy(A,bestA,sizeof(A)); d2=invert_A(); }
                curdet=d2; sincerefresh=0;
            }
        } else {
            long long e=exact_det();
            if(e>bestdet){ bestdet=e; memcpy(bestA,A,sizeof(A)); if(out&&out[0]) save(out); }
            int k=kickmin+(int)(rnd()%(unsigned long long)(kickmax-kickmin+1));
            for(int t=0;t<k;t++){
                int i=1+(int)(rnd()%(unsigned long long)(n-1));
                int j=1+(int)(rnd()%(unsigned long long)(n-1));
                if(i==j){ t--; continue; }
                apply_flip(i,j);
            }
            desc++; sincerefresh=0;
            long double d2=invert_A();
            if(d2<=0){ memcpy(A,bestA,sizeof(A)); d2=invert_A(); if(d2<=0) randomize(); }
            curdet=d2;
        }
    }
    printf("BEST %lld\n",bestdet);
    return 0;
}
