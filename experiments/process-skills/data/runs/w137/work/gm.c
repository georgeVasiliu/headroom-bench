#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int varidx[N+1], rest[N+1], nvar=0;
static int c[400], g[N+1], bg[N+1];
static int pairs[4400][2]; static int npairs=0;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
    g[1]=1; long long E=0;
    for(int n=2;n<=N;n++) g[n]=c[varidx[n]]*g[rest[n]];
    for(int k=0;k<npairs;k++){ int d=pairs[k][0]; long long t=0;
        for(int i=1;i*d<=N;i++){ t+=g[i*d]; E+=t*t; } }
    return E;
}
static void save(void){
    FILE*o=fopen("/work/gbest.txt","w"); for(int m=1;m<=N;m++) fputc(g[m]==1?'+':'-',o); fputc('\n',o); fclose(o);
}
int main(int argc,char**argv){
    long long iters=atoll(argv[1]); double T0=atof(argv[2]),T1=atof(argv[3]); int restarts=atoi(argv[4]);
    rs=atoll(argv[5])*2654435761ULL+12345; if(!rs)rs=1;
    /* build prime power vars */
    for(int p=2;p<=N;p++){ int pr=1; for(int q=2;q*q<=p;q++) if(p%q==0){pr=0;break;} if(!pr) continue;
        long long pw=p; while(pw<=N){ varidx[pw]=nvar++; pw*=p; } }
    for(int n=2;n<=N;n++){
        int pp=2; while(n%pp) pp++;           /* smallest prime factor */
        int m=1,t=n; while(t%pp==0){ t/=pp; m*=pp; }
        varidx[n]=varidx[m]; rest[n]=t;
    }
    for(int d=1;d<=N;d++){ pairs[npairs][0]=d; npairs++; }
    printf("nvar=%d\n",nvar);
    long long bestE=1LL<<60;
    for(int r=0;r<restarts;r++){
        if(r==0){ /* init from completely multiplicative best: c[p^e] = s^e */
            /* read cmbest */
            FILE*fp=fopen("/work/cmbest.txt","r"); static int ff[N+1]; int k=0,ch;
            while((ch=fgetc(fp))!=EOF) if(ch=='+'||ch=='-'){ if(k<N) ff[++k]=(ch=='+')?1:-1; } fclose(fp);
            for(int pp=2;pp<=N;pp++){ int pr=1; for(int q=2;q*q<=pp;q++) if(pp%q==0){pr=0;break;} if(!pr) continue;
                long long pw=pp; int e=1; while(pw<=N){ c[varidx[(int)pw]] = (e%2)? ff[pp] : 1; pw*=pp; e++; } }
        } else for(int i=0;i<nvar;i++) c[i]=(rnd()&1)?1:-1;
        long long E=evalE();
        double cool=pow(T1/T0,1.0/(double)iters), T=T0;
        for(long long it=0;it<iters;it++){
            int i=(int)(rnd()%(unsigned)nvar); c[i]=-c[i];
            long long E2=evalE(); long long d=E2-E;
            if(d<=0||urand()<exp(-(double)d/T)) E=E2; else c[i]=-c[i];
            T*=cool;
        }
        int imp=1;
        while(imp){ imp=0; for(int i=0;i<nvar;i++){ c[i]=-c[i]; long long E2=evalE(); if(E2<E){E=E2;imp=1;} else c[i]=-c[i]; } }
        evalE();
        if(E<bestE){ bestE=E; save(); printf("r%d E=%lld\n",r,bestE); fflush(stdout); }
    }
    printf("best %lld\n",bestE);
    return 0;
}
