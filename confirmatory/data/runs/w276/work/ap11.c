#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int *A, *Aii, *maxArow;
static inline int Aat(int i,int j){return A[i*N+j];}
int Nd[N+1];
void buildA(void){
    A = malloc(sizeof(int)*N*N); Aii=malloc(sizeof(int)*(N+1)); maxArow=malloc(sizeof(int)*(N+1));
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a;
        int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){ int mi=i/d,mj=j/d,mx=mi>mj?mi:mj; s+=Nd[d]-mx+1; }
        A[(i-1)*N+(j-1)]=s;
    }
    for(int i=1;i<=N;i++){ Aii[i]=Aat(i-1,i-1); int m=0;
        for(int j=1;j<=N;j++) if(Aat(i-1,j-1)>m) m=Aat(i-1,j-1); maxArow[i]=m; }
}
static int x[N+1]; static int g[N+1];
static long long energyOf(int *xx){
    long long E=0;
    for(int i=1;i<=N;i++){ int s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s+=row[j-1]*xx[j]; g[i]=s; }
    for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}
long long energyDirect(int *xx){ long long E=0; for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=xx[i];E+=t*t;} } return E; }
static inline void flip(int i){ int c=-2*x[i]; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) g[j]+=c*row[j-1]; x[i]=-x[i]; }
static inline int delta1(int i){ return -4*x[i]*(g[i]-Aii[i]*x[i]); }
void loadSeq(const char *fn){ FILE *f=fopen(fn,"r"); if(!f) return; int c,k=1;
    while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} } fclose(f); }
void saveSeq(const char *fn,int *xx){ FILE *f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(xx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
long long greedy1(long long E){
    int improved=1;
    while(improved){ improved=0; for(int i=1;i<=N;i++){ int d=delta1(i); if(d<0){E+=d;flip(i);improved=1;} } }
    return E;
}
static int d1v[N+1], ord[N+1];
long long greedy2(long long E){
    for(;;){
        int bd=0,bi=-1,bj=-1;
        for(int i=1;i<=N;i++){ d1v[i]=delta1(i); ord[i]=i; }
        for(int i=2;i<=N;i++){ int v=ord[i],dv=d1v[v],k=i-1; while(k>=1&&d1v[ord[k]]>dv){ord[k+1]=ord[k];k--;} ord[k+1]=v; }
        for(int a=1;a<=N;a++){
            int i=ord[a]; int d1i=d1v[i];
            if(2*d1i >= bd+8*maxArow[i]) break;
            int xi=x[i]; int *row=&A[(i-1)*N];
            int thr=bd+8*maxArow[i];
            for(int b=a+1;b<=N;b++){ int j=ord[b]; int s=d1i+d1v[j]; if(s>=thr) break;
                int d=s+8*xi*x[j]*row[j-1]; if(d<bd){bd=d;bi=i;bj=j;} }
        }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj);
    }
}


static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
int bestx[N+1]; long long bestE=1000000000000LL; const char *outf;
void saveBest(void){ FILE *f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int pi_[4000],pj_[4000],pv_[4000];
long long fourflip(long long E,int M,int *improved){
    *improved=0;
    for(;;){
        for(int i=1;i<=N;i++) d1v[i]=delta1(i);
        int np=0;
        for(int i=1;i<=N;i++){ int d1i=d1v[i],xi=x[i]; int *row=&A[(i-1)*N];
            for(int j=i+1;j<=N;j++){ int p=d1i+d1v[j]+8*xi*x[j]*row[j-1];
                if(np<M){ pi_[np]=i;pj_[np]=j;pv_[np]=p;np++; }
                else { int wi=0; for(int k=1;k<M;k++) if(pv_[k]>pv_[wi]) wi=k;
                       if(p<pv_[wi]){ pi_[wi]=i;pj_[wi]=j;pv_[wi]=p; } } } }
        int bd=0,bi=-1,bj=-1,bk=-1,bl=-1;
        for(int a=0;a<np;a++) for(int b=a+1;b<np;b++){
            int i=pi_[a],j=pj_[a],k=pi_[b],l=pj_[b];
            if(i==k||i==l||j==k||j==l) continue;
            int d=pv_[a]+pv_[b]+8*(x[i]*x[k]*Aat(i-1,k-1)+x[i]*x[l]*Aat(i-1,l-1)
                                   +x[j]*x[k]*Aat(j-1,k-1)+x[j]*x[l]*Aat(j-1,l-1));
            if(d<bd){bd=d;bi=i;bj=j;bk=k;bl=l;} }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj); flip(bk); flip(bl); *improved=1;
        E=greedy1(E); E=greedy2(E);
    }
}
int main(int argc,char**argv){
    clock_t t0=clock();
    buildA();
    loadSeq(argv[1]); const char*out=argv[2]; outf=out;
    double tl=argc>3?atof(argv[3]):20.0;
    if(argc>4) rngs^=(unsigned long long)atoll(argv[4])*2654435761ULL+12345;
    for(int i=0;i<20;i++) rnd64();
    long long E=energyOf(x);
    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    int imp=0;
    E=greedy1(E); E=greedy2(E); E=fourflip(E,2500,&imp);
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));saveBest();}
    printf("polished %lld\n",bestE); fflush(stdout);
    int it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
        memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x);
        int q=2+rndint(8);
        for(int k=0;k<q;k++){int i=1+rndint(N); E+=delta1(i); flip(i);}
        E=greedy1(E); E=greedy2(E); E=fourflip(E,1200,&imp);
        it++;
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));saveBest();
            printf("it %d E=%lld t=%.1f\n",it,E,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);}
    }
    printf("FINAL %lld direct=%lld it=%d\n",bestE,energyDirect(bestx),it);
    saveBest();
    return 0;
}
