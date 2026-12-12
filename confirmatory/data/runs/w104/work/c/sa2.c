#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define MAXN 20
int N;
static int L[MAXN][MAXN];
static int tval[MAXN][MAXN];
static int curI;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static inline int pairt(const int*a,const int*b){
  int p[MAXN]; int cnt=0;
  for(int c=0;c<N;c++)p[a[c]]=b[c];
  for(int a2=0;a2<N;a2++){int bb=p[a2]; if(bb>a2 && p[bb]==a2)cnt++;}
  return cnt;
}
static void full_recompute(){curI=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int v=pairt(L[r],L[s]);tval[r][s]=v;curI+=v;}}
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}fclose(f);}
static void load(const char*fn){FILE*f=fopen(fn,"r");if(!f){fprintf(stderr,"nofile %s\n",fn);exit(1);}for(int i=0;i<N;i++)for(int j=0;j<N;j++){if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad file\n");exit(1);}}fclose(f);}
static int bestI;static char bestfn[512];
int main(int argc,char**argv){
  N=atoi(argv[1]); const char*init=argv[2]; double secs=atof(argv[3]);
  rs=strtoull(argv[4],0,10)*2654435761ULL+1234567; double T0=atof(argv[5]),T1=atof(argv[6]);
  double kavg=atof(argv[7]); int mode=atoi(argv[8]);
  load(init); full_recompute(); bestI=curI;
  sprintf(bestfn,"/work/c/best_n%d_s%s.txt",N,argv[4]);
  save(bestfn);
  double tab[801]; double Tcur=-1;
  clock_t t0=clock(); long long it=0;
  while(1){
    it++;
    if((it&255)==0){double el=(double)(clock()-t0)/CLOCKS_PER_SEC;if(el>secs)break;}
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; double frac=el/secs; if(frac>1)frac=1;
    double T=T0*pow(T1/T0,frac);
    if(T!=Tcur){Tcur=T;for(int d=-400;d<=400;d++)tab[d+400]=exp((double)d/T);}
    int r1,r2;
    if(mode==0){r1=rndint(N);r2=rndint(N);}
    else { // pick a row pair with low t
      r1=rndint(N); r2=rndint(N);
    }
    if(r1==r2)continue;
    if(r1>r2){int tmp=r1;r1=r2;r2=tmp;}
    int k; {double u=rndd(); k=1+(int)(-log(1-u)*kavg); if(k>N)k=N; if(k<1)k=1;}
    int cols[MAXN]; int nc=0;
    int perm[MAXN]; for(int i=0;i<N;i++)perm[i]=i;
    for(int i=0;i<k;i++){int j=i+rndint(N-i);int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp;cols[nc++]=perm[i];}
    for(int i=0;i<nc;i++){int c=cols[i];int tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    int newv[MAXN],newv2[MAXN];
    for(int s=0;s<N;s++){if(s==r1||s==r2)continue; newv[s]=(s>r1)?pairt(L[r1],L[s]):pairt(L[s],L[r1]);}
    for(int s=0;s<N;s++){if(s==r1||s==r2)continue; newv2[s]=(s>r2)?pairt(L[r2],L[s]):pairt(L[s],L[r2]);}
    int newrs=pairt(L[r1],L[r2]);
    int delta=0;
    for(int s=0;s<N;s++){if(s==r1||s==r2)continue;
      int o1=(s>r1)?tval[r1][s]:tval[s][r1];
      int o2=(s>r2)?tval[r2][s]:tval[s][r2];
      delta+=newv[s]-o1+newv2[s]-o2;}
    delta+=newrs-tval[r1][r2];
    int accept;
    if(delta>=0)accept=1;
    else {int d=delta; if(d<-400)d=-400; accept = rndd()<tab[d+400];}
    if(accept){
      for(int s=0;s<N;s++){if(s==r1||s==r2)continue;
        if(s>r1)tval[r1][s]=newv[s];else tval[s][r1]=newv[s];
        if(s>r2)tval[r2][s]=newv2[s];else tval[s][r2]=newv2[s];}
      tval[r1][r2]=newrs; curI+=delta;
      if(curI>bestI){bestI=curI;save(bestfn);}
    } else {
      for(int i=0;i<nc;i++){int c=cols[i];int tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    }
  }
  {int ok=1;for(int i=0;i<N;i++){int seen[MAXN]={0};for(int j=0;j<N;j++){if(L[i][j]<0||L[i][j]>=N||seen[L[i][j]]++)ok=0;}}
   for(int j=0;j<N;j++){int seen[MAXN]={0};for(int i=0;i<N;i++){if(seen[L[i][j]]++)ok=0;}}
   int old=curI; full_recompute(); printf("n=%d best %d valid=%d curI %d->%d iters %lld\n",N,bestI,ok,old,curI,it);}
  fflush(stdout);
  save(bestfn);
  return 0;
}
