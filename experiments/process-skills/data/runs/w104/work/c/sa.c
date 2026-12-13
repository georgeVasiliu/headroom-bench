#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 20
typedef unsigned char uc;
static uc L[N][N];
static int tval[N][N]; // tval[r][s] for r<s
static int curI;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}

static inline int pairt(const uc*a,const uc*b){
  uc p[N]; int cnt=0;
  for(int c=0;c<N;c++)p[a[c]]=b[c];
  for(int a2=0;a2<N;a2++){int bb=p[a2]; if(bb>a2 && p[bb]==a2)cnt++;}
  return cnt;
}
static void full_recompute(){
  curI=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int v=pairt(L[r],L[s]);tval[r][s]=v;curI+=v;}
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}
  fclose(f);
}
static void load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){printf("nofile %s\n",fn);exit(1);}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v;fscanf(f,"%d",&v);L[i][j]=v;}
  fclose(f);
}
int bestI=0;
int main(int argc,char**argv){
  // args: initfile, seconds, seed, T0, T1
  const char*init=argv[1];
  double secs=atof(argv[2]);
  rs=strtoull(argv[3],0,10)*2654435761ULL+12345;
  double T0=atof(argv[4]), T1=atof(argv[5]);
  load(init);
  full_recompute();
  bestI=curI;
  printf("init %d\n",curI);fflush(stdout);
  char bestfn[256]; sprintf(bestfn,"/work/c/best_%s.txt",argv[3]);
  save(bestfn);
  clock_t t0=clock();
  long long it=0;
  while(1){
    if((it&1023)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs)break; }
    it++;
    // progress fraction
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; double frac=el/secs; if(frac>1)frac=1;
    double T=T0*pow(T1/T0,frac);
    int r1=rndint(N),r2=rndint(N); if(r1==r2)continue;
    if(r1>r2){int tmp=r1;r1=r2;r2=tmp;}
    // choose subset of columns: random count k
    int k=1+rndint(N);
    // pick k random distinct columns (or just include with prob) - use random shuffle-ish: include each with prob k/N
    int cols[N]; int nc=0;
    // simple: choose k distinct via partial shuffle
    int perm[N]; for(int i=0;i<N;i++)perm[i]=i;
    for(int i=0;i<k;i++){int j=i+rndint(N-i);int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp;cols[nc++]=perm[i];}
    // apply swap
    for(int i=0;i<nc;i++){int c=cols[i];uc tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    // compute new values
    int newv[N];
    for(int s=0;s<N;s++){ if(s==r1||s==r2)continue;
      newv[s]=(s>r1)?pairt(L[r1],L[s]):pairt(L[s],L[r1]); }
    int newv2[N];
    for(int s=0;s<N;s++){ if(s==r1||s==r2)continue;
      newv2[s]=(s>r2)?pairt(L[r2],L[s]):pairt(L[s],L[r2]); }
    int newrs=pairt(L[r1],L[r2]);
    int delta=0;
    for(int s=0;s<N;s++){ if(s==r1||s==r2)continue;
      int o1=(s>r1)?tval[r1][s]:tval[s][r1];
      int o2=(s>r2)?tval[r2][s]:tval[s][r2];
      delta+= newv[s]-o1 + newv2[s]-o2;
    }
    delta+=newrs-tval[r1][r2];
    int accept=0;
    if(delta>=0)accept=1;
    else { double p=exp((double)delta/T); if((double)(rnd()>>11)*(1.0/9007199254740992.0)<p)accept=1; }
    if(accept){
      for(int s=0;s<N;s++){ if(s==r1||s==r2)continue;
        if(s>r1)tval[r1][s]=newv[s]; else tval[s][r1]=newv[s];
        if(s>r2)tval[r2][s]=newv2[s]; else tval[s][r2]=newv2[s];
      }
      tval[r1][r2]=newrs; curI+=delta;
      if(curI>bestI){bestI=curI;save(bestfn);}
    } else {
      for(int i=0;i<nc;i++){int c=cols[i];uc tmp=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tmp;}
    }
  }
  printf("best %d after %lld iters\n",bestI,it);
  save(bestfn);
  return 0;
}
