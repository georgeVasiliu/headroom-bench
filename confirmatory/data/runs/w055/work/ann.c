#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
#define NP 190
static int L[N][N];
static int pos[NP][N];
static int tval[NP];
static int pidx[N][N];
static long long total;
static int bestL[N][N];
static long long bestTotal=-1;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }
static inline double rndd(){ return (rnd()&0xFFFFFF)/16777216.0; }
static inline int ct(int pid){int*p=pos[pid];int c=0;for(int u=0;u<N;u++){int v=p[u];if(v!=u&&p[v]==u)c++;}return c>>1;}
static void initpos(){
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int pid=pidx[r][s];for(int c=0;c<N;c++)pos[pid][L[r][c]]=L[s][c];}
  total=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int pid=pidx[r][s];tval[pid]=ct(pid);total+=tval[pid];}
}
static void saveme(){
  FILE*f=fopen("best.txt","w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",bestL[r][c]);fprintf(f,"\n");}
  fclose(f);
}
static void consider(){
  if(total>bestTotal){bestTotal=total;memcpy(bestL,L,sizeof(L));saveme();}
}
int main(int argc,char**argv){
  double T0=1.2,T1=0.10,secs=20.0; rs=88172645463325252ULL;
  if(argc>1)secs=atof(argv[1]); if(argc>2)T0=atof(argv[2]); if(argc>3)T1=atof(argv[3]); if(argc>4)rs=strtoull(argv[4],0,10);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)pidx[i][j]=-1;
  int k=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)pidx[r][s]=k++;
  // load seed
  FILE*f=fopen("seed.txt","r"); if(!f){printf("no seed\n");return 1;}
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1){printf("bad seed\n");return 1;}
  fclose(f);
  initpos(); consider();
  fprintf(stderr,"start total=%lld\n",total);
  clock_t t0=clock(); double el=0;
  // schedule: cycles of cooling; on stagnation restart from best
  long long it=0, lastImp=0;
  double T=T0;
  int aff[3*N],na;
  int ar[3*N],as[3*N],av[3*N][3],aold[3*N][3],aoldt[3*N];
  while(1){
    if((it&1023)==0){el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs)break;}
    it++;
    // temperature: sawtooth with period ~ (restart cycle)
    T = T1 + (T0-T1)*exp(-(double)(it-lastImp)/300000.0);
    if(it-lastImp>3000000){ // restart from best
      memcpy(L,bestL,sizeof(L)); initpos(); lastImp=it; continue;
    }
    int kk=(rnd()%3==0)?3:2;
    int R[3],C[3];
    for(int i=0;i<kk;i++){int r;do{r=rnd()%N;int ok=1;for(int j=0;j<i;j++)if(R[j]==r)ok=0;if(ok)break;}while(1);R[i]=r;}
    for(int i=0;i<kk;i++){int c;do{c=rnd()%N;int ok=1;for(int j=0;j<i;j++)if(C[j]==c)ok=0;if(ok)break;}while(1);C[i]=c;}
    int d=1+(int)(rnd()%(unsigned)(kk-1));
    // build affected pairs
    na=0;
    for(int i=0;i<kk;i++){int r=R[i];
      for(int s=0;s<N;s++){int inR=0;for(int j=0;j<kk;j++)if(R[j]==s)inR=1; if(inR)continue;
        ar[na]=r;as[na]=s;na++;}}
    long long nsum=0,osum=0;int okm=1;
    for(int i=0;i<na;i++){
      int r=ar[i],s=as[i],pid;
      if(r<s){pid=pidx[r][s];for(int j=0;j<kk;j++){av[i][j]=L[r][C[j]];aold[i][j]=pos[pid][av[i][j]];}
        for(int j=0;j<kk;j++)pos[pid][av[i][j]]=aold[i][(j-d+kk)%kk];}
      else {pid=pidx[s][r];for(int j=0;j<kk;j++){av[i][j]=L[s][C[j]];aold[i][j]=pos[pid][av[i][j]];}
        for(int j=0;j<kk;j++)pos[pid][av[i][j]]=aold[i][(j+d)%kk];}
      aoldt[i]=tval[pid]; nsum+=ct(pid); osum+=aoldt[i];
    }
    long long delta=nsum-osum;
    int acc = (delta>=0)||(rndd()<exp((double)delta/T));
    if(acc){
      for(int i=0;i<na;i++){int r=ar[i],s=as[i];int pid=(r<s)?pidx[r][s]:pidx[s][r];tval[pid]=ct(pid);}
      total+=delta;
      for(int i=0;i<kk;i++){int r=R[i];int tmp[3];for(int j=0;j<kk;j++)tmp[j]=L[r][C[j]];for(int j=0;j<kk;j++)L[r][C[j]]=tmp[(j+d)%kk];}
      if(total>bestTotal){bestTotal=total;memcpy(bestL,L,sizeof(L));saveme();lastImp=it;fprintf(stderr,"it=%lld total=%lld T=%.3f\n",it,total,T);}
    } else {
      for(int i=0;i<na;i++){int r=ar[i],s=as[i];int pid=(r<s)?pidx[r][s]:pidx[s][r];for(int j=0;j<kk;j++)pos[pid][av[i][j]]=aold[i][j];}
    }
  }
  fprintf(stderr,"done it=%lld best=%lld\n",it,bestTotal);
  saveme();
  return 0;
}
