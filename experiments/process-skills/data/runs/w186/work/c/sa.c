#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N], rowinv[N][N], colinv[N][N];
static int kk[N][N];
static int total;
static int bestL[N][N], bestscore;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static double rndf(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int Lb[N][N], kkb[N][N], totalb;

static void build_inv(void){
  for(int i=0;i<N;i++)for(int a=0;a<N;a++)rowinv[i][L[i][a]]=a;
  for(int c=0;c<N;c++)for(int r=0;r<N;r++)colinv[c][L[r][c]]=r;
}
static inline int paircount(int i,int j){
  int cnt=0;
  for(int a=0;a<N;a++){int b=L[j][rowinv[i][a]]; if(b!=a && L[j][rowinv[i][b]]==a) cnt++;}
  return cnt/2;
}
static void fullrecompute(void){
  total=0;
  for(int i=0;i<N;i++){kk[i][i]=0;for(int j=i+1;j<N;j++){int v=paircount(i,j);kk[i][j]=kk[j][i]=v; total+=v;}}
}
static int vis[N], cyc[N][N], cyclen[N], ncyc, sel[N];
static void findcycles(int*perm){
  for(int i=0;i<N;i++)vis[i]=0;
  ncyc=0;
  for(int i=0;i<N;i++)if(!vis[i]){
    int c=0,x=i;
    while(!vis[x]){vis[x]=1;cyc[ncyc][c++]=x;x=perm[x];}
    cyclen[ncyc++]=c;
  }
}
static void choose_subset(void){
  while(1){
    int cnt=0,last=-1;
    for(int c=0;c<ncyc;c++){ sel[c]=(int)(rnd()&1); if(sel[c]){cnt++;last=c;} }
    if(cnt==0) continue;
    if(cnt==1 && cyclen[last]==2) continue;
    return;
  }
}
/* row trade: swap entries of rows i,j in a union of cycles */
static int rowtrade(int i,int j){
  int perm[N],cols[N],nc=0;
  for(int a=0;a<N;a++)perm[a]=L[j][rowinv[i][a]];
  findcycles(perm);
  choose_subset();
  for(int c=0;c<ncyc;c++) if(sel[c]) for(int t=0;t<cyclen[c];t++){ int a=cyc[c][t]; cols[nc++]=rowinv[i][a]; }
  for(int t=0;t<nc;t++){int c=cols[t]; int t2=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t2;}
  for(int t=0;t<nc;t++){int c=cols[t]; rowinv[i][L[i][c]]=c; rowinv[j][L[j][c]]=c;}
  int delta=0;
  for(int x=0;x<N;x++){ if(x==i||x==j)continue;
    int ni=paircount(i,x), nj=paircount(j,x);
    delta += ni-kk[i][x]+nj-kk[j][x];
    kk[i][x]=kk[x][i]=ni; kk[j][x]=kk[x][j]=nj;
  }
  int nij=paircount(i,j); delta+=nij-kk[i][j]; kk[i][j]=kk[j][i]=nij;
  total+=delta; return delta;
}
static int symtrade(int a,int b){
  int perm[N],rows[N],nr=0;
  for(int r=0;r<N;r++)perm[r]=colinv[rowinv[r][a]][b];
  findcycles(perm);
  choose_subset();
  for(int c=0;c<ncyc;c++) if(sel[c]) for(int t=0;t<cyclen[c];t++) rows[nr++]=cyc[c][t];
  for(int t=0;t<nr;t++){int r=rows[t]; int c1=rowinv[r][a], c2=rowinv[r][b];
    L[r][c1]=b; L[r][c2]=a; rowinv[r][a]=c2; rowinv[r][b]=c1; }
  for(int t=0;t<nr;t++){int r=rows[t]; colinv[rowinv[r][a]][a]=r; colinv[rowinv[r][b]][b]=r;}
  static char aff[N];
  for(int i=0;i<N;i++)aff[i]=0;
  for(int t=0;t<nr;t++)aff[rows[t]]=1;
  int delta=0;
  for(int i=0;i<N;i++){ if(!aff[i])continue;
    for(int j=i+1;j<N;j++){ if(!aff[j])continue;
      int v=paircount(i,j); delta+=v-kk[i][j]; kk[i][j]=kk[j][i]=v; }
  }
  total+=delta; return delta;
}
static void transposeL(void){
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
  build_inv(); fullrecompute();
}
static int valid(void){
  for(int i=0;i<N;i++){int s=0;for(int c=0;c<N;c++)s|=1<<L[i][c];if(s!=((1<<N)-1))return 0;}
  for(int c=0;c<N;c++){int s=0;for(int r=0;r<N;r++)s|=1<<L[r][c];if(s!=((1<<N)-1))return 0;}
  return 1;
}
static void saveL(const char*path,int A[N][N]){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int c=0;c<N;c++){if(c)fprintf(f," ");fprintf(f,"%d",A[i][c]);}fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10) : 12345;
  double timelim = argc>2? atof(argv[2]) : 30.0;
  int startmode = argc>3? atoi(argv[3]) : 0;
  clock_t t0=clock();
  if(startmode==0){
    for(int i=0;i<10;i++)for(int e=0;e<2;e++)for(int j=0;j<10;j++)for(int d=0;d<2;d++){
      int gi = (e==0)? (i+j)%10 : ((i-j)%10+10)%10;
      L[2*i+e][2*j+d] = 2*gi+(e^d);
    }
  } else {
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
    /* random isotopy */
    int pr[N],pc[N],ps[N];
    for(int i=0;i<N;i++){pr[i]=i;pc[i]=i;ps[i]=i;}
    for(int i=N-1;i>0;i--){int k=rndi(i+1);int t=pr[i];pr[i]=pr[k];pr[k]=t;}
    for(int i=N-1;i>0;i--){int k=rndi(i+1);int t=pc[i];pc[i]=pc[k];pc[k]=t;}
    for(int i=N-1;i>0;i--){int k=rndi(i+1);int t=ps[i];ps[i]=ps[k];ps[k]=t;}
    int T[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)T[i][j]=ps[(pr[i]+pc[j])%N];
    memcpy(L,T,sizeof(L));
  }
  build_inv(); fullrecompute();
  memcpy(bestL,L,sizeof(L)); bestscore=total;
  printf("init %d\n",total); fflush(stdout);
  saveL("/work/best.txt",bestL);
  double T0=1.5, T1=0.03;
  long long iters=0, acc=0;
  int sinceTranspose=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>timelim) break;
    double frac = el/timelim;
    double T = T0*pow(T1/T0,frac);
    memcpy(Lb,L,sizeof(L)); memcpy(kkb,kk,sizeof(kk)); totalb=total;
    int i=rndi(N), j=rndi(N);
    if(i==j) continue;
    if(j<i){int t=i;i=j;j=t;}
    int before=total;
    if(rnd()&1){ rowtrade(i,j); }
    else { int a=rndi(N),b=rndi(N); if(a==b) continue; symtrade(a,b); }
    iters++;
    int d=total-before;
    int ok=1;
    if(d<0){ double p=exp((double)d/T); if(rndf()>p) ok=0; }
    if(!ok){ memcpy(L,Lb,sizeof(L)); memcpy(kk,kkb,sizeof(kk)); total=totalb; build_inv(); }
    else acc++;
    if(++sinceTranspose>500){ transposeL(); sinceTranspose=0; }
    if(total>bestscore){ bestscore=total; memcpy(bestL,L,sizeof(L)); saveL("/work/best.txt",bestL); printf("best %d iters %lld t %.1f\n",total,iters,el); fflush(stdout);}
  }
  printf("final best %d iters %lld acc %lld\n",bestscore,iters,acc);
  saveL("/work/best.txt",bestL);
  return 0;
}
