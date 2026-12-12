#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

int L[N][N];
static int W[N][N][N][N];   /* W[c1][c2][a][b], a<b: #rows with pos(a)=c1,pos(b)=c2 */
int colmask[N];
int posn[N];

static unsigned long long rs = 0x243F6A8885A308D3ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static inline int wget(int ca,int cb,int a,int b){
  return (a<b)? W[ca][cb][a][b] : W[cb][ca][b][a];
}

int paircount(int r,int s){
  int tau[N];
  for(int c=0;c<N;c++) tau[L[r][c]]=L[s][c];
  int vis[N]; for(int i=0;i<N;i++) vis[i]=0;
  int cnt=0;
  for(int x=0;x<N;x++) if(!vis[x]){ int len=0,y=x; while(!vis[y]){vis[y]=1;y=tau[y];len++;} if(len==2)cnt++; }
  return cnt;
}
long totalcount(void){ long t=0; for(int r=0;r<N;r++) for(int s=r+1;s<N;s++) t+=paircount(r,s); return t; }

void buildW(void){
  memset(W,0,sizeof(W));
  for(int s=0;s<N;s++){
    int p[N]; for(int c=0;c<N;c++) p[L[s][c]]=c;
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) W[p[a]][p[b]][a][b]++;
  }
}
void addRowW(int r,int d){
  int p[N]; for(int c=0;c<N;c++) p[L[r][c]]=c;
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) W[p[a]][p[b]][a][b]+=d;
}
long rowobj(int r){
  int p[N]; for(int c=0;c<N;c++) p[L[r][c]]=c;
  long v=0;
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) v += W[p[b]][p[a]][a][b];
  return v;
}

void setcolmask(int r){
  for(int c=0;c<N;c++){ int m=0; for(int s=0;s<N;s++) if(s!=r) m|=1<<L[s][c]; colmask[c]=m; }
}

/* swap based optimisation of row r; W must be exact (includes row r) */
void opt_row(int r, double T, int iters){
  setcolmask(r);
  for(int c=0;c<N;c++) posn[L[r][c]]=c;
  for(int it=0;it<iters;it++){
    int c1=ri(N),c2=ri(N); if(c1==c2) continue;
    int a=L[r][c1], b=L[r][c2];
    if((colmask[c2]>>a)&1) continue;
    if((colmask[c1]>>b)&1) continue;
    int d = wget(c1,c2,a,b) - wget(c2,c1,a,b);
    for(int x=0;x<N;x++){
      if(x==a||x==b) continue;
      int px=posn[x];
      d += wget(px,c2,a,x) - wget(px,c1,a,x);
      d += wget(px,c1,b,x) - wget(px,c2,b,x);
    }
    if(d>0 || (T>0.0 && rndd() < exp((double)d/T))){
      L[r][c1]=b; L[r][c2]=a; posn[a]=c2; posn[b]=c1;
    }
  }
}

/* matching machinery for random feasible row */
static int allowed[N][N];
static int mcol[N];
static int used[N];
static int tryc(int c,int r);
static int orderA[N];
static int tryc(int c,int r){
  for(int k=0;k<N;k++){
    int a=orderA[k];
    if(!allowed[c][a]) continue;
    if(used[a]) continue;
    used[a]=1;
    if(mcol[a]==-1 || tryc(mcol[a],r)){ mcol[a]=c; return 1; }
  }
  return 0;
}
static void shuffle(int *v,int n){ for(int i=n-1;i>0;i--){int j=ri(i+1);int t=v[i];v[i]=v[j];v[j]=t;} }

int random_row(int r){
  setcolmask(r);
  for(int c=0;c<N;c++) for(int a=0;a<N;a++) allowed[c][a] = !((colmask[c]>>a)&1);
  for(int a=0;a<N;a++) mcol[a]=-1;
  int cols[N]; for(int c=0;c<N;c++) cols[c]=c; shuffle(cols,N);
  int ok=1;
  for(int k=0;k<N;k++){
    int c=cols[k];
    for(int a=0;a<N;a++) orderA[a]=a; shuffle(orderA,N);
    for(int a=0;a<N;a++) used[a]=0;
    if(!tryc(c,r)){ ok=0; break; }
  }
  if(!ok) return 0;
  for(int a=0;a<N;a++) L[r][mcol[a]]=a;
  return 1;
}

static void save(const char *fn,long sc){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(c)fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f); }
  fclose(f);
  FILE*g=fopen("/work/score.txt","w"); fprintf(g,"%ld\n",sc); fclose(g);
}

static void transpose(void){
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ int t=L[i][j]; L[i][j]=L[j][i]; L[j][i]=t; }
}

void init_dihedral(void){
  /* order 20: elements r^k (k=0..9) and r^k s ; use Z_10 x Z_2 semidirect with s r = r^{-1} s */
  /* index: 2*k -> r^k ; 2*k+1 -> r^k s */
  int i,j;
  for(i=0;i<N;i++) for(j=0;j<N;j++){
    int a1=i/2, a2=i%2, b1=j/2, b2=j%2;
    int k,o;
    if(a2==0){ k=(a1+b1)%10; o=b2; }
    else { k=(a1 - b1 + 10)%10; o=1-b2; }
    L[i][j]=2*k+o;
  }
}

void init_cyclic(void){
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 20.0;
  int seed = (argc>2)? atoi(argv[2]) : 1;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  clock_t t0=clock();
  init_dihedral();
  buildW();
  long cur=totalcount();
  long best=cur;
  save("/work/best.txt",best);
  fprintf(stderr,"start %ld\n",cur);
  int stale=0;
  double T=1.2;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    int ord[N]; for(int i=0;i<N;i++) ord[i]=i; shuffle(ord,N);
    for(int k=0;k<N;k++){ int r=ord[k]; addRowW(r,-1); opt_row(r,T,600); addRowW(r,+1); }
    transpose();
    for(int k=0;k<N;k++){ int r=ord[k]; addRowW(r,-1); opt_row(r,T,600); addRowW(r,+1); }
    transpose();
    cur=totalcount();
    if(cur>best){ best=cur; save("/work/best.txt",best); stale=0;
      fprintf(stderr,"best %ld t=%.1f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    else stale++;
    if(stale>3){
      /* perturb: replace a few rows by random feasible rows */
      int k=1+ri(4);
      for(int q=0;q<k;q++){ int r=ri(N); if(random_row(r)){ } }
      buildW(); cur=totalcount(); stale=0;
    }
  }
  fprintf(stderr,"final %ld best %ld\n",totalcount(),best);
  return 0;
}
