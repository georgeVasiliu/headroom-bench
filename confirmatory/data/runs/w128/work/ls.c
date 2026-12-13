#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int kk[N][N];
static int total;
static int pos2[N];

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int pairk(int i,int j){
  static int pos[N];
  int c,cnt=0;
  for(c=0;c<N;c++) pos[L[i][c]]=c;
  for(c=0;c<N;c++){
    int a=L[i][c], b=L[j][c];
    if(a<b && L[j][pos[b]]==a) cnt++;
  }
  return cnt;
}
static void recompute_all(void){
  int i,j; total=0;
  for(i=0;i<N;i++)for(j=i+1;j<N;j++){ kk[i][j]=pairk(i,j); total+=kk[i][j]; }
}

static void write_sol(const char*fn){
  FILE*f=fopen(fn,"w"); int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ fprintf(f,"%d%c",L[i][j], j==N-1?'\n':' '); } }
  fclose(f);
}

static void read_sol(const char*fn){
  FILE*f=fopen(fn,"r"); int i,j;
  if(!f){ fprintf(stderr,"no file %s\n",fn); exit(1);}
  for(i=0;i<N;i++)for(j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){ fprintf(stderr,"read err\n"); exit(1);}
  fclose(f);
}

/* constructions */
static void build_v4z5(void){
  /* rows/cols/symbols = (I in Z5, a in Z2^2) ; entry = (I+J, a+b) */
  int I,a,J,b,i=0,j;
  for(I=0;I<5;I++)for(a=0;a<4;a++){
    j=0;
    for(J=0;J<5;J++)for(b=0;b<4;b++){ L[i][j] = ((I+J)%5)*4 + (a^b); j++; }
    i++;
  }
}
static void build_cyclic(void){
  int i,j; for(i=0;i<N;i++)for(j=0;j<N;j++) L[i][j]=(i+j)%N;
}

static int cyc[N][N], cycLen[N], vis[N];
static int old1[N], old2[N], oth[N];

static int try_move(int r1,int r2,double T,double rnd01){
  int c,i,ncyc=0;
  for(c=0;c<N;c++) pos2[L[r2][c]]=c;
  memset(vis,0,sizeof(vis));
  for(c=0;c<N;c++){
    if(!vis[c]){
      int len=0,x=c;
      while(!vis[x]){ vis[x]=1; cyc[ncyc][len++]=x; x=pos2[L[r1][x]]; }
      cycLen[ncyc]=len; ncyc++;
    }
  }
  /* collect candidate cycles with len>=2 */
  int cand[N], nc=0;
  for(i=0;i<ncyc;i++) if(cycLen[i]>=2) cand[nc++]=i;
  if(nc==0) return 0;
  int pick = cand[(int)(rnd01*nc)];
  if(pick>=nc) pick=nc-1;
  int ci = cand[pick];
  int len = cycLen[ci];
  /* swap */
  for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
  /* recompute affected pairs */
  int delta=0, m=0;
  for(c=0;c<N;c++) if(c!=r1 && c!=r2){
    oth[m]=c;
    int lo = r1<c?r1:c, hi = r1<c?c:r1; old1[m]=kk[lo][hi];
    lo = r2<c?r2:c; hi = r2<c?c:r2; old2[m]=kk[lo][hi];
    m++;
  }
  int n12 = pairk(r1<r2?r1:r2, r1<r2?r2:r1);
  int old12 = kk[r1<r2?r1:r2][r1<r2?r2:r1];
  int ntot = n12;
  for(c=0;c<m;c++){
    int cc=oth[c];
    int a = pairk(r1<cc?r1:cc, r1<cc?cc:r1);
    int b = pairk(r2<cc?r2:cc, r2<cc?cc:r2);
    ntot += a+b;
  }
  int otot = old12; for(c=0;c<m;c++) otot += old1[c]+old2[c];
  delta = ntot - otot;
  int accept = (delta>=0) || (rnd01 < exp((double)delta/T));
  /* note rnd01 used for both picks; fine for now (deterministic-ish but ok) */
  if(accept){
    kk[r1<r2?r1:r2][r1<r2?r2:r1]=n12;
    for(c=0;c<m;c++){
      int cc=oth[c];
      kk[r1<cc?r1:cc][r1<cc?cc:r1]=pairk(r1<cc?r1:cc, r1<cc?cc:r1);
      kk[r2<cc?r2:cc][r2<cc?cc:r2]=pairk(r2<cc?r2:cc, r2<cc?cc:r2);
    }
    total += delta;
    return 1;
  } else {
    for(i=0;i<len;i++){ int cc=cyc[ci][i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
    return 0;
  }
}

int main(int argc,char**argv){
  const char* out = argc>1?argv[1]:"/work/best.txt";
  int seed = argc>2?atoi(argv[2]):1;
  double tlimit = argc>3?atof(argv[3]):30.0;
  int initmode = argc>4?atoi(argv[4]):1;
  srand(seed);
  if(initmode==1) build_v4z5(); else if(initmode==2) build_cyclic();
  else if(initmode==3) read_sol("/work/init.txt");
  recompute_all();
  printf("init score %d\n",total);
  int best=total;
  static int Lbest[N][N];
  memcpy(Lbest,L,sizeof(L));
  write_sol(out);
  double t0=now();
  long iters=0;
  double T=2.0;
  double Tmin=0.02;
  while(1){
    double el = now()-t0;
    if(el>tlimit) break;
    T = 2.0*pow(Tmin/2.0, el/tlimit);
    int r1=rand()%N, r2=rand()%N;
    if(r1==r2) continue;
    if(r1>r2){int t=r1;r1=r2;r2=t;}
    double u = (rand()+0.5)/2147483648.0;
    try_move(r1,r2,T,u);
    iters++;
    if(total>best){
      best=total; memcpy(Lbest,L,sizeof(L)); write_sol(out);
      printf("t=%.1f it=%ld score %d\n",el,iters,best); fflush(stdout);
    }
    if((iters&0xFFFFF)==0){ /* periodic report */
      printf("t=%.1f it=%ld cur=%d best=%d\n",el,iters,total,best); fflush(stdout);
    }
  }
  printf("final best %d iters %ld\n",best,iters);
  return 0;
}
