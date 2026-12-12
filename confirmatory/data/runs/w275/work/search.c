#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
typedef unsigned char u8;

static u8 L[N][N];
static int pc[N][N];
static unsigned long long rs;
static long S;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rn(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static inline int paircnt(const u8*a,const u8*b){
  int p[N];
  for(int c=0;c<N;c++) p[a[c]]=b[c];
  int cnt=0;
  for(int x=0;x<N;x++){int y=p[x]; if(y>x&&p[y]==x)cnt++;}
  return cnt;
}

static long recompute(void){
  long s=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int v=paircnt(L[i],L[j]); pc[i][j]=v; pc[j][i]=v; s+=v;}
  return s;
}

static void transpose(void){
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){u8 t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
}

/* -------- constructions -------- */
static void set_group(int n, int (*mul)(int,int)){
  for(int i=0;i<n;i++)for(int j=0;j<n;j++) L[i][j]=(u8)mul(i,j);
}
static int mul_d20(int a,int b){ /* a=k+10m */
  int k1=a%10,m1=a/10,k2=b%10,m2=b/10;
  int k = m1? ((k1-k2)%10+10)%10 : (k1+k2)%10;
  return k+10*((m1+m2)%2);
}
static int mul_cyc20(int a,int b){ return (a+b)%20; }
static int mul_z10z2(int a,int b){ /* a = i*2 + t  (i in Z10, t in Z2) */
  int i1=a/2,t1=a%2,i2=b/2,t2=b%2;
  return ((i1+i2)%10)*2 + ((t1+t2)%2);
}
static int mul_z4z5(int a,int b){ /* a = i + 5*u  (i in Z4? ) use Z2^2 x Z5 */
  int i1=a%4,u1=a/4,i2=b%4,u2=b/4;
  return ((i1^i2)) + 4*((u1+u2)%5);
}

/* random latin square by scrambling */
static void scramble(int iters){
  for(int it=0; it<iters; it++){
    int r1=rn(N), r2=rn(N); if(r1==r2) continue;
    int pos1[N], p[N], vis[N], cyc[N], cl;
    for(int c=0;c<N;c++) pos1[L[r1][c]]=c;
    for(int s=0;s<N;s++) p[s]=L[r2][pos1[s]];
    memset(vis,0,sizeof vis);
    /* collect cycles */
    int cs[20][20], clen[20], nc=0;
    for(int s=0;s<N;s++) if(!vis[s]){
      int len=0,t=s; while(!vis[t]){vis[t]=1;cs[nc][len++]=t;t=p[t];}
      if(len>=2){clen[nc]=len;nc++;}
    }
    if(!nc) continue;
    int sel[20]; int any=0;
    for(int k=0;k<nc;k++){ sel[k]=rn(2); any|=sel[k]; }
    if(!any) sel[rn(nc)]=1;
    (void)cl;(void)cyc;
    for(int k=0;k<nc;k++) if(sel[k]) for(int t=0;t<clen[k];t++){
      int c=pos1[cs[k][t]];
      u8 tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp;
    }
  }
}

static void write_sol(const char*path){
  FILE*f=fopen(path,"w");
  if(!f) return;
  for(int i=0;i<N;i++){
    for(int j=0;j<N;j++) fprintf(f,"%d%c",(int)L[i][j], j==N-1?'\n':' ');
  }
  fclose(f);
}

/* row move: swap rows r1,r2 on a union of cycles; returns delta */
static long rowmove(double T){
  int r1=rn(N), r2=rn(N); if(r1==r2) return 0;
  int pos1[N], p[N];
  for(int c=0;c<N;c++) pos1[L[r1][c]]=c;
  for(int s=0;s<N;s++) p[s]=L[r2][pos1[s]];
  int vis[N]; memset(vis,0,sizeof vis);
  int cs[20][20], clen[20], nc=0;
  for(int s=0;s<N;s++) if(!vis[s]){
    int len=0,t=s; while(!vis[t]){vis[t]=1;cs[nc][len++]=t;t=p[t];}
    if(len>=2){clen[nc]=len;nc++;}
  }
  if(!nc) return 0;
  int sel[20];
  int mode=rn(4);
  if(mode==0){ memset(sel,0,sizeof sel); sel[rn(nc)]=1; }
  else if(mode==1){ int any=0; for(int k=0;k<nc;k++){sel[k]=rn(2);any|=sel[k];} if(!any) sel[rn(nc)]=1; }
  else { for(int k=0;k<nc;k++) sel[k]=1; }
  u8 n1[N], n2[N];
  memcpy(n1,L[r1],N); memcpy(n2,L[r2],N);
  for(int k=0;k<nc;k++) if(sel[k]) for(int t=0;t<clen[k];t++){
    int c=pos1[cs[k][t]];
    n1[c]=L[r2][c]; n2[c]=L[r1][c];
  }
  long delta=0;
  for(int r=0;r<N;r++){
    if(r==r1||r==r2) continue;
    delta += paircnt(n1,L[r])+paircnt(n2,L[r]) - pc[r1][r] - pc[r2][r];
  }
  if(delta>=0 || rd()<exp((double)delta/T)){
    memcpy(L[r1],n1,N); memcpy(L[r2],n2,N);
    for(int r=0;r<N;r++){
      if(r==r1||r==r2) continue;
      int v=paircnt(L[r1],L[r]); pc[r1][r]=v; pc[r][r1]=v;
      v=paircnt(L[r2],L[r]); pc[r2][r]=v; pc[r][r2]=v;
    }
    S+=delta;
    return delta;
  }
  return 0;
}

/* symbol move: swap symbols s1,s2 on a union of cycles of induced row permutation */
static long symmove(double T){
  int s1=rn(N), s2=rn(N); if(s1==s2) return 0;
  int pos[N][N]; /* pos[r][s] */
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) pos[r][L[r][c]]=c;
  /* tau[r] = row r' with L[r'][pos[r][s1]] == s2 */
  int tau[N];
  for(int r=0;r<N;r++){
    int c=pos[r][s1];
    for(int r2=0;r2<N;r2++) if(L[r2][c]==s2){tau[r]=r2;break;}
  }
  int vis[N]; memset(vis,0,sizeof vis);
  int cs[20][20], clen[20], nc=0;
  for(int r=0;r<N;r++) if(!vis[r]){
    int len=0,t=r; while(!vis[t]){vis[t]=1;cs[nc][len++]=t;t=tau[t];}
    if(len>=2){clen[nc]=len;nc++;}
  }
  if(!nc) return 0;
  int sel[20];
  int mode=rn(3);
  if(mode==0){ memset(sel,0,sizeof sel); sel[rn(nc)]=1; }
  else if(mode==1){ int any=0; for(int k=0;k<nc;k++){sel[k]=rn(2);any|=sel[k];} if(!any) sel[rn(nc)]=1; }
  else { for(int k=0;k<nc;k++) sel[k]=1; }
  u8 saved[N][N];
  memcpy(saved,L,sizeof L);
  for(int k=0;k<nc;k++) if(sel[k]) for(int t=0;t<clen[k];t++){
    int r=cs[k][t];
    int c1=pos[r][s1], c2=pos[r][s2];
    L[r][c1]=(u8)s2; L[r][c2]=(u8)s1;
  }
  long ns=recompute();
  long delta=ns-S;
  if(delta>=0 || rd()<exp((double)delta/T)){ S=ns; return delta; }
  memcpy(L,saved,sizeof L); recompute();
  return 0;
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  const char*out = argc>3? argv[3] : "/work/best.txt";
  if(rs==0) rs=12345;
  clock_t t0=clock();
  long best=-1;
  long long iters=0;

  /* seeds */
  int nseed=5;
  for(int sd=0; sd<nseed; sd++){
    switch(sd){
      case 0: set_group(N,mul_d20); break;
      case 1: set_group(N,mul_cyc20); break;
      case 2: set_group(N,mul_z10z2); break;
      case 3: set_group(N,mul_z4z5); break;
      default: set_group(N,mul_cyc20); scramble(3000); break;
    }
    S=recompute();
    if(S>best){best=S; write_sol(out); printf("seed %d score %ld\n",sd,S); fflush(stdout);}
  }
  /* main search */
  double elapsed;
  int round=0;
  while(1){
    elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(elapsed>tlimit) break;
    round++;
    /* choose start */
    if(round%4==1) set_group(N,mul_d20);
    else { set_group(N,mul_cyc20); scramble(2000+rn(4000)); }
    if(round>1 && best>0 && rn(2)){ /* start from best + perturbation */
      FILE*f=fopen(out,"r");
      if(f){ for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v; if(fscanf(f,"%d",&v)!=1) v=0; L[i][j]=(u8)v;} fclose(f);}
      scramble(200+rn(1500));
    }
    S=recompute();
    double T0=2.5, T1=0.15;
    int steps=400000;
    for(int st=0; st<steps; st++){
      double frac=(double)st/steps;
      double T=T0*pow(T1/T0,frac);
      int m=rn(100);
      if(m<3) symmove(T);
      else { for(int k=0;k<40;k++) rowmove(T); iters+=40;
             if((st&63)==0){ transpose(); S=recompute(); } }
      if(S>best){ best=S; write_sol(out);
        elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
        printf("round %d step %d best %ld (t=%.1f)\n",round,st,best,elapsed); fflush(stdout);
      }
      if(((st&1023)==0) && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    }
  }
  printf("FINAL best %ld iters %lld\n",best,iters);
  return 0;
}
