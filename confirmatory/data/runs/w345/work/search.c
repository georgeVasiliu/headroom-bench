#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20
typedef unsigned char u8;
static u8 L[N][N], bestL[N][N];
static int bestScore=-1;
static unsigned rs=1;
static inline unsigned rnd(){ rs=rs*1103515245u+12345u; return rs>>8; }
static inline double rndf(){ return (rnd()&0xFFFFFF)/16777216.0; }

static int pair2(const u8*a,const u8*b){
  int p[N],cnt=0;
  for(int c=0;c<N;c++) p[b[c]]=c;
  for(int c=0;c<N;c++){ int d=p[a[c]]; if(d>c && p[a[d]]==c) cnt++; }
  return cnt;
}
static int total(){int t=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)t+=pair2(L[i],L[j]);return t;}

static int inR[N];
static int affectedSum(int *R,int t){
  int s=0;
  for(int a=0;a<t;a++){int i=R[a];
    for(int j=0;j<N;j++) if(!inR[j]) s+=pair2(L[i],L[j]);
  }
  for(int a=0;a<t;a++)for(int b=a+1;b<t;b++) s+=pair2(L[R[a]],L[R[b]]);
  return s;
}

/* build a random move: row set R (size t) and column set C (union of orbits) */
static int buildMove(int *R,int *t,int *C,int *k){
  *t = 2 + (int)(rnd()%3);
  int used[N]; memset(used,0,sizeof used);
  for(int a=0;a<*t;a++){int r; do{r=rnd()%N;}while(used[r]); used[r]=1; R[a]=r;}
  int base=R[0];
  int posbase[N]; for(int c=0;c<N;c++) posbase[L[base][c]]=c;
  int perm[4][N];
  for(int a=1;a<*t;a++){ int r=R[a]; for(int c=0;c<N;c++) perm[a][c]=posbase[L[r][c]]; }
  int orb[N]; for(int c=0;c<N;c++) orb[c]=-1;
  int nOrb=0;
  for(int c=0;c<N;c++) if(orb[c]<0){
    int stack[N],sp=0; stack[sp++]=c; orb[c]=nOrb;
    while(sp){int x=stack[--sp];
      for(int a=1;a<*t;a++){int y=perm[a][x]; if(orb[y]<0){orb[y]=nOrb; stack[sp++]=y;}}
    }
    nOrb++;
  }
  int o1 = (int)(rnd()%nOrb);
  int cnt=0;
  for(int c=0;c<N;c++) if(orb[c]==o1) C[cnt++]=c;
  if(rnd()%3==0 && nOrb>1){ int o2=(int)(rnd()%nOrb); if(o2!=o1) for(int c=0;c<N;c++) if(orb[c]==o2) C[cnt++]=c; }
  *k=cnt;
  return 1;
}

static void applyMove(int *R,int t,int *C,int k){
  u8 sub[4][N];
  for(int s=0;s<t;s++) for(int x=0;x<k;x++) sub[s][x]=L[R[s]][C[x]];
  for(int s=0;s<t;s++){int r=R[s], r2=R[(s+1)%t];
    for(int x=0;x<k;x++) L[r][C[x]]=sub[(s+1)%t][x];
    (void)r2;
  }
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++) fprintf(f,"%d%s",bestL[i][j], j+1<N?" ":"\n");}
  fclose(f);
}

static void checkBest(int sc,const char*path){
  if(sc>bestScore){ bestScore=sc; memcpy(bestL,L,sizeof L); saveBest(path); }
}

/* ---------- inits ---------- */
static void initCyclic(){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r+c)%N; }
static void initDihedral(){
  /* elements: 0..9 = a^i, 10..19 = a^i b ; order 20 dihedral */
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int ri=r%10, rk=r/10, ci=c%10, ck=c/10;
    int ii,kk;
    if(rk==0&&ck==0){ ii=(ri+ci)%10; kk=0; }
    else if(rk==0&&ck==1){ ii=(ri+ci)%10; kk=1; }
    else if(rk==1&&ck==0){ ii=(ri-ci+20)%10; kk=1; }
    else { ii=(ri-ci+20)%10; kk=0; }
    L[r][c]=ii+10*kk;
  }
}
static void initZ2xZ2xZ5(){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int ri=r/4, ra=r%4, ci=c/4, ca=c%4;
    L[r][c]=((ri+ci)%5)*4 + (ra^ca);
  }
}
static void initC2xD10(){
  /* C2 x D10 : index = 2*g + z */
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int g1=r/2,z1=r%2,g2=c/2,z2=c%2;
    int ri=g1%10, rk=g1/10, ci=g2%10, ck=g2/10, ii,kk;
    if(rk==0&&ck==0){ ii=(ri+ci)%10; kk=0; }
    else if(rk==0&&ck==1){ ii=(ri+ci)%10; kk=1; }
    else if(rk==1&&ck==0){ ii=(ri-ci+20)%10; kk=1; }
    else { ii=(ri-ci+20)%10; kk=0; }
    L[r][c]=2*(ii+10*kk)+(z1^z2);
  }
}
static void initRandom(){
  /* random latin square via random row-by-row with backtrack-free greedy+repair: use cyclic then scramble with moves */
  initCyclic();
  for(int it=0;it<20000;it++){
    int R[4],C[N],t,k;
    buildMove(R,&t,C,&k);
    applyMove(R,t,C,k);
  }
}

static void transpose(){
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){u8 t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
}

int main(int argc,char**argv){
  const char*out = argc>1?argv[1]:"/work/best.txt";
  double T0 = argc>2?atof(argv[2]):1.5;
  double cool = argc>3?atof(argv[3]):0.99995;
  long iters = argc>4?atol(argv[4]):2000000;
  rs = argc>5?(unsigned)atol(argv[5]):12345u;
  int initsel = argc>6?atoi(argv[6]):-1;

  double T=T0;
  if(initsel==0) initCyclic();
  else if(initsel==1) initDihedral();
  else if(initsel==2) initZ2xZ2xZ5();
  else if(initsel==3) initC2xD10();
  else if(initsel==4) initRandom();
  else { int k=rnd()%5; if(k==0)initCyclic(); else if(k==1)initDihedral(); else if(k==2)initZ2xZ2xZ5(); else if(k==3)initC2xD10(); else initRandom(); }

  int cur=total();
  checkBest(cur,out);
  for(long it=0; it<iters; it++){
    int R[4],C[N],t,k;
    buildMove(R,&t,C,&k);
    memset(inR,0,sizeof inR);
    for(int a=0;a<t;a++) inR[R[a]]=1;
    int before=affectedSum(R,t);
    applyMove(R,t,C,k);
    int after=affectedSum(R,t);
    int delta=after-before;
    if(delta>=0 || rndf() < exp(delta/T)){
      cur+=delta;
      if(cur>bestScore){ checkBest(cur,out); }
    } else {
      /* undo */
      /* apply reverse rotation: rotate the other way */
      u8 sub[4][N];
      for(int s=0;s<t;s++) for(int x=0;x<k;x++) sub[s][x]=L[R[s]][C[x]];
      for(int s=0;s<t;s++){ int r=R[s];
        for(int x=0;x<k;x++) L[r][C[x]]=sub[(s+t-1)%t][x];
      }
    }
    T*=cool;
    if(T<0.15){ T=T0; memcpy(L,bestL,sizeof L); cur=bestScore; }
    if(it%500000==499999 && rnd()%2==0){ transpose(); cur=total(); checkBest(cur,out); }
  }
  printf("best %d\n",bestScore);
  return 0;
}
