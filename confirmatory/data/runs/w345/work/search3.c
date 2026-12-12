#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NN
#define NN 20
#endif
#define N NN
typedef unsigned char u8;
static u8 L[N][N], bestL[N][N], cur0[N][N];
static int bestScore=-1;
static unsigned rs=1;
static inline unsigned rnd(){ rs=rs*1103515245u+12345u; return rs>>8; }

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
  for(int s=0;s<t;s++){int r=R[s];
    for(int x=0;x<k;x++) L[r][C[x]]=sub[(s+1)%t][x];
  }
}
static void undoMove(int *R,int t,int *C,int k){
  u8 sub[4][N];
  for(int s=0;s<t;s++) for(int x=0;x<k;x++) sub[s][x]=L[R[s]][C[x]];
  for(int s=0;s<t;s++){int r=R[s];
    for(int x=0;x<k;x++) L[r][C[x]]=sub[(s+t-1)%t][x];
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
static void transpose(){ for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){u8 t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;} }
/* row-inverse conjugate: L'[r][s]=c where L[r][c]=s */
static void rowinv(){
  static u8 M[N][N];
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) M[r][L[r][c]]=c;
  memcpy(L,M,sizeof L);
}
static void colinv(){
  static u8 M[N][N];
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) M[L[r][c]][c]=r;
  memcpy(L,M,sizeof L);
}
static void randConj(){
  int k=rnd()%5;
  if(k==0) transpose(); else if(k==1) rowinv(); else if(k==2) colinv();
  else if(k==3){ transpose(); rowinv(); } else { rowinv(); transpose(); }
}
static void initCyclic(){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r+c)%N; }
static void initDihedral(){
  int m=N/2;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int ri=r%m, rk=r/m, ci=c%m, ck=c/m, ii,kk;
    if(rk==0&&ck==0){ ii=(ri+ci)%m; kk=0; }
    else if(rk==0&&ck==1){ ii=(ri+ci)%m; kk=1; }
    else if(rk==1&&ck==0){ ii=(ri-ci+2*m)%m; kk=1; }
    else { ii=(ri-ci+2*m)%m; kk=0; }
    L[r][c]=ii+m*kk;
  }
}
static void initRandom(){
  initCyclic();
  for(int it=0;it<300*N;it++){ int R[4],C[N],t,k; buildMove(R,&t,C,&k); applyMove(R,t,C,k); }
}

int main(int argc,char**argv){
  const char*out = argc>1?argv[1]:"/work/best.txt";
  long iters = argc>2?atol(argv[2]):2000000;
  rs = argc>3?(unsigned)atol(argv[3]):12345u;
  int initsel = argc>4?atoi(argv[4]):-1;
  int Lh = argc>5?atoi(argv[5]):5000;
  int conjp = argc>6?atoi(argv[6]):50; /* percent chance per plateau-event */

  if(initsel==0) initCyclic();
  else if(initsel==1) initDihedral();
  else if(initsel==2) initRandom();
  else { int k=rnd()%3; if(k==0)initCyclic(); else if(k==1)initDihedral(); else initRandom(); }

  int cur=total();
  checkBest(cur,out);
  long *hist = malloc(sizeof(long)*Lh);
  for(int i=0;i<Lh;i++) hist[i]=cur;
  long it=0; int hi=0;
  long sinceConj=0;
  while(it<iters){
    it++;
    int R[4],C[N],t,k;
    buildMove(R,&t,C,&k);
    memset(inR,0,sizeof inR);
    for(int a=0;a<t;a++) inR[R[a]]=1;
    int before=affectedSum(R,t);
    applyMove(R,t,C,k);
    int after=affectedSum(R,t);
    int nv=cur+after-before;
    if(nv>=hist[hi]){
      cur=nv;
      if(cur>bestScore) checkBest(cur,out);
    } else {
      undoMove(R,t,C,k);
    }
    if(cur>hist[hi]) hist[hi]=cur;
    hi++; if(hi==Lh) hi=0;
    sinceConj++;
    if(sinceConj>20000){
      sinceConj=0;
      if((int)(rnd()%100)<conjp){
        randConj();
        cur=total();
        if(cur>bestScore) checkBest(cur,out);
      } else if((int)(rnd()%100)<20){
        memcpy(L,bestL,sizeof L); cur=bestScore;
      }
    }
  }
  printf("best %d\n",bestScore);
  return 0;
}
