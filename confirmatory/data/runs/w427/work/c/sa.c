#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NX 7
#define NY 8
#define NZ 9
#define NC 56
#define NCELL 504
int cidx[NX][NY];
int cx[NC],cy[NC];
int cnb[NC][4]; // 0:+x 1:-x 2:+y 3:-y
unsigned short cm[NC];
int deg[NCELL]; // deg[c*9+z]
int m,P1,E;
static unsigned long long s0=1234567891234567ULL;
static inline unsigned long long rnd(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return s0;}
static inline int rndi(int k){return (int)(rnd()%(unsigned long long)k);}
static inline double rndf(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static inline int pc(unsigned x){return __builtin_popcount(x);}
int evcol(unsigned msk){ // adjacent pairs within 9-cycle
  int r=pc(msk&((msk<<1)|(msk>>1)));
  // wrap: bits 8 and 0
  if((msk&1)&&(msk&256))r++;
  return r; // each internal edge counted twice? careful
}
// compute Ev for a column: count edges = number of z with bit z and bit z+1
int evcol2(unsigned msk){
  int r=0; for(int z=0;z<9;z++){int z2=(z+1)%9; if((msk>>z&1)&&(msk>>z2&1))r++;} return r;
}
int bestm=0; unsigned short bestm_mask[NC];
void save(const char*fn){
  // reconstruct path from bestm_mask: find an endpoint (deg<=1) and walk
  int deg2[NCELL]; memset(deg2,0,sizeof(deg2));
  int start=-1;
  for(int c=0;c<NC;c++)for(int z=0;z<9;z++)if(bestm_mask[c]>>z&1){
    int d=0;
    if(bestm_mask[c]>>((z+1)%9)&1)d++;
    if(bestm_mask[c]>>((z+8)%9)&1)d++;
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(bestm_mask[c2]>>z&1)d++;}
    deg2[c*9+z]=d;
    if(d<=1)start=c*9+z;
  }
  FILE*f=fopen(fn,"w");
  if(start<0){fclose(f);return;}
  int prev=-1,cur=start,cnt=0;
  while(cur>=0){
    int c=cur/9,z=cur%9;
    fprintf(f,"%d %d %d\n",cx[c],cy[c],z); cnt++;
    int nxt=-1;
    int cand[6],nc2=0;
    if(bestm_mask[c]>>((z+1)%9)&1)cand[nc2++]=c*9+((z+1)%9);
    if(bestm_mask[c]>>((z+8)%9)&1)cand[nc2++]=c*9+((z+8)%9);
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(bestm_mask[c2]>>z&1)cand[nc2++]=c2*9+z;}
    for(int i=0;i<nc2;i++)if(cand[i]!=prev){nxt=cand[i];break;}
    prev=cur;cur=nxt;
  }
  fclose(f);
  if(cnt!=bestm)printf("WARN path walk %d vs bestm %d\n",cnt,bestm);
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){cidx[x][y]=x*NY+y;cx[x*NY+y]=x;cy[x*NY+y]=y;}
  for(int c=0;c<NC;c++){int x=cx[c],y=cy[c];
    cnb[c][0]=cidx[(x+1)%NX][y];cnb[c][1]=cidx[(x+NX-1)%NX][y];
    cnb[c][2]=cidx[x][(y+1)%NY];cnb[c][3]=cidx[x][(y+NY-1)%NY];}
  long iters=argc>1?atol(argv[1]):20000000;
  double LAM=argc>2?atof(argv[2]):3.0;
  int seedinit=argc>3?atoi(argv[3]):0;
  memset(cm,0,sizeof(cm));
  if(seedinit==1){ // all arcs len4
    for(int c=0;c<NC;c++){int s=(4*cx[c]+5*cy[c])%9; unsigned msk=0; for(int i=0;i<4;i++)msk|=1u<<((s+i)%9); cm[c]=msk;}
  } else {
    cm[0]=1;
  }
  // init deg,P1,E
  memset(deg,0,sizeof(deg));
  for(int c=0;c<NC;c++)for(int z=0;z<9;z++)if(cm[c]>>z&1){
    int d=0;
    if(cm[c]>>((z+1)%9)&1)d++;
    if(cm[c]>>((z+8)%9)&1)d++;
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
    deg[c*9+z]=d;
  }
  m=0;P1=0;E=0;
  for(int c=0;c<NC;c++){m+=pc(cm[c]);E+=evcol2(cm[c]);
    for(int k=0;k<2;k++){int c2=cnb[c][k]; if(c2>c)E+=pc(cm[c]&cm[c2]);}}
  for(int i=0;i<NCELL;i++)if(deg[i]>2)P1+=deg[i]-2;
  double T=2.0;
  int curf=m-(int)(LAM*(P1+abs(E-(m-1))));
  long acc=0,imp=0;
  for(long it=0;it<iters;it++){
    T=2.0*(1.0-(double)it/iters)+0.15;
    int c=rndi(NC);
    unsigned short old=cm[c],nw;
    int r=rndi(100);
    if(r<55){ // toggle bit
      nw=old^(1u<<rndi(9));
    } else if(r<85){ // random arc
      int s=rndi(9),len=1+rndi(8); unsigned short msk=0;
      for(int i=0;i<len;i++)msk|=1u<<((s+i)%9); nw=msk;
    } else if(r<95){ // two arcs
      int s=rndi(9),len=1+rndi(4); unsigned short msk=0;
      for(int i=0;i<len;i++)msk|=1u<<((s+i)%9);
      int s2=(s+len+1+rndi(3))%9, len2=1+rndi(3);
      for(int i=0;i<len2;i++)msk|=1u<<((s2+i)%9); nw=msk;
    } else { // copy neighbor shifted
      int c2=cnb[c][rndi(4)]; int sh=rndi(9); unsigned short msk=0;
      for(int z=0;z<9;z++)if(cm[c2]>>z&1)msk|=1u<<((z+sh)%9); nw=msk;
    }
    if(nw==old)continue;
    // incremental update
    int dm=pc(nw)-pc(old);
    int dE=evcol2(nw)-evcol2(old);
    for(int k=0;k<4;k++){int c2=cnb[c][k]; dE+=pc(nw&cm[c2])-pc(old&cm[c2]);}
    // deg updates
    int dP1=0;
    // cells in column c: vertical part
    for(int z=0;z<9;z++){
      int o=(old>>z)&1, n=(nw>>z)&1;
      if(o==n)continue;
      int oldd=deg[c*9+z];
      if(oldd>2)dP1-=oldd-2;
      int d=0;
      if(nw>>((z+1)%9)&1)d++;
      if(nw>>((z+8)%9)&1)d++;
      for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
      deg[c*9+z]=d;
      if(d>2)dP1+=d-2;
    }
    // neighbor columns at bits that changed
    unsigned short diff=old^nw;
    for(int k=0;k<4;k++){int c2=cnb[c][k];
      for(int z=0;z<9;z++)if(diff>>z&1){
        int idx=c2*9+z; int oldd=deg[idx];
        if(oldd>2)dP1-=oldd-2;
        int d=oldd+(((nw>>z)&1)?1:-1);
        deg[idx]=d;
        if(d>2)dP1+=d-2;
      }}
    int nP1=P1+dP1, nE=E+dE, nm=m+dm;
    int newf=nm-(int)(LAM*(nP1+abs(nE-(nm-1))));
    if(newf>=curf||rndf()<exp((double)(newf-curf)/T)){
      cm[c]=nw;m=nm;E=nE;P1=nP1;curf=newf;acc++;
      if(P1==0&&E==m-1&&m>bestm){bestm=m;memcpy(bestm_mask,cm,sizeof(cm));save("/work/c/sa_best.txt");imp++;
        printf("it %ld best %d\n",it,bestm);fflush(stdout);}
    } else {
      // rollback deg
      for(int z=0;z<9;z++){
        int o=(old>>z)&1, n=(nw>>z)&1;
        if(o==n)continue;
        int d=0;
        if(old>>((z+1)%9)&1)d++;
        if(old>>((z+8)%9)&1)d++;
        for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
        deg[c*9+z]=d;
      }
      for(int k=0;k<4;k++){int c2=cnb[c][k];
        for(int z=0;z<9;z++)if(diff>>z&1){ deg[c2*9+z]+=(((old>>z)&1)?1:-1); }}
    }
  }
  printf("SA done best %d\n",bestm);
  return 0;
}
