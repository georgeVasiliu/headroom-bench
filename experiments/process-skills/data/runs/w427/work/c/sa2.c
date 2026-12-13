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
int cnb[NC][4];
unsigned short cm[NC];
int deg[NCELL];
int m,P1,E;
static unsigned long long s0=1234567891234567ULL;
static inline unsigned long long rnd(){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return s0;}
static inline int rndi(int k){return (int)(rnd()%(unsigned long long)k);}
static inline double rndf(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static inline int pc(unsigned x){return __builtin_popcount(x);}
static inline int inS(int idx){return (cm[idx/9]>>(idx%9))&1;}
int evcol2(unsigned msk){int r=0;for(int z=0;z<9;z++){if((msk>>z&1)&&(msk>>((z+1)%9)&1))r++;}return r;}
// full recompute
void full(int*pm,int*pP1,int*pE){
  int mm=0,p1=0,ee=0;
  for(int c=0;c<NC;c++){mm+=pc(cm[c]);ee+=evcol2(cm[c]);
    for(int k=0;k<2;k++){int c2=cnb[c][k]; if(c2>c)ee+=pc(cm[c]&cm[c2]);}}
  for(int i=0;i<NCELL;i++){deg[i]=0;}
  for(int c=0;c<NC;c++)for(int z=0;z<9;z++)if(cm[c]>>z&1){
    int d=0;
    if(cm[c]>>((z+1)%9)&1)d++;
    if(cm[c]>>((z+8)%9)&1)d++;
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
    deg[c*9+z]=d; if(d>2)p1+=d-2;
  }
  *pm=mm;*pP1=p1;*pE=ee;
}
int bestm=0; unsigned short bmask[NC];
// walk path from mask, returns count
int walk(unsigned short*M,int*out){
  int st=-1;
  for(int c=0;c<NC&&st<0;c++)for(int z=0;z<9;z++)if(M[c]>>z&1){
    int d=0;
    if(M[c]>>((z+1)%9)&1)d++;
    if(M[c]>>((z+8)%9)&1)d++;
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(M[c2]>>z&1)d++;}
    if(d<=1){st=c*9+z;break;}
  }
  if(st<0)return 0;
  int prev=-1,cur=st,cnt=0;
  while(cur>=0){
    out[cnt++]=cur;
    int c=cur/9,z=cur%9;
    int cand[6],nc2=0;
    if(M[c]>>((z+1)%9)&1)cand[nc2++]=c*9+((z+1)%9);
    if(M[c]>>((z+8)%9)&1)cand[nc2++]=c*9+((z+8)%9);
    for(int k=0;k<4;k++){int c2=cnb[c][k]; if(M[c2]>>z&1)cand[nc2++]=c2*9+z;}
    int nxt=-1;
    for(int i=0;i<nc2;i++)if(cand[i]!=prev){nxt=cand[i];break;}
    prev=cur;cur=nxt;
  }
  return cnt;
}
void save(const char*fn,int*path,int n){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++){int c=path[i]/9,z=path[i]%9;fprintf(f,"%d %d %d\n",cx[c],cy[c],z);}
  fclose(f);
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){cidx[x][y]=x*NY+y;cx[x*NY+y]=x;cy[x*NY+y]=y;}
  for(int c=0;c<NC;c++){int x=cx[c],y=cy[c];
    cnb[c][0]=cidx[(x+1)%NX][y];cnb[c][1]=cidx[(x+NX-1)%NX][y];
    cnb[c][2]=cidx[x][(y+1)%NY];cnb[c][3]=cidx[x][(y+NY-1)%NY];}
  long iters=argc>1?atol(argv[1]):20000000;
  double LAM=argc>2?atof(argv[2]):3.0;
  int seedinit=argc>3?atoi(argv[3]):0;
  if(argc>4)s0=atoi(argv[4])*2654435761ULL+12345;
  memset(cm,0,sizeof(cm));
  if(seedinit==1){
    for(int c=0;c<NC;c++){int s=(4*cx[c]+5*cy[c])%9; unsigned msk=0; for(int i=0;i<4;i++)msk|=1u<<((s+i)%9); cm[c]=msk;}
  } else cm[0]=1;
  full(&m,&P1,&E);
  double T0=1.5;
  int curf=m-(int)(LAM*(P1+abs(E-(m-1))));
  int path[600];
  for(long it=0;it<iters;it++){
    double T=T0*(1.0-(double)it/iters)+0.12;
    int c=rndi(NC);
    unsigned short old=cm[c],nw;
    int r=rndi(100);
    if(r<50)nw=old^(1u<<rndi(9));
    else if(r<80){int s=rndi(9),len=1+rndi(8);unsigned msk=0;for(int i=0;i<len;i++)msk|=1u<<((s+i)%9);nw=msk;}
    else if(r<92){int s=rndi(9),len=1+rndi(4);unsigned msk=0;for(int i=0;i<len;i++)msk|=1u<<((s+i)%9);
      int s2=(s+len+1+rndi(3))%9,len2=1+rndi(3);for(int i=0;i<len2;i++)msk|=1u<<((s2+i)%9);nw=msk;}
    else {int c2=cnb[c][rndi(4)];int sh=rndi(9);unsigned msk=0;
      for(int z=0;z<9;z++)if(cm[c2]>>z&1)msk|=1u<<((z+sh)%9);nw=msk;}
    if(nw==old)continue;
    int dm=pc(nw)-pc(old);
    int dE=evcol2(nw)-evcol2(old);
    for(int k=0;k<4;k++){int c2=cnb[c][k]; dE+=pc(nw&cm[c2])-pc(old&cm[c2]);}
    int dP1=0;
    unsigned short diff=old^nw;
    for(int z=0;z<9;z++){
      int o=(old>>z)&1,n=(nw>>z)&1;
      if(o==n)continue;
      int oldd=deg[c*9+z];
      if(o&&oldd>2)dP1-=oldd-2;
      int d=0;
      if(nw>>((z+1)%9)&1)d++;
      if(nw>>((z+8)%9)&1)d++;
      for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
      deg[c*9+z]=d;
      if(n&&d>2)dP1+=d-2;
    }
    for(int k=0;k<4;k++){int c2=cnb[c][k];
      for(int z=0;z<9;z++)if(diff>>z&1){
        int idx=c2*9+z;int oldd=deg[idx];
        if(cm[c2]>>z&1){if(oldd>2)dP1-=oldd-2;}
        int d=oldd+(((nw>>z)&1)?1:-1);
        deg[idx]=d;
        if(cm[c2]>>z&1){if(d>2)dP1+=d-2;}
      }}
    int nP1=P1+dP1,nE=E+dE,nm=m+dm;
    if(it%500000==0&&it>0){int fm,fp,fe;full(&fm,&fp,&fe); if(fm!=m||fp!=P1||fe!=E){printf("MISMATCH it=%ld inc(%d,%d,%d) full(%d,%d,%d)\n",it,m,P1,E,fm,fp,fe);fflush(stdout);}}
    int newf=nm-(int)(LAM*(nP1+abs(nE-(nm-1))));
    if(newf>=curf||rndf()<exp((double)(newf-curf)/T)){
      cm[c]=nw;m=nm;E=nE;P1=nP1;curf=newf;
      if(P1==0&&E==m-1&&m>bestm){
        int n=walk(cm,path);
        if(n==m){bestm=m;memcpy(bmask,cm,sizeof(cm));save("/work/c/sa2_best.txt",path,n);}
      }
    } else {
      for(int z=0;z<9;z++){
        int o=(old>>z)&1,n=(nw>>z)&1;
        if(o==n)continue;
        int d=0;
        if(old>>((z+1)%9)&1)d++;
        if(old>>((z+8)%9)&1)d++;
        for(int k=0;k<4;k++){int c2=cnb[c][k]; if(cm[c2]>>z&1)d++;}
        deg[c*9+z]=d;
      }
      for(int k=0;k<4;k++){int c2=cnb[c][k];
        for(int z=0;z<9;z++)if(diff>>z&1){deg[c2*9+z]+=(((old>>z)&1)?1:-1);}}
    }
  }
  printf("SA2 best %d\n",bestm);
  return 0;
}
