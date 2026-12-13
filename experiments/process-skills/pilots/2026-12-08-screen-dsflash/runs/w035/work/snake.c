#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int adj[NV][6];
int pos[NV];
int buf[2*NV]; int lo,hi;
int best[NV], bestm;
int L[NV+8], R[NV+8]; int nL,nR;
int tmp[NV+8];

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}

void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), i=0;
    adj[v][i++]=vid((x+1)%NX,y,z);
    adj[v][i++]=vid((x+NX-1)%NX,y,z);
    adj[v][i++]=vid(x,(y+1)%NY,z);
    adj[v][i++]=vid(x,(y+NY-1)%NY,z);
    adj[v][i++]=vid(x,y,(z+1)%NZ);
    adj[v][i++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static inline int cntNbr(int w){int c=0;for(int t=0;t<6;t++)if(pos[adj[w][t]]>=0)c++;return c;}

void saveBest(){
  int m=hi-lo;
  if(m<=bestm)return;
  bestm=m;
  for(int i=0;i<m;i++)best[i]=buf[lo+i];
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<m;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
  fprintf(stderr,"best %d t=%.1f\n",bestm,(double)clock()/CLOCKS_PER_SEC);fflush(stderr);
}

void greedy(int s){
  memset(pos,-1,sizeof(pos));
  lo=NV;hi=NV;
  buf[hi]=s;pos[s]=hi;hi++;
  while(1){
    int cand[12],which[12],nc=0;
    for(int e=0;e<2;e++){
      int v=e?buf[hi-1]:buf[lo];
      for(int k=0;k<6;k++){int w=adj[v][k];if(pos[w]<0&&cntNbr(w)==1){cand[nc]=w;which[nc]=e;nc++;}}
    }
    if(!nc)break;
    int c=rnd(nc),w=cand[c],e=which[c];
    if(e){buf[hi]=w;pos[w]=hi;hi++;}
    else{buf[lo-1]=w;pos[w]=lo-1;lo--;}
  }
}

/* grow one side simply (no join); side 0 = L, 1 = R */
int growSimple(int side){
  int *A = side? R : L;
  int *nA = side? &nR : &nL;
  int e = A[*nA-1];
  int cand[6], nc=0;
  for(int k=0;k<6;k++){int w=adj[e][k]; if(pos[w]<0 && cntNbr(w)==1) cand[nc++]=w;}
  if(!nc) return 0;
  int w=cand[rnd(nc)];
  pos[w]=0; A[*nA]=w; (*nA)++;
  return 1;
}

/* returns 0 stuck, 1 grew, 2 joined. joinSide set to side that grew. */
int joinSide;
int tryStep(int side){
  int *A = side? R : L;
  int *nA = side? &nR : &nL;
  int otherEnd = side? L[nL-1] : R[nR-1];
  int e = A[*nA-1];
  int cand[6], nc=0, joinv=-1;
  for(int k=0;k<6;k++){
    int w=adj[e][k];
    if(pos[w]>=0) continue;
    int c=0, oth=-1;
    for(int t=0;t<6;t++){int u=adj[w][t]; if(pos[u]>=0){c++; oth=u;}}
    if(c==1) cand[nc++]=w;
    else if(c==2 && oth==otherEnd) joinv=w;
  }
  if(joinv>=0){
    A[*nA]=joinv; (*nA)++;
    joinSide=side;
    return 2;
  }
  if(nc==0) return 0;
  int w=cand[rnd(nc)];
  pos[w]=0; A[*nA]=w; (*nA)++;
  return 1;
}

/* returns new length in tmp, or -1 */
int doLNS(){
  int M=hi-lo;
  if(M<6) return -1;
  int a=rnd(M);            /* 0..M-1 left part size */
  int b=a+1+rnd(M-a);      /* a+1..M */
  nL=a; for(int i=0;i<a;i++) L[i]=buf[lo+i];
  nR=M-b; for(int i=0;i<nR;i++) R[i]=buf[hi-1-i];
  for(int i=a;i<b;i++) pos[buf[lo+i]]=-1;
  int ok=0, joined=0;
  if(nR==0){
    while(growSimple(0));
    ok=1;
  } else if(nL==0){
    while(growSimple(1));
    ok=1;
  } else {
    while(1){
      int side=rnd(2);
      int r=tryStep(side);
      if(r==2){ joined=1; ok=1; break; }
      if(r==1) continue;
      r=tryStep(1-side);
      if(r==2){ joined=1; ok=1; break; }
      if(r==1) continue;
      break;
    }
  }
  int res=-1;
  if(ok){
    int nm=0;
    if(joined){
      if(joinSide==0){
        /* L + w + reverse(R) ; w already appended to L */
        for(int i=0;i<nL;i++) tmp[nm++]=L[i];
        for(int i=nR-1;i>=0;i--) tmp[nm++]=R[i];
      } else {
        for(int i=0;i<nR;i++) tmp[nm++]=R[i];
        for(int i=nL-1;i>=0;i--) tmp[nm++]=L[i];
      }
    } else if(nR==0){
      for(int i=0;i<nL;i++) tmp[nm++]=L[i];
    } else {
      for(int i=nR-1;i>=0;i--) tmp[nm++]=R[i];
    }
    res=nm;
  }
  memset(pos,-1,sizeof(pos));
  for(int i=lo;i<hi;i++)pos[buf[i]]=i;
  return res;
}

void extendEnds(){
  int ch=1;
  while(ch){
    ch=0;
    int e=buf[hi-1],cand[6],nc=0;
    for(int k=0;k<6;k++){int w=adj[e][k];if(pos[w]<0&&cntNbr(w)==1)cand[nc++]=w;}
    if(nc){int w=cand[rnd(nc)];buf[hi]=w;pos[w]=hi;hi++;ch=1;}
    e=buf[lo];nc=0;
    for(int k=0;k<6;k++){int w=adj[e][k];if(pos[w]<0&&cntNbr(w)==1)cand[nc++]=w;}
    if(nc){int w=cand[rnd(nc)];buf[lo-1]=w;pos[w]=lo-1;lo--;ch=1;}
  }
}

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0;
  build();
  rs^=(unsigned long long)time(NULL)*2654435761u;
  clock_t t0=clock();
  bestm=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim*0.12){
    greedy(rnd(NV));
    saveBest();
  }
  lo=NV;hi=NV;
  for(int i=0;i<bestm;i++){buf[hi]=best[i];hi++;}
  memset(pos,-1,sizeof(pos));
  for(int i=lo;i<hi;i++)pos[buf[i]]=i;
  fprintf(stderr,"init done best=%d\n",bestm);fflush(stderr);

  double T=1.0;
  long iters=0, succ=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    int oldm=hi-lo;
    int nm=doLNS();
    iters++;
    if(nm>0){
      succ++;
      int accept=0;
      if(nm>=oldm) accept=1;
      else if(exp((nm-oldm)/T) > (double)(xr()%1000000)/1000000.0) accept=1;
      if(accept){
        lo=NV;hi=NV;
        for(int i=0;i<nm;i++){buf[hi]=tmp[i];hi++;}
        memset(pos,-1,sizeof(pos));
        for(int i=lo;i<hi;i++)pos[buf[i]]=i;
        extendEnds();
        if(hi-lo>bestm) saveBest();
      }
    }
    T*=0.99995;
    if(T<0.15)T=0.15;
  }
  fprintf(stderr,"iters %ld succ %ld best %d\n",iters,succ,bestm);
  return 0;
}
