#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int nb[N][6];
int P[N], m;
unsigned char inS[N], cnt[N], baseS[N], baseCnt[N];
int addedU[N], addedV[N];
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;c[0]=x;c[1]=y;c[2]=z;}
int dist(int a,int b){int ca[3],cb[3];coords(a,ca);coords(b,cb);int d=0;int dim[3]={NX,NY,NZ};for(int k=0;k<3;k++){int t=abs(ca[k]-cb[k]);if(dim[k]-t<t)t=dim[k]-t;d+=t;}return d;}
void saveP(){
  FILE*f=fopen("/work/best_repair.txt","w");for(int i=0;i<m;i++){int c[3];coords(P[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);
  fprintf(stderr,"repair best %d\n",m);
}
// try one rollout with given p,q; returns 1 if improved and updated P
int rollout(int p,int q,int mode){
  // base S = A (P[0..p-1]) and B (P[m-q..m-1])
  memset(baseS,0,N); memset(baseCnt,0,N);
  for(int i=0;i<p;i++) baseS[P[i]]=1;
  for(int i=m-q;i<m;i++) baseS[P[i]]=1;
  for(int v=0;v<N;v++) if(baseS[v]) for(int k=0;k<6;k++) baseCnt[nb[v][k]]++;
  memcpy(inS,baseS,N); memcpy(cnt,baseCnt,N);
  int U=P[p-1], V=P[m-q];
  int lu=0,lv=0;
  int M=m-p-q;
  while(1){
    // scan candidates for U
    int normU[6], nnU=0; int joinU[6], njU=0;
    for(int k=0;k<6;k++){
      int w=nb[U][k];
      if(inS[w]) continue;
      if(cnt[w]==1){normU[nnU++]=w;}
      else if(cnt[w]==2){
        // check if V is neighbor
        int adjV=0; for(int t=0;t<6;t++) if(nb[w][t]==V) adjV=1;
        if(adjV) joinU[njU++]=w;
      }
    }
    int normV[6], nnV=0; int joinV[6], njV=0;
    for(int k=0;k<6;k++){
      int w=nb[V][k];
      if(inS[w]) continue;
      if(cnt[w]==1){normV[nnV++]=w;}
      else if(cnt[w]==2){
        int adjU=0; for(int t=0;t<6;t++) if(nb[w][t]==U) adjU=1;
        if(adjU) joinV[njV++]=w;
      }
    }
    // check improving joins
    // join at U: total = p + lu+1 + lv + q ; improvement if lu+1+lv > M
    for(int j=0;j<njU;j++){
      if(lu+1+lv > M){
        // construct new path
        int w=joinU[j];
        int newm=p + lu+1+lv + q;
        static int tmp[N]; int t=0;
        for(int i=0;i<p;i++) tmp[t++]=P[i];
        for(int i=0;i<lu;i++) tmp[t++]=addedU[i];
        tmp[t++]=w;
        for(int i=lv-1;i>=0;i--) tmp[t++]=addedV[i];
        tmp[t++]=V;
        for(int i=m-q+1;i<m;i++) tmp[t++]=P[i];
        if(t!=newm){fprintf(stderr,"BUG t %d newm %d\n",t,newm);exit(1);}
        memcpy(P,tmp,sizeof(int)*newm); m=newm; saveP();
        return 1;
      }
    }
    for(int j=0;j<njV;j++){
      if(lu+1+lv > M){
        int w=joinV[j];
        int newm=p + lu+1+lv + q;
        static int tmp[N]; int t=0;
        for(int i=0;i<p;i++) tmp[t++]=P[i];
        for(int i=0;i<lu;i++) tmp[t++]=addedU[i];
        for(int i=lv-1;i>=0;i--) tmp[t++]=addedV[i];
        tmp[t++]=w;
        // then V? Wait join at V: addedV includes w as last; path = A, addedU, reverse(addedV), V? 
        // Our formula: connector = addedU + reverse(addedV) + V, where addedV includes w.
        // So after reverse(addedV) (which starts with w), append V.
        tmp[t++]=V;
        for(int i=m-q+1;i<m;i++) tmp[t++]=P[i];
        if(t!=newm){fprintf(stderr,"BUG2 t %d newm %d\n",t,newm);exit(1);}
        memcpy(P,tmp,sizeof(int)*newm); m=newm; saveP();
        return 1;
      }
    }
    // otherwise extend normally
    int totalnorm=nnU+nnV;
    if(totalnorm==0) return 0;
    int front;
    if(nnU==0) front=1; else if(nnV==0) front=0; else front=rnd(2);
    int w;
    if(front==0){
      if(mode==0) w=normU[rnd(nnU)];
      else {
        // distance bias toward V with probability
        if(rnd(100)<40){
          int best=0,bd=9999;
          for(int j=0;j<nnU;j++){int d=dist(normU[j],V);if(d<bd){bd=d;best=j;}}
          w=normU[best];
        } else w=normU[rnd(nnU)];
      }
      addedU[lu++]=w; U=w;
    } else {
      if(mode==0) w=normV[rnd(nnV)];
      else {
        if(rnd(100)<40){
          int best=0,bd=9999;
          for(int j=0;j<nnV;j++){int d=dist(normV[j],U);if(d<bd){bd=d;best=j;}}
          w=normV[best];
        } else w=normV[rnd(nnV)];
      }
      addedV[lv++]=w; V=w;
    }
    inS[w]=1; for(int k=0;k<6;k++) cnt[nb[w][k]]++;
  }
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  // read P from best.txt
  FILE*f=fopen("/work/best.txt","r");
  m=0;int a,b,c;
  while(fscanf(f,"%d %d %d",&a,&b,&c)==3){P[m++]=idx(a,b,c);}
  fclose(f);
  fprintf(stderr,"loaded %d\n",m);
  double secs=argc>1?atof(argv[1]):20.0;
  rngstate^=(unsigned long long)time(NULL)*1000003ULL;
  clock_t t0=clock();
  long long it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    it++;
    // choose p,q with middle M
    if(m<10) break;
    int M=2+rnd(16);
    if(M>m-2) M=m-2;
    int p=1+rnd(m-M-1);
    int q=m-M-p;
    if(q<1) continue;
    rollout(p,q, (rnd(2)));
  }
  fprintf(stderr,"iters %lld final %d\n",it,m);
  return 0;
}
