#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define A 7
#define B 8
#define C 9
#define N (A*B*C)
int nb[N][6];
int pos[N], adjIn[N];
int buf[N]; int head, plen;
int best[N], blen;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int ID(int x,int y,int z){return (x*B+y)*C+z;}
static inline int V(int i){return buf[(head+i)%N];}
void save(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){int id=best[i];int z=id%C;int y=(id/C)%B;int x=id/(B*C);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static inline void addBack(int w){ buf[(head+plen)%N]=w; pos[w]=plen; plen++; for(int j=0;j<6;j++)adjIn[nb[w][j]]++; }
static inline void addFront(int w){ head=(head-1+N)%N; buf[head]=w; for(int i=1;i<plen+1;i++)pos[buf[(head+i)%N]]=i; plen++; pos[w]=0; for(int j=0;j<6;j++)adjIn[nb[w][j]]++; }
static inline void remBack(){ plen--; int w=buf[(head+plen)%N]; pos[w]=-1; for(int j=0;j<6;j++)adjIn[nb[w][j]]--; }
static inline void remFront(){ int w=buf[head]; head=(head+1)%N; plen--; pos[w]=-1; for(int i=0;i<plen;i++)pos[buf[(head+i)%N]]=i; for(int j=0;j<6;j++)adjIn[nb[w][j]]--; }
static inline int candCount(int e,int other){ int n=0; for(int j=0;j<6;j++){int w=nb[e][j]; if(pos[w]<0&&adjIn[w]==1&&w!=other)n++;} return n; }
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int K = argc>2?atoi(argv[2]):8;
  int PW = argc>3?atoi(argv[3]):90;   // percent warnsdorff
  rs = argc>4?strtoull(argv[4],0,10):12345;
  for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){
    int id=ID(x,y,z),k=0;
    nb[id][k++]=ID((x+1)%A,y,z);nb[id][k++]=ID((x+A-1)%A,y,z);
    nb[id][k++]=ID(x,(y+1)%B,z);nb[id][k++]=ID(x,(y+B-1)%B,z);
    nb[id][k++]=ID(x,y,(z+1)%C);nb[id][k++]=ID(x,y,(z+C-1)%C);
  }
  memset(pos,-1,sizeof pos); memset(adjIn,0,sizeof adjIn);
  blen=0; head=0; plen=0;
  clock_t t0=clock();
  long long iter=0;
  int s=rnd()%N; addBack(s);
  while(1){
    int c1[6],n1=0,c2[6],n2=0;
    int e1=V(plen-1), e2=V(0);
    for(int j=0;j<6;j++){int w=nb[e1][j]; if(pos[w]<0&&adjIn[w]==1)c1[n1++]=w;}
    if(plen>1)for(int j=0;j<6;j++){int w=nb[e2][j]; if(pos[w]<0&&adjIn[w]==1)c2[n2++]=w;}
    if(n1+n2==0){
      iter++;
      if(plen>blen){blen=plen;for(int i=0;i<plen;i++)best[i]=V(i);save();fprintf(stderr,"best %d iter %lld t=%.2f\n",blen,iter,(double)(clock()-t0)/CLOCKS_PER_SEC);}
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
      // backtrack
      if((rnd()%100)<3){ while(plen>0)remBack(); addBack(rnd()%N); continue; }
      int k=1+rnd()%K;
      if(k>=plen)k=plen-1; if(k<1)k=1;
      int fromFront=rnd()&1;
      for(int i=0;i<k;i++){ if(fromFront)remFront(); else remBack(); }
      continue;
    }
    int w; int side;
    if(n1&&n2) side=rnd()&1; else side=(n1?0:1);
    int *cc = side?c2:c1; int nn=side?n2:n1;
    if((int)(rnd()%100)<PW){
      int bm=99,bi=0,cnt=0;
      for(int j=0;j<nn;j++){
        int t=cc[j];
        // temporarily add t
        pos[t]=plen; for(int q=0;q<6;q++)adjIn[nb[t][q]]++;
        int other = side? V(0):V(plen-1);
        int e = t; int m=0;
        for(int q=0;q<6;q++){int u=nb[e][q]; if(pos[u]<0&&adjIn[u]==1&&u!=other)m++;}
        // also count other end options
        int m2=0; for(int q=0;q<6;q++){int u=nb[other][q]; if(pos[u]<0&&adjIn[u]==1&&u!=e)m2++;}
        int tot=m+m2;
        pos[t]=-1; for(int q=0;q<6;q++)adjIn[nb[t][q]]--;
        if(tot<bm){bm=tot;bi=j;cnt=1;} else if(tot==bm){cnt++;}
      }
      // pick among ties
      int pick=rnd()%cnt, idx=-1;
      for(int j=0;j<nn;j++){ /* recompute tot */ }
      // simpler: rescan
      int seen=0;
      for(int j=0;j<nn;j++){
        int t=cc[j];
        pos[t]=plen; for(int q=0;q<6;q++)adjIn[nb[t][q]]++;
        int other = side? V(0):V(plen-1);
        int m=0; for(int q=0;q<6;q++){int u=nb[t][q]; if(pos[u]<0&&adjIn[u]==1&&u!=other)m++;}
        int m2=0; for(int q=0;q<6;q++){int u=nb[other][q]; if(pos[u]<0&&adjIn[u]==1&&u!=t)m2++;}
        int tot=m+m2;
        pos[t]=-1; for(int q=0;q<6;q++)adjIn[nb[t][q]]--;
        if(tot==bm){ if(seen==pick){idx=j;break;} seen++; }
      }
      w=cc[idx];
    } else w=cc[rnd()%nn];
    if(side==0)addBack(w); else addFront(w);
  }
  printf("final best %d iters %lld\n",blen,iter);
  return 0;
}
