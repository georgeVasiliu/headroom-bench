#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 4096
int D0,D1,D2,N;
int nbc[MAXN], nb[MAXN][6];
int pos[MAXN], adjIn[MAXN];
int buf[MAXN]; int head, plen;
int best[MAXN], blen;
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int V(int i){return buf[(head+i)%N];}
void save(const char* fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<blen;i++){int id=best[i];int z=id%(D2);int y=(id/D2)%D1;int x=id/(D1*D2);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static inline void addBack(int w){ buf[(head+plen)%N]=w; pos[w]=plen; plen++; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]++; }
static inline void addFront(int w){ head=(head-1+N)%N; buf[head]=w; for(int i=1;i<=plen;i++)pos[buf[(head+i)%N]]=i; plen++; pos[w]=0; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]++; }
static inline void remBack(){ plen--; int w=buf[(head+plen)%N]; pos[w]=-1; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]--; }
static inline void remFront(){ int w=buf[head]; head=(head+1)%N; plen--; pos[w]=-1; for(int i=0;i<plen;i++)pos[buf[(head+i)%N]]=i; for(int j=0;j<nbc[w];j++)adjIn[nb[w][j]]--; }
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  double tl=atof(argv[4]); int K=atoi(argv[5]); int PW=atoi(argv[6]); rs=strtoull(argv[7],0,10);
  const char* out=argv[8];
  N=D0*D1*D2;
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int id=(x*D1+y)*D2+z,k=0; int c[3]={x,y,z};
    for(int d=0;d<3;d++){ if(dims[d]<=2)continue;
      int a[3]={x,y,z}; a[d]=(c[d]+1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
      a[d]=(c[d]+dims[d]-1)%dims[d]; nb[id][k++]=(a[0]*D1+a[1])*D2+a[2];
    }
    nbc[id]=k;
  }
  memset(pos,-1,sizeof pos); memset(adjIn,0,sizeof adjIn);
  blen=0; head=0; plen=0;
  clock_t t0=clock();
  long long iter=0;
  int s=rnd()%N; addBack(s);
  while(1){
    int c1[6],n1=0,c2[6],n2=0;
    int e1=V(plen-1), e2=V(0);
    for(int j=0;j<nbc[e1];j++){int w=nb[e1][j]; if(pos[w]<0&&adjIn[w]==1)c1[n1++]=w;}
    if(plen>1)for(int j=0;j<nbc[e2];j++){int w=nb[e2][j]; if(pos[w]<0&&adjIn[w]==1)c2[n2++]=w;}
    if(n1+n2==0){
      iter++;
      if(plen>blen){blen=plen;for(int i=0;i<plen;i++)best[i]=V(i);save(out);fprintf(stderr,"best %d iter %lld t=%.2f\n",blen,iter,(double)(clock()-t0)/CLOCKS_PER_SEC);}
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
      if((int)(rnd()%100)<3){ while(plen>0)remBack(); addBack(rnd()%N); continue; }
      int k=1+rnd()%K; if(k>=plen)k=plen-1; if(k<1)k=1;
      int fromFront=rnd()&1;
      for(int i=0;i<k;i++){ if(fromFront)remFront(); else remBack(); }
      continue;
    }
    int side; int *cc; int nn;
    if(n1&&n2){ side=rnd()&1; } else side=(n1?0:1);
    if(side==0){cc=c1;nn=n1;} else {cc=c2;nn=n2;}
    int w;
    if((int)(rnd()%100)<PW){
      int bm=999,pick=0,cnt=0;
      for(int j=0;j<nn;j++){
        int t=cc[j];
        pos[t]=plen; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]++;
        int other = side? V(0):V(plen-1);
        int m=0; for(int q=0;q<nbc[t];q++){int u=nb[t][q]; if(pos[u]<0&&adjIn[u]==1&&u!=other)m++;}
        int m2=0; for(int q=0;q<nbc[other];q++){int u=nb[other][q]; if(pos[u]<0&&adjIn[u]==1&&u!=t)m2++;}
        int tot=m+m2;
        pos[t]=-1; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]--;
        if(tot<bm){bm=tot;cnt=1;} else if(tot==bm)cnt++;
      }
      int r=rnd()%cnt, seen=0, idx=0;
      for(int j=0;j<nn;j++){
        int t=cc[j];
        pos[t]=plen; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]++;
        int other = side? V(0):V(plen-1);
        int m=0; for(int q=0;q<nbc[t];q++){int u=nb[t][q]; if(pos[u]<0&&adjIn[u]==1&&u!=other)m++;}
        int m2=0; for(int q=0;q<nbc[other];q++){int u=nb[other][q]; if(pos[u]<0&&adjIn[u]==1&&u!=t)m2++;}
        int tot=m+m2;
        pos[t]=-1; for(int q=0;q<nbc[t];q++)adjIn[nb[t][q]]--;
        if(tot==bm){ if(seen==r){idx=j;break;} seen++; }
      }
      w=cc[idx];
    } else w=cc[rnd()%nn];
    if(side==0)addBack(w); else addFront(w);
  }
  printf("final best %d iters %lld\n",blen,iter);
  return 0;
}
