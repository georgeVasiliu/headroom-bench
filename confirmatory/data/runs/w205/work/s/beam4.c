#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int adj[N][6]; int dirn[N][6];
static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}
unsigned long long rd[6], P;
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k]=idx((x+1)%NX,y,z);dirn[v][k++]=0; adj[v][k]=idx((x+NX-1)%NX,y,z);dirn[v][k++]=1;
    adj[v][k]=idx(x,(y+1)%NY,z);dirn[v][k++]=2; adj[v][k]=idx(x,(y+NY-1)%NY,z);dirn[v][k++]=3;
    adj[v][k]=idx(x,y,(z+1)%NZ);dirn[v][k++]=4; adj[v][k]=idx(x,y,(z+NZ-1)%NZ);dirn[v][k++]=5;
  }
  for(int i=0;i<6;i++) rd[i]=xr();
  P=xr()|1;
}
typedef struct { short path[N+4]; short lo,hi; unsigned char blocked[N]; unsigned char on[N]; int cnt0;
  unsigned long long hsf,hsr,plen; } St;
int K=20000;
int bestlen=0; short bestbuf[N];
double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void savec(int len,short*base,int lo){
  if(len>bestlen){bestlen=len;memcpy(bestbuf,base+lo,len*sizeof(short));
    printf("len %d t %.2f\n",len,now()-t0);fflush(stdout);
    FILE*f=fopen("best_b4.txt","w");
    for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
typedef struct{int s; short v; short e; int sc; unsigned long long key;} Cand;
int cmpC(const void*a,const void*b){const Cand*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return (x->key<y->key)?-1:(x->key>y->key);}
static inline void addv(St*S,int v){S->on[v]=1;for(int q=0;q<6;q++){int w=adj[v][q]; if(!S->on[w]&&S->blocked[w]==0)S->cnt0--; S->blocked[w]++;}}
static inline void remv(St*S,int v){S->on[v]=0;for(int q=0;q<6;q++){int w=adj[v][q]; S->blocked[w]--; if(!S->on[w]&&S->blocked[w]==0)S->cnt0++;}}
int main(int argc,char**argv){
  build();
  if(argc>1)K=atoi(argv[1]);
  if(argc>2)rs=atoll(argv[2])*2654435761ULL+7;
  double tlim=argc>3?atof(argv[3]):30.0;
  t0=now();
  St*cur=malloc(sizeof(St)*K), *nxt=malloc(sizeof(St)*K);
  int nc=0;
  for(int s=0;s<N&&nc<K;s++){
    St*S=&cur[nc++]; memset(S,0,sizeof(St)); S->lo=S->hi=N/2+2; S->path[S->lo]=s; S->on[s]=1;
    int c=N-1;
    for(int i=0;i<6;i++){int w=adj[s][i]; if(S->blocked[w]==0)c--; S->blocked[w]++;}
    S->cnt0=c; S->hsf=0;S->hsr=0;S->plen=1;
  }
  int level=1;
  Cand*cd=malloc(sizeof(Cand)*(size_t)K*12+16);
  int htsz=1; while(htsz<4*K) htsz<<=1;
  unsigned long long*ht=malloc(sizeof(unsigned long long)*htsz);
  while(nc>0){
    int ncd=0;
    for(int i=0;i<nc;i++){
      St*S=&cur[i]; int len=S->hi-S->lo+1;
      int hasmove=0;
      for(int e=0;e<2;e++){
        int ev = e? S->path[S->hi] : S->path[S->lo];
        for(int j=0;j<6;j++){
          int v=adj[ev][j];
          if(S->on[v]||S->blocked[v]!=1) continue;
          hasmove=1;
          int t=0;
          for(int q=0;q<6;q++){int w=adj[v][q]; if(!S->on[w]&&S->blocked[w]==0)t++;}
          int newc=S->cnt0-t;
          unsigned long long hf,hr;
          unsigned long long dd=rd[dirn[ev][j]];
          if(e){hf=S->hsf+dd*S->plen; hr=S->hsr*P+dd;}
          else {hf=S->hsf*P+dd; hr=S->hsr+dd*S->plen;}
          cd[ncd].s=i;cd[ncd].v=v;cd[ncd].e=e;cd[ncd].sc=newc;
          cd[ncd].key=(hf*0x9E3779B97F4A7C15ULL)^(hr*0xC2B2AE3D27D4EB4FULL);
          ncd++;
        }
      }
      if(!hasmove) savec(len,S->path,S->lo);
    }
    if(ncd==0) break;
    qsort(cd,ncd,sizeof(Cand),cmpC);
    memset(ht,0,sizeof(unsigned long long)*htsz);
    int take=0;
    for(int i=0;i<ncd&&take<K;i++){
      unsigned long long k2=cd[i].key;
      unsigned hh=(unsigned)(k2*0x9E3779B97F4A7C15ULL>>40)&(htsz-1);
      int dup=0;
      while(ht[hh]){ if(ht[hh]==k2+1){dup=1;break;} hh=(hh+1)&(htsz-1);}
      if(dup) continue;
      ht[hh]=k2+1;
      St*S=&cur[cd[i].s]; St*Dd=&nxt[take++];
      memcpy(Dd,S,sizeof(St));
      int v=cd[i].v;
      unsigned long long dd=rd[dirn[cd[i].e? S->path[S->hi]:S->path[S->lo]][0]];
      /* recompute direction properly */
      int ev = cd[i].e? S->path[S->hi] : S->path[S->lo];
      int dj=0; for(int q=0;q<6;q++) if(adj[ev][q]==v){dj=q;break;}
      dd=rd[dirn[ev][dj]];
      if(cd[i].e){Dd->hi++;Dd->path[Dd->hi]=v; Dd->hsf=S->hsf+dd*S->plen; Dd->hsr=S->hsr*P+dd;}
      else {Dd->lo--;Dd->path[Dd->lo]=v; Dd->hsf=S->hsf*P+dd; Dd->hsr=S->hsr+dd*S->plen;}
      Dd->plen=S->plen*P;
      addv(Dd,v);
    }
    St*tmp=cur;cur=nxt;nxt=tmp; nc=take; level++;
    if(now()-t0>tlim){printf("timeup level %d\n",level);break;}
    if(level%40==0){printf("level %d beam %d best %d t %.2f\n",level,nc,bestlen,now()-t0);fflush(stdout);}
  }
  printf("BEST %d at level %d t %.2f\n",bestlen,level,now()-t0);
  return 0;
}
