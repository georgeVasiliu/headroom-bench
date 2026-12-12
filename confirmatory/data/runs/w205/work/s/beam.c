#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int adj[N][6];
static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z); adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z); adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ); adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
typedef struct { short path[N+4]; short lo,hi; unsigned char blocked[N]; unsigned char on[N]; int cnt0; } St;
int K=2000, scoremode=0;
int bestlen=0; short bestbuf[N];
double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void savec(int len,short*base,int lo){
  if(len>bestlen){bestlen=len;memcpy(bestbuf,base+lo,len*sizeof(short));
    printf("len %d t %.2f\n",len,now()-t0);fflush(stdout);
    FILE*f=fopen("best_beam.txt","w");
    for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
typedef struct{int s; short v; short e; int sc; unsigned key;} Cand;
int cmpC(const void*a,const void*b){const Cand*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return (x->key<y->key)?-1:(x->key>y->key);}
int main(int argc,char**argv){
  build();
  if(argc>1)K=atoi(argv[1]);
  if(argc>2)scoremode=atoi(argv[2]);
  if(argc>3)rngs=atoll(argv[3])*2654435761ULL+7;
  double tlim=argc>4?atof(argv[4]):30.0;
  t0=now();
  St*cur=malloc(sizeof(St)*K), *nxt=malloc(sizeof(St)*K);
  int nc=0;
  /* initial states: all starts (504) to keep symmetry-free; but that's > K, so random subset */
  for(int s=0;s<N&&nc<K;s++){
    St*S=&cur[nc++]; memset(S,0,sizeof(St)); S->lo=S->hi=N/2+2; S->path[S->lo]=s; S->on[s]=1;
    int c=N-1;
    for(int i=0;i<6;i++){int w=adj[s][i]; if(S->blocked[w]==0)c--; S->blocked[w]++;}
    S->cnt0=c;
  }
  int level=1;
  Cand*cd=malloc(sizeof(Cand)*K*12+16);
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
          int sc;
          if(scoremode==0) sc=newc;
          else if(scoremode==1) sc=newc*4-t;
          else sc=newc - (int)(rr(3));
          cd[ncd].s=i;cd[ncd].v=v;cd[ncd].e=e;cd[ncd].sc=sc;
          cd[ncd].key=(unsigned)(rr(1u<<30));
          ncd++;
        }
      }
      if(!hasmove) savec(len,S->path,S->lo);
    }
    if(ncd==0) break;
    qsort(cd,ncd,sizeof(Cand),cmpC);
    int take=ncd<K?ncd:K;
    for(int i=0;i<take;i++){
      St*S=&cur[cd[i].s]; St*D=&nxt[i];
      memcpy(D,S,sizeof(St));
      int v=cd[i].v;
      if(cd[i].e){D->hi++;D->path[D->hi]=v;}
      else {D->lo--;D->path[D->lo]=v;}
      D->on[v]=1;
      for(int q=0;q<6;q++){int w=adj[v][q]; if(!D->on[w]&&D->blocked[w]==0)D->cnt0--; D->blocked[w]++;}
    }
    St*tmp=cur;cur=nxt;nxt=tmp; nc=take; level++;
    if(now()-t0>tlim){printf("time up at level %d\n",level);break;}
    if(level%50==0){printf("level %d beam %d best %d t %.2f\n",level,nc,bestlen,now()-t0);fflush(stdout);}
  }
  printf("BEST %d at level %d t %.2f\n",bestlen,level,now()-t0);
  return 0;
}
