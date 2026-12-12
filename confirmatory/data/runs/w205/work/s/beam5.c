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
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}
unsigned long long rnd[N],rende[N],rndf[N];
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z); adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z); adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ); adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  for(int i=0;i<N;i++){rnd[i]=xr();rende[i]=xr();rndf[i]=xr();}
}
typedef struct { short path[N+4]; short lo,hi; unsigned char blocked[N]; unsigned char on[N]; int cnt0,cnt1; unsigned long long h; } St;
static inline void addv(St*S,int v){
  S->cnt1--; /* v was blocked==1 and !on */
  S->on[v]=1;
  for(int q=0;q<6;q++){int w=adj[v][q]; int b=S->blocked[w];
    if(!S->on[w]){ if(b==0){S->cnt0--;S->cnt1++;} else if(b==1){S->cnt1--;} }
    S->blocked[w]=b+1;}
}
static inline void remv(St*S,int v){
  for(int q=0;q<6;q++){int w=adj[v][q]; int b=S->blocked[w]-1; S->blocked[w]=b;
    if(!S->on[w]){ if(b==0){S->cnt0++;S->cnt1--;} else if(b==1){S->cnt1++;} }}
  S->on[v]=0;
  if(S->blocked[v]==0) S->cnt0++; else if(S->blocked[v]==1) S->cnt1++;
}
int K=20000, scoremode=0, noise=0;
int bestlen=0; short bestbuf[N];
double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void savec(int len,short*base,int lo){
  if(len>bestlen){bestlen=len;memcpy(bestbuf,base+lo,len*sizeof(short));
    printf("len %d t %.2f\n",len,now()-t0);fflush(stdout);
    FILE*f=fopen("best_b2.txt","w");
    for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
typedef struct{int s; short v; short e; int sc; unsigned long long key;} Cand;
int cmpC(const void*a,const void*b){const Cand*x=a,*y=b; if(x->sc!=y->sc) return y->sc-x->sc; return (x->key<y->key)?-1:(x->key>y->key);}
int main(int argc,char**argv){
  build();
  if(argc>1)K=atoi(argv[1]);
  if(argc>2)scoremode=atoi(argv[2]);
  if(argc>3)rs=atoll(argv[3])*2654435761ULL+7;
  double tlim=argc>4?atof(argv[4]):30.0;
  if(argc>5)noise=atoi(argv[5]);
  for(int i=0;i<N;i++){rnd[i]=xr();rende[i]=xr();rndf[i]=xr();}
  t0=now();
  St*cur=malloc(sizeof(St)*K), *nxt=malloc(sizeof(St)*K);
  int nc=0;
  for(int s=0;s<N&&nc<K;s++){
    St*S=&cur[nc++]; memset(S,0,sizeof(St)); S->lo=S->hi=N/2+2; S->path[S->lo]=s; S->on[s]=1;
    int c=N-1;
    for(int i=0;i<6;i++){int w=adj[s][i]; if(S->blocked[w]==0)c--; S->blocked[w]++;}
    S->cnt0=c; S->h=rnd[s]; S->cnt1=0; for(int i2=0;i2<N;i2++) if(!S->on[i2]&&S->blocked[i2]==1)S->cnt1++;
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
          int sc;
          if(scoremode==0) sc=newc;
          else if(scoremode==1) sc=newc*8+ (S->cnt1+1);
          else sc=newc*8+ (S->cnt1+1)*4;
          if(scoremode>=3){
            /* 2-ply: best cnt0 after a second move */
            if(e){S->hi++;S->path[S->hi]=v;} else {S->lo--;S->path[S->lo]=v;}
            addv(S,v);
            int b2=-1;
            for(int e2=0;e2<2;e2++){int ev2=e2?S->path[S->hi]:S->path[S->lo];
              for(int q2=0;q2<6;q2++){int w2=adj[ev2][q2]; if(S->on[w2]||S->blocked[w2]!=1)continue;
                int t2=0; for(int q3=0;q3<6;q3++){int u2=adj[w2][q3]; if(!S->on[u2]&&S->blocked[u2]==0)t2++;}
                int c2=S->cnt0-t2; if(c2>b2)b2=c2; }}
            remv(S,v); if(e)S->hi--; else S->lo++;
            sc = (b2<0? newc: b2);
          }
          if(noise) sc += (int)(rr(noise));
          cd[ncd].s=i;cd[ncd].v=v;cd[ncd].e=e;cd[ncd].sc=sc;
          cd[ncd].key=xr();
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
      St*S=&cur[cd[i].s];
      int v=cd[i].v;
      unsigned long long key=S->h^rnd[v];
      int e1,e2;
      if(cd[i].e){e1=S->path[S->lo];e2=v;} else {e1=v;e2=S->path[S->hi];}
      unsigned long long k2=key^rende[e1]^rndf[e2];
      unsigned hh=(unsigned)(k2*0x9E3779B97F4A7C15ULL>>40)&(htsz-1);
      int dup=0;
      while(ht[hh]){ if(ht[hh]==k2+1){dup=1;break;} hh=(hh+1)&(htsz-1);}
      if(dup) continue;
      ht[hh]=k2+1;
      St*D=&nxt[take++];
      memcpy(D,S,sizeof(St));
      if(cd[i].e){D->hi++;D->path[D->hi]=v;} else {D->lo--;D->path[D->lo]=v;}
      D->on[v]=1;
      for(int q=0;q<6;q++){int w=adj[v][q]; if(!D->on[w]&&D->blocked[w]==0)D->cnt0--; D->blocked[w]++;}
      D->h=key;
    }
    St*tmp=cur;cur=nxt;nxt=tmp; nc=take; level++;
    if(now()-t0>tlim){printf("timeup level %d\n",level);break;}
    if(level%50==0){printf("level %d beam %d best %d t %.2f\n",level,nc,bestlen,now()-t0);fflush(stdout);}
  }
  printf("BEST %d at level %d t %.2f\n",bestlen,level,now()-t0);
  return 0;
}
