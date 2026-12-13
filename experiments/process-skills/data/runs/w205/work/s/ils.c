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
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z); adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z); adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ); adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
int onpath[N],blocked[N],cnt0;
int pb[N+8], lo,hi;
int bestlen=0; int bestp[N];
double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static inline void addv(int v){onpath[v]=1;for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==0)cnt0--; blocked[w]++;}}
static inline void remv(int v){onpath[v]=0;for(int i=0;i<6;i++){int w=adj[v][i]; blocked[w]--; if(!onpath[w]&&blocked[w]==0)cnt0++;}}
void setpath(int m,int*P){
  memset(onpath,0,sizeof onpath);memset(blocked,0,sizeof blocked);cnt0=N;
  lo=hi=N/2+4; int s=P[0]; pb[lo]=s; onpath[s]=1; cnt0--; for(int i=0;i<6;i++){int w=adj[s][i]; if(blocked[w]==0)cnt0--; blocked[w]++;}
  for(int i=1;i<m;i++){int v=P[i]; hi++; pb[hi]=v; addv(v);}
}
void saveres(){
  memcpy(bestp,pb+lo,(hi-lo+1)*sizeof(int));
  FILE*f=fopen("best_ils.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestp[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  printf("len %d t %.2f\n",bestlen,now()-t0);fflush(stdout);
}
/* greedy extend with random tie-break; p = probability of random pick */
void grow(int pct){
  while(1){
    int cv[12],ct[12],nc=0;
    for(int e=0;e<2;e++){
      int ev=e?pb[hi]:pb[lo];
      for(int i=0;i<6;i++){int w=adj[ev][i];
        if(!onpath[w]&&blocked[w]==1){
          int t=0; for(int q=0;q<6;q++){int u=adj[w][q]; if(!onpath[u]&&blocked[u]==0)t++;}
          cv[nc]=w; ct[nc]=(t<<1)|e; nc++;
        }}
    }
    if(!nc) return;
    int pick=0;
    if((int)rr(100)<pct) pick=(int)rr(nc);
    else { int bt=100; for(int i=0;i<nc;i++){int t=ct[i]>>1; if(t<bt){bt=t;pick=i;}} 
           /* random among equals */
           int c2=0,idx2[12]; for(int i=0;i<nc;i++) if((ct[i]>>1)==bt) idx2[c2++]=i;
           pick=idx2[rr(c2)]; }
    int e=ct[pick]&1, v=cv[pick];
    if(e){hi++;pb[hi]=v;} else {lo--;pb[lo]=v;}
    addv(v);
  }
}
int main(int argc,char**argv){
  build();
  const char*fn=argc>1?argv[1]:"best_b2.txt";
  int iters=argc>2?atoi(argv[2]):1000000;
  if(argc>3) rs=atoll(argv[3])*2654435761ULL+99;
  int pct=argc>4?atoi(argv[4]):10;
  int maxtrunc=argc>5?atoi(argv[5]):25;
  int ndet=argc>6?atoi(argv[6]):2;
  FILE*f=fopen(fn,"r"); int m=0,P[N];
  while(fscanf(f,"%d %d %d",&P[m],&P[m+1],&P[m+2])==3){ /* wrong: need decode */ break;}
  fclose(f);
  /* read as x y z */
  f=fopen(fn,"r"); m=0; int x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ P[m++]=idx(x,y,z); }
  fclose(f);
  printf("loaded %d\n",m);
  bestlen=m; memcpy(bestp,P,m*sizeof(int)); saveres();
  t0=now();
  int curbest=m;
  for(int it=0;it<iters;it++){
    setpath(curbest,bestp);
    /* perturb */
    int np=1+(int)rr(ndet+1);
    for(int k=0;k<np;k++){
      int len=hi-lo+1;
      if(len<8) break;
      if(rr(2)==0){
        /* tail truncation */
        int t=1+(int)rr(maxtrunc); if(t>len/3) t=len/3; if(t<1)t=1;
        int e=rr(2);
        for(int i=0;i<t;i++){ if(e){remv(pb[hi]);hi--;} else {remv(pb[lo]);lo++;} }
      } else {
        /* detour at random interior position */
        int a=lo+1+(int)rr(len-3);
        int v=pb[a];
        remv(v);
        int cand[12],nc=0;
        int u1=pb[a-1],u2=pb[a+1];
        for(int i=0;i<6;i++){int w=adj[u1][i];
          if(w==v||onpath[w]||blocked[w]!=2) continue;
          int ok=0; for(int q=0;q<6;q++) if(adj[u2][q]==w){ok=1;break;}
          if(ok) cand[nc++]=w;
        }
        if(!nc){ addv(v); continue; }
        int w=cand[rr(nc)];
        pb[a]=w; addv(w);
      }
    }
    grow(pct);
    int len=hi-lo+1;
    if(len>curbest){ curbest=len; memcpy(bestp,pb+lo,len*sizeof(int)); bestlen=len; saveres(); }
    if(now()-t0>1e9) break;
  }
  printf("BEST %d t %.2f\n",bestlen,now()-t0);
  return 0;
}
