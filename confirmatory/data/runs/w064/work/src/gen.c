#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 4096
static int D[3], N;
static int stride[3];
static int adj[MAXN][6], deg[MAXN];
static int posv[MAXN], cnt[MAXN], p[MAXN], len;
static int curp[MAXN], curlen;
static int bestlen=0, bestp[MAXN];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static char *outpath; static double tlimit; static clock_t t0;
static double elapsed(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

void build(){
  N=D[0]*D[1]*D[2];
  stride[2]=1; stride[1]=D[2]; stride[0]=D[1]*D[2];
  for(int v=0;v<N;v++){ deg[v]=0;
    int c[3]; int t=v;
    c[0]=t/stride[0]; t%=stride[0]; c[1]=t/stride[1]; t%=stride[1]; c[2]=t;
    for(int k=0;k<3;k++){ if(D[k]<=1) continue;
      for(int d=-1;d<=1;d+=2){ int w=c[k]+d; if(w<0)w+=D[k]; if(w>=D[k])w-=D[k];
        int u=v+(w-c[k])*stride[k]; adj[v][deg[v]++]=u; } }
  }
}
void clearall(){ for(int i=0;i<N;i++){posv[i]=-1;cnt[i]=0;} len=0; }
static inline void addv(int w){ posv[w]=len; p[len++]=w; for(int i=0;i<deg[w];i++) cnt[adj[w][i]]++; }
static inline void remlast(){ int w=p[len-1]; len--; posv[w]=-1; for(int i=0;i<deg[w];i++) cnt[adj[w][i]]--; }
void savetofile(){
  char tmp[512]; snprintf(tmp,sizeof(tmp),"%s.tmp",outpath);
  FILE*f=fopen(tmp,"w"); if(!f) return;
  for(int i=0;i<bestlen;i++){ int v=bestp[i]; int c0=v/stride[0], r=v%stride[0], c1=r/stride[1], c2=r%stride[1];
    fprintf(f,"%d %d %d\n",c0,c1,c2); }
  fclose(f); rename(tmp,outpath);
}
int onward(int w){ int c=0; for(int i=0;i<deg[w];i++){int z=adj[w][i]; if(posv[z]==-1&&cnt[z]==0)c++;} return c; }
int grow(int heur){
  int added=0;
  while(len<N){
    int u=p[len-1]; int cand[6],nc=0;
    for(int i=0;i<deg[u];i++){ int w=adj[u][i]; if(posv[w]==-1&&cnt[w]==1) cand[nc++]=w; }
    if(!nc)break;
    int w;
    if(heur==0) w=cand[ri(nc)];
    else if(heur==1){ int bc=1<<30,nbt=0,pick[6]; for(int i=0;i<nc;i++){int o=onward(cand[i]); if(o<bc){bc=o;nbt=0;pick[nbt++]=cand[i];} else if(o==bc)pick[nbt++]=cand[i];} w=pick[ri(nbt)]; }
    else { int bc=-1,nbt=0,pick[6]; for(int i=0;i<nc;i++){int o=onward(cand[i]); if(o>bc){bc=o;nbt=0;pick[nbt++]=cand[i];} else if(o==bc)pick[nbt++]=cand[i];} w=pick[ri(nbt)]; }
    addv(w); added++;
  }
  return added;
}
int doinsert(){
  int tot=0,changed=1;
  while(changed){ changed=0;
    for(int w=0;w<N;w++){ if(posv[w]!=-1||cnt[w]!=2)continue;
      int a=-1,b=-1;
      for(int i=0;i<deg[w];i++){int z=adj[w][i]; if(posv[z]!=-1){ if(a<0)a=z; else b=z; }}
      if(a<0||b<0)continue;
      int ia=posv[a],ib=posv[b]; if(ia>ib){int t=ia;ia=ib;ib=t;}
      if(ib!=ia+1)continue;
      memmove(&p[ia+2],&p[ia+1],(len-ia-1)*sizeof(int));
      p[ia+1]=w; posv[w]=ia+1;
      for(int t=ia+2;t<=len;t++) posv[p[t]]=t;
      len++; for(int i=0;i<deg[w];i++) cnt[adj[w][i]]++;
      tot++; changed=1; break; }
  }
  return tot;
}
void reverse_path(){ for(int i=0;i<len/2;i++){int t=p[i];p[i]=p[len-1-i];p[len-1-i]=t;} for(int i=0;i<len;i++)posv[p[i]]=i; }
void record(){ if(len>bestlen){bestlen=len;memcpy(bestp,p,len*sizeof(int));savetofile();} }
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  tlimit=argc>2?atof(argv[2]):5.0;
  outpath=argc>3?argv[3]:"best.txt";
  int heur=argc>4?atoi(argv[4]):0;
  int K=argc>5?atoi(argv[5]):20;
  D[0]=argc>6?atoi(argv[6]):7; D[1]=argc>7?atoi(argv[7]):8; D[2]=argc>8?atoi(argv[8]):9;
  rs=seed*2654435761ULL+1234567ULL; if(!rs)rs=1; for(int i=0;i<10;i++)rnd();
  build(); t0=clock();
  long long iters=0;
  while(elapsed()<tlimit){
    clearall(); addv(ri(N)); grow(heur); doinsert(); record();
    curlen=len; memcpy(curp,p,len*sizeof(int));
    long long sinceimp=0;
    while(elapsed()<tlimit){
      iters++;
      if(ri(2))reverse_path();
      int k=1+ri(K); if(k>len-1)k=len-1;
      for(int i=0;i<k;i++)remlast();
      grow(heur);
      if(ri(2))reverse_path();
      grow(heur); doinsert();
      if(len>=curlen){curlen=len;memcpy(curp,p,len*sizeof(int));record();sinceimp=0;}
      else if(ri(100)<3){curlen=len;memcpy(curp,p,len*sizeof(int));sinceimp=0;}
      else { clearall(); for(int i=0;i<curlen;i++)addv(curp[i]); }
      sinceimp++;
      if(sinceimp>20000)break;
    }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  return 0;
}
