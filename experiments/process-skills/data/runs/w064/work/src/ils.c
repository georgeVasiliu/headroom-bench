#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 1024
static int D[3], N, stride[3];
static int adj[MAXN][6], deg[MAXN];
static int posv[MAXN], cnt[MAXN], p[MAXN], len;
static int inB[MAXN], Bdeg[MAXN];
static int bestlen=0, bestp[MAXN];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static char *outpath; static double tlimit; static clock_t t0;
static double elapsed(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static int isadj(int a,int b){ for(int i=0;i<deg[a];i++) if(adj[a][i]==b) return 1; return 0; }
void build(){
  N=D[0]*D[1]*D[2]; stride[2]=1; stride[1]=D[2]; stride[0]=D[1]*D[2];
  for(int v=0;v<N;v++){ deg[v]=0; int c[3],t=v;
    c[0]=t/stride[0]; t%=stride[0]; c[1]=t/stride[1]; t%=stride[1]; c[2]=t;
    for(int k=0;k<3;k++){ if(D[k]<=1) continue;
      for(int d=-1;d<=1;d+=2){ int w=c[k]+d; if(w<0)w+=D[k]; if(w>=D[k])w-=D[k];
        adj[v][deg[v]++]=v+(w-c[k])*stride[k]; } } }
}
static void clearall(){ for(int i=0;i<N;i++){posv[i]=-1;cnt[i]=0;} len=0; }
static inline void addv(int w){ posv[w]=len; p[len++]=w; for(int i=0;i<deg[w];i++) cnt[adj[w][i]]++; }
static inline void remlast(){ int w=p[len-1]; len--; posv[w]=-1; for(int i=0;i<deg[w];i++) cnt[adj[w][i]]--; }
void savetofile(){ char tmp[512]; snprintf(tmp,sizeof(tmp),"%s.tmp",outpath);
  FILE*f=fopen(tmp,"w"); if(!f) return;
  for(int i=0;i<bestlen;i++){ int v=bestp[i]; int c0=v/stride[0], r=v%stride[0], c1=r/stride[1], c2=r%stride[1];
    fprintf(f,"%d %d %d\n",c0,c1,c2); } fclose(f); rename(tmp,outpath); }
void record(){ if(len>bestlen){ bestlen=len; memcpy(bestp,p,len*sizeof(int)); savetofile(); } }
int onward(int w){ int c=0; for(int i=0;i<deg[w];i++){int z=adj[w][i]; if(posv[z]==-1&&cnt[z]==0)c++;} return c; }
int grow(int heur){
  int added=0;
  while(len<N){ int u=p[len-1]; int cand[6],nc=0;
    for(int i=0;i<deg[u];i++){ int w=adj[u][i]; if(posv[w]==-1&&cnt[w]==1) cand[nc++]=w; }
    if(!nc)break; int w;
    if(heur==0) w=cand[ri(nc)];
    else { int bc=heur==1?1000:-1,nbt=0,pick[6];
      for(int i=0;i<nc;i++){int o=onward(cand[i]); int better = (heur==1)?(o<bc):(o>bc);
        if(better){bc=o;nbt=0;pick[nbt++]=cand[i];} else if(o==bc)pick[nbt++]=cand[i];}
      w=pick[ri(nbt)]; }
    addv(w); added++; }
  return added;
}
int doinsert(){ /* single vertex between consecutive pair */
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
      tot++; changed=1; break; } }
  return tot;
}
/* insert chain of 2 or 3 unused vertices between consecutive pair (a,b) */
int chaininsert(){
  int tot=0,changed=1;
  while(changed){ changed=0;
    for(int ia=0;ia+1<len;ia++){
      int a=p[ia], b=p[ia+1];
      /* r=2: a-w1-w2-b */
      for(int i=0;i<deg[a];i++){ int w1=adj[a][i];
        if(posv[w1]!=-1||cnt[w1]!=1) continue;
        if(isadj(w1,b)) continue;
        for(int j=0;j<deg[w1];j++){ int w2=adj[w1][j];
          if(posv[w2]!=-1||cnt[w2]!=1) continue;
          if(!isadj(w2,b)) continue;
          if(isadj(w2,a)) continue;
          /* splice between ia and ia+1 */
          memmove(&p[ia+3],&p[ia+1],(len-ia-1)*sizeof(int));
          p[ia+1]=w1; p[ia+2]=w2; posv[w1]=ia+1; posv[w2]=ia+2;
          for(int t=ia+3;t<=len+1;t++) posv[p[t]]=t;
          len+=2; for(int q=0;q<deg[w1];q++) cnt[adj[w1][q]]++; for(int q=0;q<deg[w2];q++) cnt[adj[w2][q]]++;
          tot++; changed=1; goto nextpass; } }
    }
    nextpass:;
  }
  return tot;
}
/* destroy middle segment, grow front piece, reconnect */
int destroy_repair(int maxk,int heur){
  if(len<12) return 0;
  int i=ri(len-4); int maxseg=len-2-i; if(maxseg>maxk)maxseg=maxk; if(maxseg<1)return 0;
  int k=1+ri(maxseg); int j=i+1+k; if(j>=len)return 0;
  static int Bbuf[MAXN]; int Blen=len-j;
  memcpy(Bbuf,p+j,Blen*sizeof(int));
  while(len>i+1) remlast();
  for(int q=0;q<Blen;q++) inB[Bbuf[q]]=1;
  int bj=Bbuf[0];
  /* Bdeg for unused vertices: count neighbours in B */
  int a0=p[len-1];
  /* initial check for r=0 (a0 adjacent bj) */
  int connected=0;
  int steps=0;
  for(;;){
    int a=p[len-1];
    if(isadj(a,bj)){ /* r=0: only need no other A-B edges; we keep A vertices free of B-neighbours, so ok if a has exactly this one B-neighbour */
      int nb=0; for(int t=0;t<deg[a];t++) if(inB[adj[a][t]]) nb++;
      if(nb==1){ connected=1; break; }
    }
    /* r=1 */
    for(int t=0;t<deg[a]&&!connected;t++){ int w=adj[a][t];
      if(posv[w]!=-1||cnt[w]!=1||inB[w]) continue;
      int nb=0,isbj=0; for(int s=0;s<deg[w];s++){ int u=adj[w][s]; if(inB[u]){nb++; if(u==bj)isbj=1;} }
      if(nb!=1||!isbj) continue;
      if(isadj(a,bj)) continue;
      addv(w); connected=1; }
    if(connected) break;
    /* r=2 */
    for(int t=0;t<deg[a]&&!connected;t++){ int w1=adj[a][t];
      if(posv[w1]!=-1||cnt[w1]!=1||inB[w1]) continue;
      if(isadj(w1,bj)) continue;
      for(int s=0;s<deg[w1]&&!connected;s++){ int w2=adj[w1][s];
        if(posv[w2]!=-1||cnt[w2]!=0) continue;
        int nb=0,isbj=0; for(int q=0;q<deg[w2];q++){ int u=adj[w2][q]; if(inB[u]){nb++; if(u==bj)isbj=1;} }
        if(nb!=1||!isbj) continue;
        if(isadj(w2,a)) continue;
        addv(w1); addv(w2); connected=1; } }
    if(connected) break;
    /* grow A */
    if(steps++>80) break;
    int cand[6],nc=0;
    for(int t=0;t<deg[a];t++){ int w=adj[a][t];
      if(posv[w]!=-1||cnt[w]!=1) continue;
      int hasB=0; for(int s=0;s<deg[w];s++) if(inB[adj[w][s]]) {hasB=1;break;}
      if(hasB) continue;
      cand[nc++]=w; }
    if(!nc) break;
    int w;
    if(heur==0) w=cand[ri(nc)];
    else { int bc=1000,nbt=0,pick[6]; for(int q=0;q<nc;q++){int o=onward(cand[q]); if(o<bc){bc=o;nbt=0;pick[nbt++]=cand[q];} else if(o==bc)pick[nbt++]=cand[q];} w=pick[ri(nbt)]; }
    addv(w);
  }
  for(int q=0;q<Blen;q++) inB[Bbuf[q]]=0;
  if(!connected) return 0;
  for(int q=0;q<Blen;q++) addv(Bbuf[q]);
  return 1;
}
void reverse_path(){ for(int i=0;i<len/2;i++){int t=p[i];p[i]=p[len-1-i];p[len-1-i]=t;} for(int i=0;i<len;i++)posv[p[i]]=i; }
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  tlimit=argc>2?atof(argv[2]):5.0;
  outpath=argc>3?argv[3]:"best.txt";
  int heur=argc>4?atoi(argv[4]):0;
  int K=argc>5?atoi(argv[5]):20;
  int KM=argc>6?atoi(argv[6]):40;
  D[0]=argc>7?atoi(argv[7]):7; D[1]=argc>8?atoi(argv[8]):8; D[2]=argc>9?atoi(argv[9]):9;
  rs=seed*2654435761ULL+1234567ULL; if(!rs)rs=1; for(int i=0;i<10;i++)rnd();
  build(); t0=clock();
  long long iters=0;
  while(elapsed()<tlimit){
    clearall(); addv(ri(N)); grow(heur); doinsert(); chaininsert(); record();
    int curlen=len; static int curp[MAXN]; memcpy(curp,p,len*sizeof(int));
    long long sinceimp=0;
    while(elapsed()<tlimit){
      iters++;
      int ok;
      if(ri(100)<55){
        ok=destroy_repair(KM,heur);
        if(!ok){ clearall(); for(int q=0;q<curlen;q++)addv(curp[q]); }
      } else {
        if(ri(2))reverse_path();
        int kk=1+ri(K); if(kk>len-2)kk=len-2; if(kk<1)kk=1;
        for(int q=0;q<kk;q++)remlast();
        grow(heur);
        if(ri(2))reverse_path(); grow(heur);
      }
      doinsert(); chaininsert();
      if(ri(2))reverse_path(); grow(heur);
      if(len>bestlen) record();
      if(len>=curlen){ curlen=len; memcpy(curp,p,len*sizeof(int)); sinceimp=0; }
      else if(ri(100)<2){ curlen=len; memcpy(curp,p,len*sizeof(int)); sinceimp=0; }
      else { clearall(); for(int q=0;q<curlen;q++)addv(curp[q]); }
      if(++sinceimp>30000) break;
    }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  return 0;
}
